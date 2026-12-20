"""Reproduce the two-window decision from integrated layer masses without OpenFOAM."""

from argparse import ArgumentParser
from hashlib import sha256
from json import loads
from math import fsum, isclose, isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
CASES = {"2ms": 2.0, "3ms": 3.0, "1.5ms": 1.5, "2ms-short": 2.0}
WINDOWS = {
    "conditioning": (0, 3),
    "first": (3, 5),
    "second": (5, 7),
    "both": (3, 7),
    "full": (0, 7),
}
STOCKS = ("domain", "before_plane")


def require(valid, reason):
    if not valid:
        raise ValueError(reason)


def equal(x, y, why, tol=1e-8):
    require(
        isfinite(x) and isfinite(y) and isclose(x, y, abs_tol=tol, rel_tol=1e-10),
        f"{why}: {x} vs {y}",
    )


def read(file):
    return loads(file.read_bytes())


def step_bounds(w, max_dt):
    count = w["count"]
    require(type(count) is int and count > 0, "time step count")
    mean = (w["until_s"] - w["from_s"]) / count
    require(
        0 < w["dt_min_s"] <= w["dt_max_s"] <= max_dt + 1e-10
        and w["dt_min_s"] - 1e-10 <= mean <= w["dt_max_s"] + 1e-10,
        "time step bounds",
    )
    for j in ("temperature_K", "tag_bounds"):
        lo, hi = w[j]
        require(isfinite(lo) and isfinite(hi) and lo <= hi, "invalid " + j)
    require(w["temperature_K"][0] > 0, "temperature scale")
    require(
        0 <= abs(w["air_net_mean_kg_s"]) <= w["air_net_mae_kg_s"] + 1e-9
        and w["air_net_mae_kg_s"] <= w["air_net_abs_max_kg_s"] + 1e-9
        and isfinite(w["air_net_abs_max_kg_s"]),
        "net air flux",
    )


def profile(window, z):
    kg = window["signed_flux_by_layer_kg"]
    require(len(kg) == len(z) and all(map(isfinite, kg)), "signed vertical bands")
    through = fsum(kg)
    equal(through, window["plane_kg"], "plane mass")
    mouth = window["mouth_kg"]
    require(through > 0 and mouth > 0, "positive net tracer transfer")
    equal(through / mouth, window["plane_over_source"], "throughput")
    equal(
        mouth / (window["until_s"] - window["from_s"]),
        window["mouth_kg_s"],
        "source rate",
    )
    for stock in STOCKS:
        b = window[stock]
        delta = b["end_kg"] - b["start_kg"]
        equal(delta, b["change_kg"], "inventory")
        residual = delta + b["external_net_kg"]
        equal(residual, b["residual_kg"], "mass residual")
        equal(abs(residual) / mouth, b["relative"], "relative discrepancy")
        require(
            isfinite(b["integrated_absolute_relative"])
            and b["integrated_absolute_relative"] >= b["relative"] - 1e-12
            and 0
            <= b["worst_increment_kg"]
            <= b["integrated_absolute_relative"] * mouth + 1e-9,
            "absolute error bound",
        )
    equal(
        window["domain"]["external_net_kg"],
        window["outlet_kg"] + window["inlet_kg"] - mouth,
        "outer boundary flux",
    )
    equal(
        window["before_plane"]["external_net_kg"],
        through - mouth + window["inlet_kg"],
        "section balance",
    )
    fractions = [x / through for x in kg]
    mean = fsum(x * h for x, h in zip(fractions, z, strict=True))
    below = fsum(x for x, h in zip(fractions, z, strict=True) if h < 60)
    if "checks" in window:
        for i, j in zip(fractions, window["plane_fraction"], strict=True):
            equal(i, j, "layer fractions")
        equal(mean, window["mean_height_m"], "mean height")
        equal(below, window["below_lip"], "fraction below lip")
        equal(
            fsum(x for x, h in zip(fractions, z, strict=True) if h < 24),
            window["lowest_24_m"],
            "low level",
        )
        equal(fsum(map(abs, fractions[-2:])), window["top_two_abs"], "lid")
        equal(window["reverse_kg"] / through, window["reverse_fraction"], "backflow")
        check = dict(
            full_mass=window["domain"]["integrated_absolute_relative"] < 1e-3,
            partial_mass=window["before_plane"]["integrated_absolute_relative"] < 1e-3,
            throughput=abs(through / mouth - 1) <= 0.05,
            lid=fsum(map(abs, fractions[-2:])) < 0.01,
            reverse=0 <= window["reverse_kg"] / through < 1e-3,
            scalar_bounds=window["tag_bounds"][0] >= -1e-6
            and window["tag_bounds"][1] <= 1 + 1e-6,
        )
        require(window["checks"] == check, "window verdict")
    return fractions, mean, below


def join(a, b, total):
    for key in ("dt_min_s", "dt_max_s", "air_net_abs_max_kg_s"):
        stat = min if key == "dt_min_s" else max
        equal(stat(a[key], b[key]), total[key], "window extremes " + key)
    for key in ("temperature_K", "tag_bounds"):
        for i, op in enumerate((min, max)):
            equal(op(a[key][i], b[key][i]), total[key][i], "window extremes " + key)
    for key in ("air_net_mean_kg_s", "air_net_mae_kg_s"):

        def weighted(row):
            return (row["until_s"] - row["from_s"]) * row[key]

        equal(weighted(a) + weighted(b), weighted(total), "air flux sum " + key)
    for k in ("mouth_kg", "plane_kg", "outlet_kg", "inlet_kg", "reverse_kg", "count"):
        equal(a[k] + b[k], total[k], "window union " + k)
    for k in STOCKS:
        equal(a[k]["end_kg"], b[k]["start_kg"], "restart mass")
        equal(total[k]["start_kg"], a[k]["start_kg"], "start mass")
        equal(total[k]["end_kg"], b[k]["end_kg"], "end mass")
        equal(
            a[k]["integrated_absolute_relative"] * a["mouth_kg"]
            + b[k]["integrated_absolute_relative"] * b["mouth_kg"],
            total[k]["integrated_absolute_relative"] * total["mouth_kg"],
            "uncompensated balance",
        )
    for x, y, z in zip(
        *[r["signed_flux_by_layer_kg"] for r in (a, b, total)], strict=True
    ):
        equal(x + y, z, "layer mass over the union")


def compare(a, b, receipt):
    l1 = fsum(abs(x - y) for x, y in zip(a[0], b[0], strict=True))
    dh = b[1] - a[1]
    equal(l1, receipt["flux_share_absolute_sum"], "profile change")
    equal(dh, receipt["height_change_m"], "height change")
    equal(b[2] - a[2], receipt["below_lip_change"], "below lip change")
    require(
        (abs(dh) <= 5) == receipt["height_pass"]
        and (l1 < 0.1) == receipt["profile_pass"],
        "comparison flags",
    )
    return abs(dh) <= 5 and l1 < 0.1


def single(name, doc):
    m = doc["identity"]
    speed = CASES[name]
    require(
        doc["case"] == name and not m["pilot"] and m["air_m_s"] == speed,
        "operating point",
    )
    require(
        (m["max_dt_s"], m["max_Co"])
        == ((0.1, 0.45) if name == "2ms-short" else (0.2, 0.9)),
        "time control",
    )
    require(
        m["solver"]
        == {
            k: sha256((HERE / "solver" / k).read_bytes()).hexdigest()
            for k in ("advanceTag.H", "createTag.H")
        },
        "solver hooks",
    )
    t = 150 / speed
    equal(m["transit_s"], t, "transit time")
    equal(m["period_s"], t, "sampling period")
    equal(m["end_s"], 7 * t, "whole interval")
    z = doc["heights_agl_m"]
    require(
        len(z) == 57
        and 0 < z[0]
        and z[-1] < 800
        and all(a < b for a, b in zip(z, z[1:])),
        "vertical coordinates",
    )
    w = doc["windows"]
    require(set(w) == set(WINDOWS), "evaluation periods")
    output = {}
    for k, (i, j) in WINDOWS.items():
        equal(w[k]["from_s"], i * t, "window start")
        equal(w[k]["until_s"], j * t, "window end")
        step_bounds(w[k], m["max_dt_s"])
        if i == 0:
            for stock in STOCKS:
                equal(w[k][stock]["start_kg"], 0, "empty initial tracer")
        require(
            ("checks" in w[k]) == (k in ("first", "second", "both")), "scored windows"
        )
        output[k] = profile(w[k], z)
    join(w["first"], w["second"], w["both"])
    join(w["conditioning"], w["both"], w["full"])
    supported = compare(output["first"], output["second"], doc["difference"])
    supported &= all(all(w[k]["checks"].values()) for k in ("first", "second"))
    supported &= all(
        w["full"][k]["integrated_absolute_relative"] < 0.001 for k in STOCKS
    )
    require(supported == doc["stationary_support"], "wrong two-window decision")
    return output, supported


def verify(names):
    reports = {}
    z = None
    for name in names:
        doc = read(HERE / "data" / (name + ".json"))
        if z is None:
            z = doc["heights_agl_m"]
        for a, b in zip(z, doc["heights_agl_m"], strict=True):
            equal(a, b, "different layers", 1e-7)
        outputs, passed = single(name, doc)
        reports[name] = (outputs, passed)
        print(
            f"{name:10}  150 m section  {outputs['both'][1]:7.2f} m above ground   two-window check {passed}"
        )
    if set(names) == set(CASES):
        r = read(HERE / "data/comparison.json")
        passed = reports["2ms"][1] and reports["2ms-short"][1]
        for k in ("first", "second", "both"):
            passed &= compare(
                reports["2ms"][0][k],
                reports["2ms-short"][0][k],
                r["two_m_s_time_step"][k],
            )
        require(passed == r["two_m_s_repeatable"], "time sensitivity decision")
        require(
            r["three_m_s_stationary_support"] == reports["3ms"][1]
            and r["slow_stationary_support"] == reports["1.5ms"][1],
            "controls",
        )
        ref = read(HERE.parent / "data/nearfield/coarse-800-3-damped.json")["records"][
            -1
        ]
        require(ref["iteration"] == 3200, "steady comparator")
        pl = ref["plane"]
        levels, weights = zip(
            *sorted(zip(pl["height_m"], pl["flux_fraction"], strict=True)), strict=True
        )
        for a, b in zip(z, levels, strict=True):
            equal(a, b, "steady plane", 2.0e-4)
        control = (
            weights,
            pl["mean_agl_m"],
            fsum(w for h, w in zip(levels, weights, strict=True) if h < 60),
        )
        compare(control, reports["3ms"][0]["both"], r["steady_to_transient_3_m_s"])
        print("2 m/s reproducible across both time controls:", passed)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--cases", nargs="+", choices=list(CASES), default=list(CASES))
    verify(p.parse_args().cases)
