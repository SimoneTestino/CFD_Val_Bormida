"""Integrate signed mass fluxes on a native plane with exact adaptive-step durations."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "data"
CASES = ("2ms", "3ms", "1.5ms", "2ms-short")
HEADER = "# t dt total upstream mouth inlet outlet exterior reversal min max airNet tMin tMax"
SECTIONS = ("conditioning", "first", "second", "both", "full")


def check(ok, why):
    if not ok:
        raise ValueError(why)


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def series(directory):
    meta = read(directory / "identity.json")
    speed = meta["air_m_s"]
    short = "-short" in directory.name
    check(
        directory.name
        == f"{speed:g}ms"
        + ("-short" if short else "")
        + ("-pilot" if meta["pilot"] else ""),
        "Identity",
    )
    check(
        meta["max_dt_s"] == (0.1 if short else 0.2)
        and meta["max_Co"] == (0.45 if short else 0.9),
        "Step policy",
    )
    check(meta["transit_s"] == 150.0 / speed, "Transit")
    for f, sha in meta["files"].items():
        check(digest(directory / f) == sha, "Input changed " + f)
    for f, sha in meta["solver"].items():
        check(digest(HERE / "solver" / f) == sha, "Runtime hook changed")
    path = directory / "tagSeries-0.dat"
    receipt = read(directory / "completed.json")
    log = directory / "log.weakJetFoam"
    check(
        digest(path) == receipt["series"] and digest(log) == receipt["log"],
        "Solver receipt",
    )
    with log.open("rb") as f:
        f.seek(-240, 2)
        check(f.read().rstrip().endswith(b"End"), "Solver not finished")
    with path.open() as f:
        check(f.readline().strip() == "# cut 150 faces 1596 bands 57", "Plane geometry")
        names = f.readline().split()
        check(names[:15] == HEADER.split(), "Sample definition")
        z = np.array(names[15:], float)
        a = np.loadtxt(f)
    check(
        a.ndim == 2 and a.shape[1] == 71 and len(z) == 57 and np.isfinite(a).all(),
        "Shape or finite cells",
    )
    order = np.argsort(z)
    z = z[order]
    a[:, 14:] = a[:, 14 + order]
    check((np.diff(z) > 0).all() and z[0] > 0 and z[-1] < 800, "Heights")
    end = a[:, 0]
    dt = a[:, 1]
    check(
        np.all(np.diff(end) > 0)
        and dt.min() > 0
        and dt.max() <= meta["max_dt_s"] + 1e-10,
        "Time step",
    )
    check(
        np.max(np.abs(np.diff(end, prepend=0) - dt)) < 1e-8,
        "Non-contiguous time stamps",
    )
    check(abs(end[-1] - meta["end_s"]) < 1e-8, "Missing tail")
    check(
        (a[:, 4] > 0).all() and a[:, 8].min() >= 0,
        "Nonpositive source or negative magnitude",
    )
    check(
        np.max(np.abs(a[:, 7] + a[:, 4] - a[:, 5] - a[:, 6])) < 1e-7,
        "Unexpected boundary flow",
    )
    return meta, receipt, z, a


def section(a, z, start, end, require_through=True):
    # Fluxes describe step (t-dt,t]. Outputs land on every nominal transit.
    times = a[:, 0]
    mask = (times > start + 1e-8) & (times <= end + 1e-8)
    jj = np.flatnonzero(mask)
    i, j = int(jj[0]), int(jj[-1])
    check(
        abs((0 if i == 0 else times[i - 1]) - start) < 1e-8
        and abs(times[j] - end) < 1e-8,
        "Time alignment",
    )
    b = a[i : j + 1]
    dt = b[:, 1]
    check(abs(dt.sum() - (end - start)) < 1e-7, "Step duration")
    t = end - start
    total, up, mouth, inlet, outlet, net, reverse, tmin, tmax, air, tempmin, tempmax = (
        b[:, 2:14].T
    )
    incoming = float(np.sum(mouth * dt))
    check(incoming > 0, "No injection")
    flux = b[:, 14:]
    bands = np.sum(flux * dt[:, None], axis=0)
    through = float(np.sum(bands))

    # Reconstruct each balance, including the tracer still in the fluid.
    def conservation(stock, initial, flow):
        increments = np.diff(stock, prepend=initial)
        errors = increments + flow * dt
        return dict(
            start_kg=float(initial),
            end_kg=float(stock[-1]),
            change_kg=float(stock[-1] - initial),
            external_net_kg=float(np.sum(flow * dt)),
            residual_kg=float(np.sum(errors)),
            relative=float(abs(np.sum(errors)) / incoming),
            integrated_absolute_relative=float(np.sum(np.abs(errors)) / incoming),
            worst_increment_kg=float(np.max(np.abs(errors))),
        )

    domain = conservation(total, 0 if not i else a[i - 1, 2], net)
    volume = conservation(
        up, 0 if not i else a[i - 1, 3], flux.sum(axis=1) - mouth + inlet
    )
    ans = dict(
        from_s=start,
        until_s=end,
        count=len(b),
        mouth_kg=incoming,
        mouth_kg_s=incoming / t,
        outlet_kg=float(np.sum(outlet * dt)),
        inlet_kg=float(np.sum(inlet * dt)),
        domain=domain,
        before_plane=volume,
        plane_kg=through,
        plane_over_source=through / incoming,
        signed_flux_by_layer_kg=bands.tolist(),
        reverse_kg=float(np.sum(dt * reverse)),
        dt_min_s=float(dt.min()),
        dt_max_s=float(dt.max()),
        air_net_mean_kg_s=float(np.sum(dt * air) / t),
        air_net_mae_kg_s=float(np.sum(dt * np.abs(air)) / t),
        air_net_abs_max_kg_s=float(np.max(np.abs(air))),
        tag_bounds=[float(tmin.min()), float(tmax.max())],
        temperature_K=[float(tempmin.min()), float(tempmax.max())],
    )
    if require_through:
        check(through > 1.0e-6 * incoming, "Insufficient section flow")
        share = bands / through
        ans.update(
            plane_fraction=share.tolist(),
            mean_height_m=float(np.sum(z * share)),
            below_lip=float(share[z < 60].sum()),
            lowest_24_m=float(share[z < 24].sum()),
            top_two_abs=float(np.sum(np.abs(share[-2:]))),
            reverse_fraction=ans["reverse_kg"] / through,
        )
        ans["checks"] = dict(
            full_mass=domain["integrated_absolute_relative"] < 0.001,
            partial_mass=volume["integrated_absolute_relative"] < 0.001,
            throughput=abs(through / incoming - 1) <= 0.05,
            lid=ans["top_two_abs"] < 0.01,
            reverse=ans["reverse_fraction"] < 0.001,
            scalar_bounds=tmin.min().item() >= -1e-6 and tmax.max().item() <= 1 + 1e-6,
        )
    return ans


def difference(left, right):
    dh = right["mean_height_m"] - left["mean_height_m"]
    l1 = sum(
        abs(x - y)
        for x, y in zip(left["plane_fraction"], right["plane_fraction"], strict=True)
    )
    return dict(
        height_change_m=dh,
        flux_share_absolute_sum=l1,
        below_lip_change=right["below_lip"] - left["below_lip"],
        height_pass=abs(dh) <= 5,
        profile_pass=l1 < 0.1,
    )


def ready(stats):
    return all(stats["checks"].values())


def assess(folder, pilot=False):
    meta, receipt, z, a = series(folder)
    check(pilot == meta["pilot"], "Pilot classification")
    if pilot:
        return section(a, z, 0, meta["end_s"], False)
    tr = meta["transit_s"]
    check(meta["end_s"] == 7 * tr, "Run length")
    parts = {
        name: section(a, z, start * tr, stop * tr, require_flow)
        for name, (start, stop, require_flow) in zip(
            SECTIONS,
            [(0, 3, False), (3, 5, True), (5, 7, True), (3, 7, True), (0, 7, False)],
            strict=True,
        )
    }
    first, second, whole = parts["first"], parts["second"], parts["both"]
    for k in ("mouth_kg", "plane_kg", "reverse_kg", "outlet_kg", "inlet_kg"):
        check(
            math.isclose(
                first[k] + second[k], whole[k], rel_tol=1.0e-10, abs_tol=1.0e-8
            ),
            "Partition " + k,
        )
    compare = difference(first, second)
    conservation = all(
        parts["full"][key]["integrated_absolute_relative"] < 0.001
        for key in ("domain", "before_plane")
    )
    accepted = (
        ready(first)
        and ready(second)
        and compare["height_pass"]
        and compare["profile_pass"]
        and conservation
    )
    return dict(
        case=folder.name,
        identity=meta,
        heights_agl_m=z.tolist(),
        source_digest=receipt["series"],
        windows=parts,
        difference=compare,
        stationary_support=accepted,
    )


def summarize(docs):
    basic, short = docs["2ms"], docs["2ms-short"]
    for row in docs.values():
        np.testing.assert_allclose(
            basic["heights_agl_m"], row["heights_agl_m"], rtol=0, atol=1.0e-7
        )
    temporal = {
        k: difference(basic["windows"][k], short["windows"][k])
        for k in ("first", "second", "both")
    }
    accepted = (
        basic["stationary_support"]
        and short["stationary_support"]
        and all(v["height_pass"] and v["profile_pass"] for v in temporal.values())
    )
    observed = docs["3ms"]["windows"]["both"]
    ref = read(HERE.parent / "data/nearfield/coarse-800-3-damped.json")["records"][-1]
    steady = ref["plane"]
    z = np.array(steady["height_m"])
    weights = np.array(steady["flux_fraction"])
    order = np.argsort(z)
    np.testing.assert_allclose(basic["heights_agl_m"], z[order], rtol=0, atol=2.0e-4)
    check(
        ref["iteration"] == 3200 and abs(weights.sum() - 1) < 1.0e-5,
        "Control iteration",
    )
    control = difference(
        dict(
            plane_fraction=weights[order].tolist(),
            mean_height_m=steady["mean_agl_m"],
            below_lip=float(weights[z < 60].sum()),
        ),
        observed,
    )
    return dict(
        two_m_s_time_step=temporal,
        two_m_s_repeatable=accepted,
        steady_to_transient_3_m_s=control,
        three_m_s_stationary_support=docs["3ms"]["stationary_support"],
        slow_stationary_support=docs["1.5ms"]["stationary_support"],
    )


def store(name, result, write):
    path = OUT / (name + ".json")
    value = json.dumps(result, sort_keys=True, allow_nan=False, indent=2) + "\n"
    if write:
        OUT.mkdir(exist_ok=True)
        path.write_text(value)
    check(read(path) == result, "Profile changed " + name)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("--cases", nargs="+", choices=CASES, default=CASES)
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    if a.pilot:
        check(not a.write, "No stored pilot statistics")
        sample = assess(a.work / "2ms-pilot", True)
        print(
            "Pilot, kg entered, domain and upstream cumulative relative errors",
            sample["mouth_kg"],
            *(sample[k]["relative"] for k in ("domain", "before_plane")),
        )
    else:
        results = {}
        for k in a.cases:
            result = assess(a.work / k)
            results[k] = result
            store(k, result, a.write)
            print(
                k,
                result["stationary_support"],
                result["difference"],
                result["windows"]["both"]["mean_height_m"],
            )
        if set(results) == set(CASES):
            s = summarize(results)
            store("comparison", s, a.write)
            print(s)
