"""Time decomposition of the four original, continuously emitting scenarios.

All calculations, including the independent wind probe, use the standard library.
The optional --write regenerates data/timing.json from the released inputs.
"""

from argparse import ArgumentParser
from datetime import datetime, timedelta
from hashlib import sha256
import json
from math import fsum, hypot, isclose, isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
FIELDS = ("regional", "L")
SITES = ("ferrania", "cengio")
NAMES = {"1043": "Mazzucca", "1044": "Bragno", "1187": "Villa Sanguinetti"}
SUPPORTS = ("cell", "patch")
OBS = "Observations/Cairo_Stations/Wind_Pairing/data/pairs.json"
ANCHOR = datetime(2026, 12, 3)
HOUR = timedelta(hours=1)
UTC = [(ANCHOR + i * HOUR).isoformat() + "Z" for i in range(144)]
AFTER = 48
CLOCK = UTC[AFTER:]
GROUPS = ("calm_detected", "calm_missed", "noncalm_within20", "noncalm_above20")
LOW = 0.5


def check(ok, what):
    if not ok:
        raise ValueError(what)


def near(value, other, label):
    check(isclose(value, other, abs_tol=1e-12, rel_tol=5e-12), label)


def valid(xs, n):
    return len(xs) == n and all(type(v) in (float, int) and isfinite(v) for v in xs)


def mean(xs):
    return fsum(xs) / len(xs) if xs else None


def signed(x):
    return (x > 0) - (x < 0)


def ratio(num, den):
    return num / den if den else None


def probe(doc, geometry, field, location):
    """Independently recover speed from the four neighbouring velocity vectors."""
    check(
        doc["first_utc"] == UTC[0]
        and doc["step_h"] == 1
        and doc["shape"] == [144, 9, 2],
        "Probe clock",
    )
    check(
        doc["components"] == ["grid_east_m_s", "grid_north_m_s"]
        and doc["order"] == "row major, south to north then west to east within a row",
        "Grid frame",
    )
    vectors = doc["fields"][field]
    check(len(vectors) == 144, "Surface coverage")
    x, y = location["x"], location["y"]
    xx, yy = geometry["utm32_m"]
    check(hypot(x - xx, y - yy) < 0.001, "Stored millimetre coordinates")
    cells = geometry["cells_utm32_m"]
    # Fixed 1 km centres for this archived window. Vector rotation conserves speed.
    near_x, near_y = 442500.0, 4914500.0
    weights = []
    ids = []
    for cx, cy in cells:
        i, j = (cx - near_x) / 1000, (cy - near_y) / 1000
        check(i in (-1, 0, 1) and j in (-1, 0, 1), "Cell centre mismatch")
        ids.append(int(4 + i + 3 * j))
        dx, dy = abs(x - cx) / 1000, abs(y - cy) / 1000
        check(max(dx, dy) < 1, "Site outside four neighbours")
        weights.append((1 - dx) * (1 - dy))
    check(len(cells) == len(set(ids)) == 4, "Four distinct neighbours")
    near(fsum(weights), 1.0, "Interpolation closure")
    for a, b in zip(weights, geometry["weights"], strict=True):
        near(a, b, "Interpolation weights")
    out = []
    for row in vectors:
        check(len(row) == 9 and all(valid(v, 2) for v in row), "Bad vector")
        comps = [fsum(w * row[i][k] for i, w in zip(ids, weights)) for k in (0, 1)]
        out.append(hypot(*comps))
    return out


def series(doc):
    check(
        doc["columns"][:2] == ["speed", "from_deg"]
        and doc["units"][:2] == ["m/s", "°"],
        "Wind units",
    )
    check(
        all(
            doc["source"]["1043"][i]["status"] == {"OPERATORE_PRIMO_LIVELLO": 720}
            for i in ("first", "second")
        ),
        "Flags",
    )
    start = datetime.fromisoformat(doc["first"]) - HOUR
    check(start == datetime(2026, 10, 31, 23) and len(doc["values"]) == 1056, "Labels")
    values = {start + i * HOUR: row[0] for i, row in enumerate(doc["values"])}
    result = [values[ANCHOR + i * HOUR] for i in range(145)]
    check(valid(result, 145) and min(result) >= 0, "Wind data")
    return result


def authenticate(obs, model, registered):
    check(
        valid(obs, 144) and valid(model, 144) and registered["n"] == 144,
        "Wind coverage",
    )
    delta = [a - b for a, b in zip(model, obs, strict=True)]
    absolute = fsum(map(abs, delta))
    near(absolute / fsum(obs), registered["nmae"], "Wind nMAE")
    near(absolute / len(obs), registered["mae"], "Wind MAE")
    near(mean(delta), registered["bias"], "Wind bias")
    hits = sum(a < LOW and b < LOW for a, b in zip(model, obs))
    spurious = sum(a < LOW <= b for a, b in zip(model, obs))
    check(
        hits == registered["hits"] and spurious == registered["false"],
        "Calm classification",
    )


def source(doc, source_name, field, digest):
    config = doc["config"]
    check(
        config["site"] == source_name
        and config["field"] == field
        and config["dt"] == 60
        and config["test"] == "history"
        and config["start"] == 0
        and config["stop"] == 144
        and config["id"] == f"{source_name}-{field}-history"
        and config["registry"] == digest,
        "Source identity",
    )
    rows = doc["hours"]
    check([r["utc"] for r in rows] == UTC, "Transport clock")
    for r in rows:
        check(all(valid(r[k], 15) for k in SUPPORTS), "Sampling support")
    return rows[AFTER:]


def direction_test(delta, duration, aligned):
    """Recompute every retained mean directly, including windows crossing midnight."""
    check(0 < duration < len(delta) and len(delta) == len(CLOCK), "Window duration")
    full = signed(fsum(delta))
    stride = duration if aligned else 1
    cases = []
    for i in range(0, len(delta) - duration + 1, stride):
        cases.append((mean(delta[:i] + delta[i + duration :]), CLOCK[i]))

    def describe(choice):
        mu, stamp = choice(cases, key=lambda row: row[0])
        return dict(start_omitted_utc=stamp, remaining_mean=mu)

    return dict(
        possible=len(cases),
        opposite=sum(signed(v) * full < 0 for v, _ in cases),
        ties=sum(v == 0 for v, _ in cases),
        minimum=describe(min),
        maximum=describe(max),
    )


def category(o, m):
    if o < LOW:
        return "calm_detected" if m < LOW else "calm_missed"
    # Treat a value within rounding error of the inclusive boundary as equal.
    return "noncalm_within20" if abs(o - m) <= o / 5 + 1e-14 else "noncalm_above20"


def contribution(indices, f, c):
    n = len(f)
    diff = [a - b for a, b in zip(f, c, strict=True)]
    a = [f[i] for i in indices]
    b = [c[i] for i in indices]
    d = [diff[i] for i in indices]
    return dict(
        n=len(indices),
        mean_f=mean(a),
        mean_c=mean(b),
        f_all_hours=fsum(a) / n,
        c_all_hours=fsum(b) / n,
        signed_all_hours=fsum(d) / n,
        absolute_all_hours=fsum(map(abs, d)) / n,
        absolute_share=ratio(fsum(map(abs, d)), fsum(map(abs, diff))),
    )


def reconcile(parts, total):
    check(sum(v["n"] for v in parts) == total["n"], "Unassigned hours")
    for name in (
        "f_all_hours",
        "c_all_hours",
        "signed_all_hours",
        "absolute_all_hours",
    ):
        near(fsum(v[name] for v in parts), total[name], "Contribution sum " + name)
    if total["absolute_share"] is not None:
        near(fsum(v["absolute_share"] for v in parts), 1.0, "Shares")


def groups(f, c, o, m):
    n = len(CLOCK)
    check(
        all(valid(xs, n) for xs in (f, c, o, m)) and min(o) >= 0 and min(m) >= 0,
        "Wind clock or value",
    )
    labels = [category(v, w) for v, w in zip(o, m)]
    membership = {k: [i for i, v in enumerate(labels) if v == k] for k in GROUPS}
    membership["observed_calm"] = [i for i, x in enumerate(o) if x < LOW]
    membership["observed_noncalm"] = [i for i, x in enumerate(o) if x >= LOW]
    out = {}
    for k, index in membership.items():
        out[k] = dict(
            contribution(index, f, c),
            obs_m_s=mean([o[i] for i in index]),
            model_m_s=mean([m[i] for i in index]),
        )
    total = contribution(range(n), f, c)
    reconcile([out[k] for k in GROUPS], total)
    reconcile([out["observed_calm"], out["observed_noncalm"]], total)
    check(
        out["observed_calm"]["n"] == sum(out[k]["n"] for k in GROUPS[:2]), "Calm split"
    )
    return out


def concentration(f, c):
    n = len(CLOCK)
    check(valid(f, n) and valid(c, n), "Four-day histories")
    diffs = [a - b for a, b in zip(f, c, strict=True)]
    total = contribution(range(n), f, c)
    by_day = {
        CLOCK[i][:10]: contribution(range(i, i + 24), f, c) for i in range(0, n, 24)
    }
    reconcile(list(by_day.values()), total)
    order = sorted(range(n), key=lambda i: -abs(diffs[i]))
    all_abs = fsum(map(abs, diffs))
    k = None
    if all_abs:
        k = next(
            u
            for u in range(1, n + 1)
            if fsum(abs(diffs[j]) for j in order[:u]) >= all_abs / 2
        )
    deletes = {"day": direction_test(diffs, 24, True)}
    deletes.update({str(h): direction_test(diffs, h, False) for h in (6, 12, 24)})
    return dict(
        all=total,
        by_utc_day=by_day,
        leave_out=deletes,
        hours_for_half_absolute=k,
        largest_six=contribution(order[:6], f, c),
        top6_utc=[CLOCK[i] for i in order[:6]] if k else [],
    )


def build(project):
    project = Path(project)
    identity = {}

    def read(rel, path=None):
        data = (path or HERE / rel).read_bytes()
        identity[rel] = sha256(data).hexdigest()
        return json.loads(data)

    station = HERE / ("Mazzucca" if (HERE / "Mazzucca").is_dir() else "mazzucca")
    verified = read("data/wind-check.json")
    wind = verified["mazzucca"]["blocks"]["all"]["scores"]
    geo = read("Mazzucca/data/results.json", station / "data/results.json")["geometry"]
    surface = read("Mazzucca/data/surface.json", station / "data/surface.json")
    obs = series(read("project/" + OBS, project / OBS))
    ref = read("data/assessment.json")
    check(
        ref["utc"] == UTC and ref["stations"][:3] == list(NAMES),
        "Reference clock or receptors",
    )
    out = {}
    registry = None
    for field in FIELDS:
        model = probe(surface, geo, field, verified["locations"]["1043"])
        authenticate(obs[:144], model, wind[field])
        a = ref["methods"][field]
        runs = []
        for site in SITES:
            run = read(f"data/runs/{site}-{field}-history.json")
            if registry is None:
                registry = run["config"]["registry"]
            runs.append(source(run, site, field, registry))
        check(
            all(
                all(left[k] == right[k] for k in ("phi", "nut", "utc"))
                for left, right in zip(*runs, strict=True)
            ),
            "Unpaired carriers",
        )
        out[field] = {}
        for j, key in enumerate(NAMES):
            out[field][key] = {}
            for support in SUPPORTS:
                f, c = ([row[support][j] for row in run] for run in runs)
                result = concentration(f, c)
                for name, samples in zip(SITES, (f, c), strict=True):
                    reference = a["sites"][name]["last_96"][support]["continuous"][j]
                    near(mean(samples), reference, "Original mean")
                reference = a["comparison"][support]["last_96"]["continuous"][
                    "delta_ferrania_minus_cengio"
                ][j]
                near(result["all"]["signed_all_hours"], reference, "Original contrast")
                if key == "1043":
                    result["wind"] = {
                        str(d): groups(f, c, obs[AFTER + d : 144 + d], model[AFTER:])
                        for d in (0, -1, 1)
                    }
                out[field][key][support] = result
    return dict(
        start=CLOCK[0],
        hours=len(CLOCK),
        end_exclusive="2026-12-09T00:00:00Z",
        sign="Ferrania minus Cengio",
        units="µg/m³ at 1 g/s",
        stations=NAMES,
        observation_offset="Clock of the observation minus the model hour, in hours",
        sha256=identity,
        results=out,
    )


def compare(a, b):
    if type(a) is float:
        check(type(b) is float, "Floating-point value")
        near(a, b, "Result value")
    elif isinstance(a, dict):
        check(isinstance(b, dict) and set(a) == set(b), "Keys")
        for key in a:
            compare(a[key], b[key])
    elif isinstance(a, list):
        check(isinstance(b, list) and len(a) == len(b), "Sequence")
        for x, y in zip(a, b):
            compare(x, y)
    else:
        check(type(a) is type(b) and a == b, "Identity or count")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=HERE.parents[3])
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = build(args.project)
    target = HERE / "data/timing.json"
    if args.write:
        text = (
            json.dumps(
                result, sort_keys=True, allow_nan=False, indent=2, ensure_ascii=False
            )
            + "\n"
        )
        tmp = target.with_suffix(".creating")
        tmp.write_text(text)
        tmp.replace(target)
    compare(result, json.loads(target.read_bytes()))
    print(
        "Verified 4 continuous histories, 12 contrasts, 3 station clocks and all wind partitions"
    )


if __name__ == "__main__":
    main()
