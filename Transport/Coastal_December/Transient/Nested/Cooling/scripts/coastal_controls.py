"""Matched diagnostic comparison with the published, full coastal wind fields.

Only the two earlier episodes overlap. Never substitute an adjacent hour for
a missing reference or combine instantaneous observations with hourly ones.
"""

from argparse import ArgumentParser
from cmath import rect
from datetime import datetime
from hashlib import sha256
from json import loads, dumps
from math import fsum, isclose, isfinite, radians
from pathlib import Path

import evaluation as ev
import score_experiment as audit

HERE = Path(__file__).resolve().parents[1]
CONT = next(
    (
        x
        for x in (HERE.parents[1] / "Continuous", HERE.parents[1] / "continuous")
        if (x / "data/projections.json").is_file()
    ),
    None,
)
CASES = ("first", "second")
SITES = ("1043", "ME00200", "ME00338")
METHODS = {"regional": "coastal_WRF", "L": "coastal_history"}
HOLDOUT = ["ME00338", "ME00200", "ME00045"]


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def close(x, y, why, tol=2.0e-6):
    require(isfinite(x) and isfinite(y) and isclose(x, y, rel_tol=0, abs_tol=tol), why)


def fetch(root, rel, proof):
    p = root / rel
    if not p.is_file():
        raise FileNotFoundError(p)
    raw = p.read_bytes()
    proof[rel] = sha256(raw).hexdigest()
    return loads(raw)


def reconstruct(z, convergence, square):
    """Use the true 1 km cell centres containing the four corners."""
    require(len(square) == 9, "surface shape")
    x0, y0 = (int(c // 1000) * 1000 + 500 for c in z)
    w = [
        max(0, 1 - abs(z[0] - x0 - i * 1000) / 1000)
        * max(0, 1 - abs(z[1] - y0 - j * 1000) / 1000)
        for j in (-1, 0, 1)
        for i in (-1, 0, 1)
    ]
    close(fsum(w), 1.0, "horizontal weights", 1e-12)
    values = [complex(*v) for v in square]
    v = sum(k * u for k, u in zip(w, values, strict=True))
    return v / rect(1, radians(convergence))


def archived(masts, cont=CONT):
    require(cont is not None, "supply the Continuous directory")
    proof = {}
    original = fetch(cont, "data/projections.json", proof)
    report = fetch(cont, "data/wind-check.json", proof)
    name = "Mazzucca" if (cont / "Mazzucca").exists() else "mazzucca"
    cube = fetch(cont, name + "/data/surface.json", proof)
    geometry = fetch(cont, name + "/data/results.json", proof)["geometry"]
    require(
        original["holdout"] == HOLDOUT and len(original["hours"]) == 144,
        "three named holdouts",
    )
    require(
        cube["first_utc"] == "2026-12-03T00:00:00Z"
        and cube["step_h"] == 1
        and cube["order"] == "row major, south to north then west to east within a row"
        and cube["components"] == ["grid_east_m_s", "grid_north_m_s"]
        and all(len(cube["fields"][m]) == 144 for m in METHODS),
        "surface clock or direction",
    )
    for code in SITES:
        p = masts["stations"][code]
        reg = report["locations"][code]
        for c in ("x", "y"):
            close(p[c + "_m"], reg[c], "survey point " + code, 0.002)
    p = masts["stations"]["1043"]
    close(p["grid_convergence_deg"], geometry["convergence_deg"], "rotation", 1.0e-6)
    for k, j in enumerate(("x_m", "y_m")):
        close(p[j], geometry["utm32_m"][k], "station location", 0.002)
    time0 = datetime(2026, 12, 3)
    all_fields = {}
    for i, h in enumerate(original["hours"]):
        t = time0 + i * ev.HOUR
        require(h["utc"] == ev.utc(t), "hour order")
        values = {}
        for m, label in METHODS.items():
            inp = h["cases"][m]
            require(
                inp["utc"] == h["utc"] and not set(inp["used"]).intersection(SITES),
                "holdout or clock",
            )
            v = inp["after"]["stations"]
            require(
                len(v) == 3 and all(len(x) == 2 and all(map(isfinite, x)) for x in v),
                "bad coastal vector",
            )
            data = {site: complex(*w) for site, w in zip(HOLDOUT, v, strict=True)}
            del data["ME00045"]
            data["1043"] = reconstruct(
                geometry["utm32_m"], geometry["convergence_deg"], cube["fields"][m][i]
            )
            require(all(isfinite(abs(x)) for x in data.values()), "invalid sample")
            values[label] = {c: ev.Wind(abs(x), x) for c, x in data.items()}
        all_fields[t] = values

    # Compare independently against the two earlier 12-hour station reports.
    for key in CASES:
        _, groups, _ = ev.calendar(masts["episodes"][key], key)
        times = groups["nested"]
        day = str(times[0].day)
        for site in SITES:
            registered = (
                report["mazzucca"]["blocks"]
                if site == "1043"
                else report["primary"][site]
            )
            scores = registered["episode_" + day]["scores"]
            obs = [ev.measured(masts["stations"][site], t) for t in times]
            for m, label in METHODS.items():
                model = [all_fields[t][label][site] for t in times]
                paired = ev.scalar([o.speed for o in obs], [p.speed for p in model])
                for f in ("n", "obs", "calc", "mae", "nmae", "bias"):
                    close(paired[f], scores[m][f], f"early {day} {site} {f}")
                vector = [
                    abs(o.en - p.en)
                    for o, p in zip(obs, model, strict=True)
                    if o.en is not None
                ]
                direction = [
                    ev.angle(o.en, p.en)
                    for t, o, p in zip(times, obs, model, strict=True)
                    if o.en is not None
                    and all(
                        all_fields[t][a][site].speed >= ev.CALM
                        for a in METHODS.values()
                    )
                ]
                for key, seq, tolerance in (
                    ("direction_deg", direction, 1.0e-4),
                    ("vector_mae", vector, 2.0e-6),
                ):
                    expected = scores[m][key]
                    if not seq:
                        require(expected is None, "missing vector support")
                    else:
                        close(
                            ev.mean(seq),
                            expected,
                            f"early {day} {site} {key}",
                            tolerance,
                        )
    return all_fields, proof


def matched(masts, ledgers, cont=CONT):
    coastal, proof = archived(masts, cont)
    result = {}
    for key in CASES:
        run, groups, _ = ev.calendar(masts["episodes"][key], key)
        rows = {a: ledgers[key + "-" + a]["rows"] for a in audit.ARMS}
        streams = {
            a: [dict(utc=r["utc"], stations=r["stations"]) for r in v]
            for a, v in rows.items()
        }
        streams["parent"] = [
            dict(utc=r["utc"], stations=r["parent"]) for r in rows["active"]
        ]
        index = ev.index(streams, run)
        selected = {k: groups[k] for k in ("all", "day", "night", "nested")}
        site_results = {}
        for site in SITES:
            obs = {t: ev.measured(masts["stations"][site], t) for t in groups["all"]}
            pred = {
                a: {t: ev.simulated(v[t][site], False) for t in groups["all"]}
                for a, v in index.items()
            }
            for a in METHODS.values():
                pred[a] = {t: coastal[t][a][site] for t in groups["all"]}
            report = ev.compare(selected, obs, pred, False)
            for block in report.values():
                require(block["slots"] == block["with_speed"], "missing paired hour")
                for v in block["scores"].values():
                    v.pop("resultant_speed", None)
            site_results[site] = report
        result[key] = site_results
    return dict(earlier_diagnostic_hours_only=True, periods=result, source_sha256=proof)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--continuous", type=Path, default=CONT)
    action = p.add_mutually_exclusive_group()
    action.add_argument("--references-only", action="store_true")
    action.add_argument("--write", action="store_true")
    a = p.parse_args()
    masts = loads((audit.DATA / "masts.json").read_bytes())
    if a.references_only:
        _, hashes = archived(masts, a.continuous)
        print(
            "Two coastal reconstructions, three stations and both 12-hour references checked"
        )
    else:
        audit.replay()
        out = matched(masts, audit.ledger_set(audit.DATA / "runs"), a.continuous)
        target = audit.DATA / "coastal-comparison.json"
        if a.write:
            target.write_text(
                dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n"
            )
        audit.compare_tree(out, loads(target.read_bytes()))
        print("Six series compared at each of three stations over two 24-hour episodes")
