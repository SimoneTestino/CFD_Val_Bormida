"""Reconcile the crossed 144-hour release and carrier histories."""

import argparse
import numpy as np
from assess import DATA, ROOT, COUNT, SITES, FIELDS, WINDOWS, digest, validate
from window import read, save, require

PERIODS = {
    "last_96": (48, COUNT),
    "episode_5": WINDOWS["5"],
    "episode_8": WINDOWS["8"],
    **{f"day_{k}": ((k - 3) * 24, (k - 2) * 24) for k in range(5, 9)},
}
SUPPORTS = ("cell", "patch")
CORNER = {"regional": "R", "L": "L"}


def parts(group):
    """Treat effects symmetrically and retain both undivided conditional differences."""
    rr, rl, lr, ll = (group[k] for k in ("RR", "RL", "LR", "LL"))
    motion_r = lr - rr
    motion_l = ll - rl
    source_r = rl - rr
    source_l = ll - lr
    motion = (motion_r + motion_l) * 0.5
    source = (source_r + source_l) * 0.5
    np.testing.assert_allclose(motion + source, ll - rr, atol=1.0e-14, rtol=1.0e-12)
    np.testing.assert_allclose(
        motion_l - motion_r, source_l - source_r, atol=1.0e-14, rtol=1.0e-12
    )
    return {
        **group,
        "total_change": ll - rr,
        "transport": motion,
        "release": source,
        "interaction": motion_l - motion_r,
        "transport_with_R_release": motion_r,
        "transport_with_L_release": motion_l,
        "release_with_R_transport": source_r,
        "release_with_L_transport": source_l,
    }


def check_parents(g):
    a = g["RR"]["config"]
    for k, item in g.items():
        spec = item["config"]
        require(
            all(
                spec[x] == a[x]
                for x in (
                    "origin",
                    "registry",
                    "site",
                    "stack_xy_m",
                    "start",
                    "stop",
                    "dt",
                )
            ),
            "Different physical basis",
        )
        require(
            CORNER[spec["field"]] == k[0]
            and CORNER[spec.get("release_field", spec["field"])] == k[1],
            "Incorrect parent identity",
        )
        for i, row in enumerate(item["hours"]):
            motion = g[k[0] * 2]["hours"][i]
            release = g[k[1] * 2]["hours"][i]
            ref = g["RR"]["hours"][i]
            require(
                all(row[s] == ref[s] for s in ("nut", "handoff_sha256", "utc")),
                "Time or mixing changed",
            )
            require(
                row["phi"] == motion["phi"] and len(row["phi"]) == 64,
                "Mismatched face flux",
            )
            require(
                all(
                    row[s] == release[s]
                    for s in (
                        "source",
                        "mode",
                        "issue",
                        "assigned_mean_agl_m",
                        "represented_m",
                    )
                )
                and len(row["source"]) == 64,
                "Mismatched release",
            )


def runs(site, registry, proj, hand):
    audits = {}
    group = {}
    for field in FIELDS:
        for case in ("history", "crossed"):
            tag = f"{site}-{field}-{case}"
            path = DATA / "runs" / (tag + ".json")
            data = read(path)
            require(data["config"]["id"] == tag, "Run labelling")
            other = next(f for f in FIELDS if f != field)
            k = CORNER[field] + CORNER[other if case == "crossed" else field]
            check = validate(data, proj, hand, registry, site, field, case)
            audits[k] = {"run": tag, "sha256": digest(path.read_bytes()), **check}
            group[k] = data
    check_parents(group)
    return audits, {
        s: {
            k: np.asarray([row[s] for row in item["hours"]])
            for k, item in group.items()
        }
        for s in SUPPORTS
    }


def prepare():
    path = ROOT / "stations.json"
    registry = digest(path.read_bytes())
    stations = read(path)["sites"]
    projection = read(DATA / "projections.json")["hours"]
    hand = read(DATA / "handoff.json")
    require(
        len(projection) == len(hand) == COUNT
        and all(r["L_max_check_m_s"] < 1.0e-5 for r in projection),
        "Projection coverage",
    )
    audit = {}
    res = {}
    for s in SITES:
        audit[s], res[s] = runs(s, registry, projection, hand)
    res["difference"] = {
        s: {k: res["ferrania"][s][k] - res["cengio"][s][k] for k in audit["ferrania"]}
        for s in SUPPORTS
    }
    overview = {}
    for name, q in res.items():
        sm = {}
        for support, group in q.items():
            series = parts(group)
            z = {}
            for key, (a, b) in PERIODS.items():
                avg = {k: v[a:b].mean(axis=0) for k, v in group.items()}
                record = parts(avg)
                for k, v in record.items():
                    np.testing.assert_allclose(
                        v, series[k][a:b].mean(axis=0), atol=1.0e-14, rtol=1.0e-12
                    )
                z[key] = {k: v.tolist() for k, v in record.items()}
            sm[support] = z
        overview[name] = sm
    for s in SUPPORTS:
        for key in PERIODS:
            for k, values in overview["difference"][s][key].items():
                np.testing.assert_allclose(
                    values,
                    np.array(overview["ferrania"][s][key][k])
                    - np.array(overview["cengio"][s][key][k]),
                    atol=1.0e-14,
                    rtol=1.0e-12,
                )
    return {
        "stations": [r["id"] for r in stations],
        "units": "µg/m³ for a continuous 1 g/s passive tracer",
        "difference": "Ferrania minus Cengio",
        "corner_order": ["flux", "release"],
        "intervals": {k: list(v) for k, v in PERIODS.items()},
        "audit": audit,
        "means": overview,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    out = prepare()
    dst = DATA / "crossed.json"
    if args.write:
        save(dst, out)
    require(read(dst) == out, "Crossed assessment has changed")
    for s in SUPPORTS:
        for k, r in out["means"]["difference"][s]["last_96"].items():
            print(s, k, *[round(m, 6) for m in r[:3]])
