"""Factor the scheme and time-step changes using matched site/episode/mesh tuples."""

from argparse import ArgumentParser
from math import fsum, isfinite

from flux_test import CONFIG, DATA, NEW, PAIRS, TRANSIENT, read, require
from surface import content
from terrain_compare import SUPPORT, series
from verify_tracer import local_labels

TOP = 0.001


def choice(data):
    a, b, c, d = data
    lo, hi = min(data), max(data)
    return dict(
        upwind_60=a,
        upwind_30=b,
        blend_60=c,
        blend_30=d,
        time_upwind=b - a,
        time_blend=d - c,
        scheme_60=c - a,
        scheme_30=d - b,
        interaction=(d - b) - (c - a),
        width=hi - lo,
        factor=hi / lo if lo >= TOP else None,
    )


def changes(C, D):
    r = {}
    for k in ("upwind_60", "upwind_30", "blend_60", "blend_30"):
        r[k] = D[k] - C[k]
    r["same_sign"] = all(v > 0 for v in r.values()) or all(v < 0 for v in r.values())
    r["blend_toward_D"] = abs(D["upwind_60"] - C["blend_60"]) < abs(r["upwind_60"])
    r["finest_spread_vs_grid"] = (
        D["width"] / abs(r["upwind_60"]) if abs(r["upwind_60"]) >= TOP else None
    )
    r["relative_grid_change"] = (
        r["upwind_60"] / C["upwind_60"] if C["upwind_60"] >= TOP else None
    )
    return r


def evaluate(tags=None):
    labels = local_labels(TRANSIENT / "data")
    baseline = read(DATA / "tracer-scores.json")["records"]
    report = {}
    for d, site in PAIRS:
        id = f"{d}-{site}"
        out = {}
        for tag, (dx, _) in CONFIG.items():
            if tags and tag not in tags:
                continue
            base = read(DATA / "receptors" / tag / f"{id}-{dx}-split.json")
            grid = read(DATA / f"wind-{tag}.json")
            wind = {s["utc"]: s["sha256"]["phi"] for s in grid["fields"]}
            means = []
            audit = {}
            for scheme, step in [("upwind", 60), *NEW]:
                prior = scheme == "upwind" and step == 60
                folder = f"receptors/{tag}" if prior else f"numerics/{tag}"
                run = f"{dx}-split" + ("" if prior else f"-{scheme}-{step}")
                case = read(DATA / folder / f"{id}-{run}.json")
                row, record, checks = series(
                    DATA,
                    d,
                    site,
                    run,
                    labels,
                    folder=folder,
                    step_s=step,
                    scheme=scheme,
                )
                if prior:
                    require(
                        row == baseline[id]["means"][tag], "Original comparison changed"
                    )
                hours = case["hours"]
                require(
                    checks[0] == grid["mesh"]["ordered_mesh_npz_sha256"]
                    and checks[2:] == [wind[h["utc"]] for h in hours],
                    "Changed mesh or wind",
                )
                require(
                    case["inputs"] == base["inputs"]
                    and case["columns"] == base["columns"],
                    "Changed transfer",
                )
                flux = {}
                for direction in ("west", "east", "south", "north", "top", "ground"):
                    flux[direction] = (
                        fsum(h["budget"]["net_out_s"][direction] for h in hours) / 43200
                    )
                require(
                    abs(record["in_domain"] + fsum(flux.values()) - 1) < 1.0e-6
                    and abs(flux["ground"]) < 1.0e-6,
                    "Discrepancy on faces",
                )
                require(
                    all(isfinite(q) for cell in row.values() for q in cell),
                    "Invalid address",
                )
                record["net_exit_fraction"] = flux
                record["maximum_negative_fraction"] = max(
                    h[k + "_neg_fraction"] for h in hours for k in ("end", "mean")
                )
                audit[f"{scheme}_{step}"] = record
                means.append(row)
            values = {
                s: {
                    name: choice([m[s][i] for m in means])
                    for i, name in enumerate(SUPPORT)
                }
                for s in labels
            }
            out[tag] = dict(stations=values, budget=audit)
            print(id, tag, "Bragno / 1 km²", *[f"{v['1044'][1]:.6g}" for v in means])
        if "C" in out and "D" in out:
            out["resolution"] = {
                s: {
                    name: changes(*(out[k]["stations"][s][name] for k in "CD"))
                    for name in SUPPORT
                }
                for s in labels
            }
        report[id] = out
    return dict(
        units="µg/m³ for 1 g/s of passive tracer",
        additional_hours=12 * len(PAIRS) * len(tags or CONFIG) * len(NEW),
        stations=labels,
        records=report,
        ratio_floor=TOP,
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--cases", nargs="+", choices=list(CONFIG))
    mode.add_argument("--write", action="store_true")
    a = p.parse_args()
    out = evaluate(a.cases)
    if a.cases is None:
        require(out["additional_hours"] == 288, "Expected 288 more hours")
        content(DATA / "numerics.json", out, a.write)
