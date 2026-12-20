"""Check the alternative ICON-2I temperature archive on the same UTC hours."""

import argparse
from datetime import datetime
import math
from pathlib import Path
import sys
from pyproj import Geod

from capture_screen import HERE, SITES, read, require, put, digest, arguments, runs
from screen_test import states, COOL, schedule, evaluation, H

GEOD = Geod(ellps="WGS84")
METHODS = ("hour", "nearest", "start", "end")


def cell(lon, lat):
    x, y = (lon - 3) / 0.025, (lat - 33.7) / 0.02
    i, j = math.floor(x), math.floor(y)
    require(0 <= i < 760 and 0 <= j < 760, "Outside grid")
    indices = [[i, j], [i + 1, j], [i, j + 1], [i + 1, j + 1]]
    a, b = x - i, y - j
    weights = [(1 - a) * (1 - b), a * (1 - b), (1 - a) * b, a * b]
    require(math.isclose(math.fsum(weights), 1, abs_tol=1e-12), "Weights")
    near = weights.index(max(weights))
    i, j = indices[near]
    _, _, dist = GEOD.inv(lon, lat, 3 + i * 0.025, 33.7 + j * 0.02)
    require(dist < 1850, "Check ICON coordinates")
    return dict(corners=indices, weights=weights, nearest=near, nearest_distance_m=dist)


def extract(points, crop, array):
    i0, i1, j0, j1 = crop
    vals = []
    require(array.shape == (j1 - j0, i1 - i0), "Crop shape")
    for x, y in points["corners"]:
        require(i0 <= x < i1 and j0 <= y < j1, "Point outside tile")
        vals.append(float(array[y - j0, x - i0]))
    require(
        all(math.isfinite(v) for v in vals),
        "Missing ICON data, withhold incomplete period",
    )
    return [
        math.fsum(v * w for v, w in zip(vals, points["weights"], strict=True)),
        vals[points["nearest"]],
    ]


def history(a, targets):
    wrf = a.project / "Transport/Coastal_December/WRF"
    sys.path[:0] = [str(wrf / "Verification/ICON/scripts"), str(wrf / "scripts")]
    from get_icon import index, START, read_checked, tile

    original = a.regional / "icon/ICON"
    supplement = a.cache / "icon"
    ground, z = read_checked(original, "static", 0)
    sources = {"ground": ground}
    sites = {}
    for key in SITES:
        s = targets[key]["site"]
        meta = cell(s["longitude"], s["latitude"])
        h0, h1 = extract(meta, ground["crop"], z)
        i0, _, j0, _ = ground["crop"]
        neighbourhood = [float(z[j - j0, i - i0]) for i, j in meta["corners"]]
        require(
            min(neighbourhood) > 0 and max(neighbourhood) < 2500,
            "Check for land / water mix",
        )
        sites[key] = {
            **meta,
            "model_height_m": h0,
            "nearest_height_m": h1,
            "neighbours_m": neighbourhood,
            "height_difference_m": h0 - s["elevation_m"],
        }
    field = {}
    key = "temperature_2m"
    chunk = None
    for stamp in sorted(read(HERE / "data/model.json")["hours"]):
        t = datetime.fromisoformat(stamp[:-1])
        part = index(t)
        if part != chunk:
            store = original if part <= 5200 else supplement
            if a.fetch and part == 5201:
                store.mkdir(parents=True, exist_ok=True)
                tile(store, key, part)
            metadata, values = read_checked(store, key, part)
            require(values.shape[-1] == 96, "Unexpected tile duration")
            sources[str(part)] = metadata
            chunk = part
        ix = ((t - START) // H) - chunk * 96
        require(0 <= ix < 96, "Chunk index")
        samples = {
            s: extract(g, metadata["crop"], values[:, :, ix]) for s, g in sites.items()
        }
        require(
            all(-60 < x < 60 for v in samples.values() for x in v),
            "Check input Celsius",
        )
        field[stamp] = dict(model_C=samples)
    require(
        set(sources) == {"ground", "5197", "5198", "5199", "5200", "5201"}
        and len(field) == 224,
        "Temperature coverage",
    )
    return dict(sources=sources, sites=sites, hours=field)


def compare(a):
    weather, sites = runs(a.project, a.prior, a.cache)
    put("receipts.json", sites, False)
    wind, _ = states(
        {
            "pairs": read(
                a.project / "Observations/Cairo_Stations/Wind_Pairing/data/pairs.json"
            ),
            "masts": read(COOL / "data/masts.json"),
        }
    )
    data = history(a, sites)
    field = data["hours"]
    source = read(HERE / "data/contrast.json")
    out = {}
    for window, series in schedule().items():
        cases = {}
        for method in METHODS:
            c = evaluation(series, weather, field, wind, method)
            baseline = source["results"][window]["comparisons"][method]
            require(
                c["eligible"] == baseline["eligible"] == len(series), "Paired coverage"
            )
            for site in SITES:
                k = c["thermometers"][site]
                reference = baseline["thermometers"][site]
                require(
                    k["n"] == reference["n"] and k["observed"] == reference["observed"],
                    "Changed temperatures",
                )
            for ch in ("both", "ferrania"):
                ref = baseline[ch]
                require(
                    c[ch]["errors"]["observed"] == ref["errors"]["observed"],
                    "Changed measured contrast",
                )

                def count(t):
                    return t["counts"]["warm_warm"] + t["counts"]["warm_other"]

                require(count(c[ch]) == count(ref), "Sign mismatch")
            cases[method] = c
        out[window] = cases
        print(window, cases["hour"]["both"]["counts"], flush=True)
    data.update(
        comparisons=out,
        input_hash=digest(HERE / "data/contrast.json"),
        instant_deg_C=["bilinear", "nearest coordinate"],
    )
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    arguments(p)
    p.add_argument("--regional", type=Path, required=True)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    put("icon.json", compare(args), args.write)
