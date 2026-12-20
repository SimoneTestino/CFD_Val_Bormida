"""Read the same WRF screen fields used as weather inputs. No correction for altitude."""

import argparse
from datetime import datetime, timedelta
from pathlib import Path
import math
import sys
import numpy as np
from pyproj import Transformer
from scipy.spatial import Delaunay

from capture_screen import HERE, SITES, START, read, require, put, digest

PROJECT = HERE.parent.parent
COOL = next(
    PROJECT / p for p in ("Nested/Cooling", "nested/cooling") if (PROJECT / p).is_dir()
)
sys.path.insert(0, str(HERE.parent / "scripts"))
from window import fingerprint  # noqa: E402

H = timedelta(hours=1)
LATER = datetime(2026, 12, 15, 17)
CRS = Transformer.from_crs(4326, 32632, always_xy=True)


def iso(t):
    return t.isoformat() + "Z"


def trajectory(sites, x, y, h):
    src = np.column_stack((x.ravel(), y.ravel()))
    tri = Delaunay(src)
    z = h.ravel()
    result = {}
    for key in SITES:
        card = sites[key]["site"]
        point = np.asarray(CRS.transform(card["longitude"], card["latitude"]))
        ix = int(tri.find_simplex(point))
        require(ix >= 0, "Site outside WRF crop")
        nod = tri.simplices[ix]
        jac = tri.transform[ix]
        b = jac[:2] @ (point - jac[2])
        weights = np.r_[b, 1 - b.sum()]
        require(weights.min() >= -1e-10, "Extrapolation")
        displacement = np.linalg.norm(src - point, axis=1)
        nearby = int(np.argmin(displacement))
        require(
            np.linalg.norm(weights @ src[nod] - point) < 1e-6
            and displacement[nearby] < 4200,
            "Projection mismatch",
        )
        blended = float(weights @ z[nod])
        result[key] = dict(
            x_m=float(point[0]),
            y_m=float(point[1]),
            grid_ids=nod.tolist(),
            weights=weights.tolist(),
            model_height_m=blended,
            height_difference_m=blended - card["elevation_m"],
            nearest=nearby,
            nearest_distance_m=float(displacement[nearby]),
            nearest_height_m=float(z[nearby]),
        )
    return result


def screen(d, meta, path):
    require(
        str(d["utc"]) == meta["utc"]
        and str(d["etag"]) == meta["etag"]
        and str(d["source"]) == meta["url"]
        and meta["file"] == path.name,
        "Weather identity",
    )
    require(fingerprint(d) == meta["arrays_sha256"], "Weather checksum")
    temp = d["T2"].astype("float64") - 273.15
    require(
        temp.shape == d["hgt"].shape == (32, 30)
        and -60 < np.min(temp) <= np.max(temp) < 60,
        "Temperature field",
    )
    return temp.ravel()


def extract(values, points):
    out = {}
    for k, g in points.items():
        linear = math.fsum(
            v * values[j] for j, v in zip(g["grid_ids"], g["weights"], strict=True)
        )
        near = values[g["nearest"]]
        out[k] = (float(linear), float(near))
    return out


def series(regional, later):
    early = HERE.parent / "data/atmosphere.json"
    further = COOL / "data/forcing.json"
    temperature = HERE / "data/receipts.json"
    sites = read(temperature)
    hours = {}
    grid = None
    points = None
    for cache, t0, size, rows in (
        (regional, START, 145, read(early)["hours"]),
        (later, LATER, 79, read(further)["episodes"]["later"]),
    ):
        require(len(rows) == size, "Unexpected hourly window")
        for i, row in enumerate(rows):
            meta = row["low"]
            time = t0 + i * H
            stamp = iso(time)
            require(
                meta["utc"] == stamp and stamp not in hours,
                "Discontinuous or duplicate WRF timestamp",
            )
            path = cache / "wrf-profiles" / time.strftime("%d-%H.npz")
            with np.load(path, allow_pickle=False) as d:
                temp = screen(d, meta, path)
                geom = [d[k] for k in ("x_m", "y_m", "hgt")]
                if grid is None:
                    grid = geom
                    points = trajectory(sites, *grid)
                for x, y in zip(grid, geom, strict=True):
                    require(np.array_equal(x, y), "Grid changed between snapshots")
                hours[stamp] = dict(init=meta["init"], model_C=extract(temp, points))
        print(len(hours), "endpoints authenticated", flush=True)
    return dict(
        columns=["linear", "nearest"],
        crs="EPSG:32632",
        level="WRF T2",
        input_hashes={p.name: digest(p) for p in [early, further, temperature]},
        sites=points,
        hours=hours,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("regional", "later"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    pairs = series(args.regional, args.later)
    put("model.json", pairs, args.write)
    for code, r in pairs["sites"].items():
        print(
            code,
            "height difference %.1f m, nearest %.1f m"
            % (r["height_difference_m"], r["nearest_distance_m"]),
        )
