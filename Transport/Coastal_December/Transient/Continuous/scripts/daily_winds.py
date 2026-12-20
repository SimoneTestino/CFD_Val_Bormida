"""Verify the two published weather receipts and export daily frequency counts."""

import argparse
from datetime import datetime, timedelta
import hashlib
from pathlib import Path
import math
from weather_calendar import HERE, sources, read, put, require, verify_input


def bin_id(speed, direction):
    """0 missing speed, 1 calm, 2:5 speed only, 5:29 crossed classes."""
    if math.isnan(speed):
        require(math.isnan(direction), "Bearing without speed")
        return 0
    require(0 <= speed < 100, "Invalid speed in source panel")
    if speed < 0.5:
        require(math.isnan(direction), "Calm with resolved bearing")
        return 1
    band = 0 if speed < 2 else 1 if speed < 5 else 2
    if math.isnan(direction):
        return 2 + band
    require(0 < direction <= 360, "Invalid or ambiguous direction in source panel")
    return 5 + 8 * band + int(((direction + 22.5) % 360) // 45)


def timestamps(start, n):
    return [(start + timedelta(hours=i)).isoformat() + "Z" for i in range(n)]


def panel_dates():
    return [
        t
        for month in (2, 5, 8, 12)
        for t in timestamps(
            datetime(2026, month, 1 if month == 12 else 5),
            24 * (15 if month == 12 else 3),
        )
    ]


def sha(a):
    return hashlib.sha256(a.astype("<f8").tobytes()).hexdigest()


def extract(year, short, project):
    paths = sources(project)
    import numpy as np

    keys = list(read(paths["sites"])["stations"])
    annual = read(paths["year"])["stations"]
    observed = read(paths["short"])["sha256_f64"]
    with (
        np.load(year, allow_pickle=False) as a,
        np.load(short, allow_pickle=False) as b,
    ):
        ta, tb = a["t"].tolist(), b["utc"].tolist()
        require(
            ta == timestamps(datetime(2025, 11, 1), 395 * 24) and tb == panel_dates(),
            "Timestamps",
        )
        require(
            len(keys) == 19 and a["sites"].tolist() == b["sites"].tolist() == keys,
            "Station order",
        )
        s, d = a["speed"], a["direction"]
        v, q = b["speed"], b["bearing"]
    require(
        s.shape == d.shape == (9480, 19) and v.shape == q.shape == (576, 19),
        "Array shapes",
    )
    for j, key in enumerate(keys):
        require(
            sha(np.column_stack([s[:, j], d[:, j]])) == annual[key]["sha256"],
            f"Annual record {key}",
        )
    require(
        sha(v) == observed["speed"] and sha(q) == observed["bearing"], "Short record"
    )
    ia = {t: i for i, t in enumerate(ta)}
    ib = {t: i for i, t in enumerate(tb)}
    joint = sorted(set(ia) & set(ib))
    require(len(joint) == 216, "Overlap")
    for x, y in ((s, v), (d, q)):
        require(
            np.array_equal(
                x[[ia[t] for t in joint]], y[[ib[t] for t in joint]], equal_nan=True
            ),
            "Overlapping observations changed",
        )
    starts = timestamps(datetime(2026, 12, 3), 144)
    skip = [ib[t] for t in starts]
    rows = np.column_stack([np.r_[s[720:, i], v[skip, i]] for i in range(len(keys))])
    angles = np.column_stack([np.r_[d[720:, i], q[skip, i]] for i in range(len(keys))])
    require(
        ta[720:] == timestamps(datetime(2025, 12, 1), 365 * 24), "Calendar mismatch"
    )
    days = {}
    for j, k in enumerate(keys):
        buckets = []
        for start in range(0, len(rows), 24):
            count = [0] * 29
            for i in range(start, start + 24):
                count[bin_id(float(rows[i, j]), float(angles[i, j]))] += 1
            buckets.append(count)
        days[k] = buckets
    out = dict(
        utc_start=["2025-12-01", "2026-12-03"],
        days=[365, 6],
        overlapping_hours_checked=len(joint),
        receipts={
            k: hashlib.sha256(p.read_bytes()).hexdigest() for k, p in paths.items()
        },
        sites=days,
    )
    verify_input(out, project)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("annual", type=Path)
    p.add_argument("short", type=Path)
    p.add_argument("--project", type=Path, default=HERE.parents[3])
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    source = extract(args.annual, args.short, args.project)
    put(HERE / "data/calendar-days.json", source, args.write)
    print(
        "19 anemometers, 216 common UTC hours verified, 365 + 6 complete calendar days"
    )
