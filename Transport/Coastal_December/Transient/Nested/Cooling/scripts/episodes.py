"""Fetch one cropped WRF snapshot per hour, retaining digests and model cycle."""

from argparse import ArgumentParser
from datetime import datetime, timedelta
from pathlib import Path
import shutil
import sys
import time

HERE = Path(__file__).resolve().parents[1]
NEST = HERE.parent
TRANSIENT = NEST.parent
CONT = next(
    TRANSIENT / v for v in ("Continuous", "continuous") if (TRANSIENT / v).is_dir()
)
sys.path[:0] = [
    str(CONT / "scripts"),
    str(TRANSIENT / "scripts"),
    str(NEST / "scripts"),
]
from window import acquire, read, require, save, utc, install, GRID, file  # noqa: E402

DATA = HERE / "data"
EPISODES = {
    "first": (datetime(2026, 12, 4, 12), 30),
    "second": (datetime(2026, 12, 7, 12), 30),
    "later": (datetime(2026, 12, 15, 17), 78),
}
HOUR = timedelta(hours=1)


def names(key):
    start, n = EPISODES[key]
    return [start + i * HOUR for i in range(n + 1)]


def fetch(project, regional, cache, get, only_later=False):
    install(project)
    early = read(CONT / "data" / "atmosphere.json")
    require(early["crop_native_ij_exclusive"] == GRID, "Different crop")
    old = {w["low"]["utc"]: w for w in early["hours"]}
    for folder in ("wrf-profiles", "wrf-aloft", "wrf-receipts"):
        if get:
            (cache / folder).mkdir(exist_ok=True, parents=True)
    records = {}
    for key in EPISODES:
        if only_later and key != "later":
            continue
        parent = cache if key == "later" else regional
        rows = []
        for t in names(key):
            stamp = utc(t)
            raw = old.get(stamp)
            require((raw is None) == (key == "later"), "Crossed time windows")
            cached = all(
                (parent / k / file(t)).is_file() for k in ("wrf-profiles", "wrf-aloft")
            )
            require(cached or (get and key == "later"), "Missing archived inputs")
            if not cached:
                require(
                    shutil.disk_usage(parent).free > 5500 * 1024**2, "Insufficient disk"
                )
            for attempt in range(4):
                try:
                    pair = acquire(
                        t, project, parent, None, raw["low"] if raw else None
                    )
                    break
                except (KeyboardInterrupt, ValueError, AssertionError):
                    raise
                except Exception:
                    if attempt == 3:
                        raise
                    time.sleep(2 ** (attempt + 1))
            require(not raw or pair == raw, "Weather changed")
            rows.append(pair)
            print(key, stamp, pair["upper"]["nlev"], pair["low"]["init"], flush=True)
        records[key] = rows
    return dict(crop_native_ij_exclusive=GRID, episodes=records)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for v in ("project", "regional", "cache"):
        p.add_argument(v, type=Path)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    out = fetch(a.project, a.regional, a.cache, a.fetch)
    target = DATA / "forcing.json"
    if a.write:
        if target.exists():
            require(read(target) == out, "Refuse to replace an earlier forcing")
        else:
            save(target, out)
    require(read(target) == out, "Published forcing changed")
    print(sum(map(len, out["episodes"].values())), "endpoints matched")
