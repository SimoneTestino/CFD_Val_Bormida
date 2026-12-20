"""Verify temperature station cards and hourly temperature archives. Original files stay outside Git."""

import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re
import sys
import time
from urllib.request import urlopen


HERE = Path(__file__).resolve().parents[1]
CARD = "https://ambientepub.regione.liguria.it/SiraQualMeteo/script_annali/StazioneCMIRL.asp?stazione="
FERRANIA, CAIRO, MONTENOTTE, PEAK = "ME00325", "ME00077", "ME00075", "ME00214"
SITES = (FERRANIA, CAIRO, MONTENOTTE, PEAK)
START = datetime(2026, 12, 3)
END = datetime(2026, 12, 19)
CUT = datetime(2026, 12, 16)


def require(ok, label):
    if not ok:
        raise ValueError(label)


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def put(filename, result, write):
    path = HERE / "data" / filename
    data = (
        json.dumps(result, sort_keys=True, allow_nan=False, separators=(",", ":"))
        + "\n"
    ).encode()
    if write:
        stage = path.with_suffix(".tmp")
        stage.write_bytes(data)
        stage.replace(path)
    require(path.read_bytes() == data, "Changed " + filename)


def point(card, key, name):
    cells = re.findall(r"<TD[^>]*>([^<]*)</TD>", card.decode("cp1252"), re.I)
    require(
        len(cells) >= 16
        and cells[0].startswith("Stazione: ")
        and [cells[i] for i in [3, 4, 9, 14]]
        == [name, "Longitudine", "Latitudine", "Altezza sul livello del mare (m)"],
        "Unexpected SIRA location card " + key,
    )
    lon, lat, height = (float(cells[i]) for i in (8, 13, 15))
    require(
        8 < lon < 8.6 and 44 < lat < 44.6 and 100 < height < 1600,
        "Outside station envelope",
    )
    return dict(
        code=key,
        omirl=cells[0].split()[-1],
        name=name,
        longitude=lon,
        latitude=lat,
        elevation_m=height,
        card=CARD + key,
        card_sha256=hashlib.sha256(card).hexdigest(),
    )


def obtain(path, grab, fetch, check):
    if not path.exists():
        require(fetch, "Missing " + path.name)
        raw = grab()
        check(raw)
        staging = path.with_suffix(path.suffix + ".partial")
        staging.write_bytes(raw)
        staging.replace(path)
        time.sleep(0.65)
    return check(path.read_bytes())


def join(earlier, later):
    same = {t for t in later if t in earlier and earlier[t] == later[t] and t < CUT}
    changed = {t for t in later if t in earlier and earlier[t] != later[t] and t < CUT}
    missing = {t for t in earlier if START <= t < CUT and t not in later}
    added = {t for t in later if t < CUT and t not in earlier}
    merged = {t: v for t, v in earlier.items() if START <= t < CUT}
    merged.update({t: v for t, v in later.items() if CUT <= t < END})
    metadata = dict(
        identical=len(same),
        different=len(changed),
        new_only=len(added),
        old_only=len(missing),
        used=sum(v is not None for v in merged.values()),
    )
    return merged, metadata


def runs(project, prior, cache, get=False):
    weather = (
        project / "Transport/Coastal_December/Transient/Assimilation/Valley_Weather"
    )
    sys.path.insert(0, str(weather / "scripts"))
    import thermometers as t

    require(set(t.STATIONS) == set(SITES), "Thermometer set")
    files = read(weather / "data/temperatures.json")
    temperatures, receipts = {}, {}
    if get:
        cache.mkdir(exist_ok=True, parents=True)
    for k in SITES:
        name = t.STATIONS[k]
        station = obtain(
            cache / (k + ".html"),
            lambda: urlopen(CARD + k, timeout=60).read(),
            get,
            lambda b: point(b, k, name),
        )
        earlier, old = t.parse(
            (prior / (k + "-2026.csv")).read_bytes(), k, datetime(2026, 1, 1), CUT
        )
        require(old in files, "Temperature archive changed " + k)
        recent, new = obtain(
            cache / (k + ".csv"),
            lambda: t.remote(project, k, START, END),
            get,
            lambda b: t.parse(b, k, START, END),
        )
        temperatures[k], comparison = join(earlier, recent)
        receipts[k] = dict(
            site=station, prior=old, followup=new, intersection=comparison
        )
        print(
            k,
            station["name"],
            station["elevation_m"],
            new["accepted"],
            comparison,
            flush=True,
        )
    require(
        len({r["site"]["omirl"] for r in receipts.values()}) == 4,
        "Duplicate station card",
    )
    return temperatures, receipts


def arguments(parser):
    for k in ("project", "prior", "cache"):
        parser.add_argument("--" + k, type=Path, required=True)
    parser.add_argument("--write", action="store_true")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    arguments(p)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    _, records = runs(args.project, args.prior, args.cache, args.fetch)
    put("receipts.json", records, args.write)
