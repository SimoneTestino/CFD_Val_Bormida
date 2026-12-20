"""Verify daily wind bins from original regional CSV files without the model arrays."""

import argparse
import csv
from datetime import datetime, timedelta
from decimal import Decimal
import hashlib
import io
import json
from pathlib import Path
from collections import Counter

DATA = Path(__file__).resolve().parents[1] / "data"
WINDOWS = {
    "2025": (datetime(2025, 11, 1), 61),
    "additional": (datetime(2026, 1, 1), 304),
    "2026": (datetime(2026, 11, 1), 45),
}
FIELDS = {
    "VENTO - DIREZIONE DI PROVENIENZA DEL VENTO PREVALENTE (Gradi_Nord)": "direction",
    "VENTO - INTENSITÀ MEDIA DEL VENTO (m/s)": "speed",
}
ONE = timedelta(hours=1)


def check(test, label):
    if not test:
        raise ValueError(label)


def parse(raw, first, days):
    """Match both hour boundaries, provider acceptance and trailer totals."""
    stamps = {
        (first + ONE * i).strftime("%d/%m/%Y %H:%M"): first + ONE * i
        for i in range(24 * days + 1)
    }
    records = {}
    name = None
    count = None
    start = False
    nlines = 0
    sites = set()
    station_key = False
    for row in csv.reader(io.StringIO(raw.decode("cp1252")), strict=True):
        if not row:
            continue
        tag = row[0]
        if tag == "Stazione":
            check(
                name is None and not station_key and len(row) == 2,
                "Missing provider totals",
            )
            sites.add(row[1])
            station_key = True
        elif tag == "Parametro":
            check(
                len(row) == 2 and name is None and station_key and row[1] in FIELDS,
                "Unknown field",
            )
            name = FIELDS[row[1]]
            check(name not in records, "Field repeated")
            records[name] = {}
            station_key = False
            nlines = 0
            count = None
        elif row == ["Nessun dato presente"]:
            check(name and not start, "Invalid absence")
            name = None
        elif tag == "Inizio rilevazione":
            check(
                name
                and not start
                and row[1:] == ["Fine rilevazione", "Valore", "Dataset", "Valido"],
                "CSV column order",
            )
            start = True
        elif tag == "Dati letti":
            check(
                start and count is None and len(row) == 2 and nlines == int(row[1]),
                "Provider total",
            )
            count = nlines
        elif tag == "Dati validi":
            check(
                start
                and count is not None
                and len(row) == 2
                and len(records[name]) == int(row[1]),
                "Provider accepted total",
            )
            start = False
            name = None
        else:
            check(
                start
                and count is None
                and len(row) == 5
                and row[3] == "Tutti i dati"
                and row[4] == "Sì",
                "Unexpected data row",
            )
            at = stamps[row[0]]
            check(
                stamps[row[1]] - at == ONE and at not in records[name],
                "Duration or duplicate",
            )
            x = Decimal(row[2])
            check(x.is_finite(), "Invalid reading")
            if name == "speed":
                check(
                    0 <= x < 100 and x * 10 == int(x * 10), "Speed precision or units"
                )
            else:
                check(-1 <= x <= 360 and x == int(x), "Bearing precision or units")
            records[name][at] = x
            nlines += 1
    check(
        not station_key
        and name is None
        and not start
        and set(records) == {"speed", "direction"}
        and len(sites) == 1,
        "Incomplete station file",
    )
    return records


def classify(v, d):
    if v is None:
        return 0, "unknown_speed"
    if v < Decimal("0.5"):
        return 1, "calm"
    b = sum(v >= t for t in (2, 5))
    if d is None or d <= 0:
        return (2, 3, 4)[b], {-1: "code_minus_one", 0: "code_zero", None: "unreported"}[
            d
        ]
    # The archive reports integer degrees, so use integer intervals.
    first = (5, 13, 21)[b]
    rotated = 0 if d >= 338 else sum(d > t for t in (22, 67, 112, 157, 202, 247, 292))
    return first + rotated, "resolved"


def aggregate(root, station, expected):
    records = {"speed": {}, "direction": {}}
    receipts = {}
    for tag, (date, length) in WINDOWS.items():
        p = root / tag / (station + ".csv")
        raw = p.read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if p.with_suffix(".json").exists():
            rec = json.loads(p.with_suffix(".json").read_bytes())
            check(
                rec["sha256"] == digest and rec["station"] == station,
                "Local source receipt",
            )
        values = parse(raw, date, length)
        for k, r in values.items():
            check(records[k].keys().isdisjoint(r.keys()), "Panel overlap")
            records[k].update(r)
        receipts[tag] = {
            "sha256": digest,
            "speed": len(values["speed"]),
            "direction": len(values["direction"]),
        }
    totals = {}
    dates = [datetime(2025, 12, 1) + timedelta(days=k) for k in range(365)] + [
        datetime(2026, 12, 3) + timedelta(days=k) for k in range(6)
    ]
    for day, bar in zip(dates, expected, strict=True):
        sample = [0] * 29
        count = totals.setdefault(
            "reference"
            if day < datetime(2026, 12, 1)
            else "lead_in"
            if day.day <= 4
            else "comparison",
            Counter(),
        )
        for h in range(24):
            at = day + ONE * h
            index, label = classify(
                *(records[k].get(at) for k in ("speed", "direction"))
            )
            sample[index] += 1
            count[label] += 1
        check(
            sample == bar,
            station + " " + str(day.date()) + ": weather panel and original CSV differ",
        )
    return {"receipts": receipts, "availability": totals}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("--write", action="store_true")
    a = parser.parse_args()
    daily = json.loads((DATA / "calendar-days.json").read_bytes())["sites"]
    result = {k: aggregate(a.capture, k, bar) for k, bar in daily.items()}
    path = DATA / "calendar-receipts.json"
    blob = (json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n").encode()
    if a.write:
        path.write_bytes(blob)
    check(blob == path.read_bytes(), "Station receipts changed")
    print(
        len(result) * len(WINDOWS),
        "source CSVs matched",
        sum(
            sum(v[f] for f in ("speed", "direction"))
            for item in result.values()
            for v in item["receipts"].values()
        ),
        "input readings",
    )
    print(sum(len(v) for v in daily.values()), "daily histograms verified")


if __name__ == "__main__":
    main()
