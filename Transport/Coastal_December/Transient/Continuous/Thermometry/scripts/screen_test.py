"""Matched hourly air temperatures and concurrent calms. No station adjustment."""

import argparse
from datetime import datetime, timedelta
from math import fsum, isfinite, sqrt
from statistics import median

from capture_screen import (
    HERE,
    SITES,
    START,
    FERRANIA,
    MONTENOTTE,
    CAIRO,
    read,
    require,
    put,
    digest,
    arguments,
    runs,
)

H = timedelta(hours=1)
COOL = next(
    HERE.parent.parent / p
    for p in ("Nested/Cooling", "nested/cooling")
    if (HERE.parent.parent / p).is_dir()
)
BLOCKS = dict(
    six_days=(START, 144),
    four_days=(START + 48 * H, 96),
    first=(START + 42 * H, 24),
    second=(START + 114 * H, 24),
    later=(datetime(2026, 12, 15, 23), 72),
)
WINDOWS = [(48, 56), (94, 105), (115, 127)]
MODES = ("hour", "start", "end", "nearest", "same_cycle")


def iso(t):
    return t.isoformat() + "Z"


def schedule():
    dates = {}
    for key, (t, n) in BLOCKS.items():
        dates[key] = [t + i * H for i in range(n)]
    overlap = [START + i * H for a, b in WINDOWS for i in range(a, b)]
    require(
        len(overlap) == 31 and set(overlap) <= set(dates["four_days"]), "Overlap hours"
    )
    dates["with_pass"] = overlap
    for i, (a, b) in enumerate(WINDOWS, 1):
        dates[f"spell{i}"] = [START + j * H for j in range(a, b)]
    return dates


def average(values):
    return fsum(values) / len(values) if values else None


def scores(pairs):
    if not pairs:
        return dict(n=0)
    obs, calc = zip(*pairs, strict=True)
    require(
        all(isfinite(float(v)) for s in (obs, calc) for v in s), "Nonfinite temperature"
    )
    diff = [y - x for x, y in pairs]
    return dict(
        n=len(pairs),
        observed=average(obs),
        model=average(calc),
        bias=average(diff),
        mae=average([abs(v) for v in diff]),
        rmse=sqrt(average([v * v for v in diff])),
        median_error=median(diff),
    )


def states(m):
    """Check all nominal OPAS hours against the cooling ledger wherever they overlap."""
    p = m["pairs"]
    later = m["masts"]["stations"]["1043"]["hours"]
    t0 = datetime.fromisoformat(p["first"]) - H
    series = {t0 + i * H: row[0] for i, row in enumerate(p["values"])}
    overlap = set()
    for stamp, x in later.items():
        t = datetime.fromisoformat(stamp[:-1])
        v = x["speed_m_s"]
        if t in series:
            require(v == series[t], "Mismatched Mazzucca wind histories")
            overlap.add(t)
        series[t] = v
    require(len(overlap) >= 2 * 30, "Insufficient Mazzucca intersection")
    for t, v in series.items():
        require(v is None or (isfinite(v) and 0 <= v < 100), "Invalid Mazzucca speed")
    return series, len(overlap)


def wind_status(v):
    if v is None:
        return "missing"
    return "calm" if v < 0.5 else "wind"


def field(t, model, mode):
    a, b = model[iso(t)], model[iso(t + H)]
    if mode == "same_cycle" and a["init"] != b["init"]:
        return None
    col = int(mode == "nearest")
    fraction = {"start": 0, "end": 1}.get(mode, 0.5)
    result = {}
    for k in SITES:
        xa, xb = (s["model_C"][k][col] for s in [a, b])
        result[k] = (1 - fraction) * xa + fraction * xb
    return result


def estimate(temperatures, two):
    c = temperatures[MONTENOTTE]
    valleys = [temperatures[k] for k in ((FERRANIA, CAIRO) if two else (FERRANIA,))]
    if c is None or None in valleys:
        return None
    return c - max(valleys)


def sign(x, y):
    return ("warm" if x > 0 else "other") + "_" + ("warm" if y > 0 else "other")


def matrix(pairs, wind):
    # Rows are measured first. Positive means warmer upland.
    labels = ("warm_warm", "warm_other", "other_warm", "other_other")
    table = {k: [] for k in labels}
    for t, (x, y) in pairs.items():
        table[sign(x, y)].append(t)
    counts = {k: len(v) for k, v in table.items()}
    offsets = {}
    for d in (-1, 0, 1):
        groups = {}
        for label, times in table.items():
            w = [wind_status(wind[t + d * H]) for t in times]
            groups[label] = dict(
                calm=w.count("calm"), available=len(w) - w.count("missing")
            )
        offsets[str(d)] = groups
    return dict(errors=scores(list(pairs.values())), counts=counts, calms=offsets)


def evaluation(dates, raw, model, wind, mode):
    calc = {}
    observed = {}
    for t in dates:
        y = field(t, model, mode)
        if y is None:
            continue
        calc[t] = y
        observed[t] = {k: raw[k].get(t) for k in SITES}
    direct = {}
    for k in SITES:
        direct[k] = scores(
            [(observed[t][k], calc[t][k]) for t in calc if observed[t][k] is not None]
        )
    contrasts = {}
    for two, name in ((True, "both"), (False, "ferrania")):
        values = {}
        for t in calc:
            x = estimate(observed[t], two)
            if x is not None:
                values[t] = (x, estimate(calc[t], two))
        contrasts[name] = matrix(values, wind)
    return dict(eligible=len(calc), thermometers=direct, **contrasts)


def recalculate(a):
    temperature, ids = runs(a.project, a.prior, a.cache)
    put("receipts.json", ids, False)
    inputs = {
        "pairs": a.project / "Observations/Cairo_Stations/Wind_Pairing/data/pairs.json",
        "model": HERE / "data/model.json",
        "masts": COOL / "data/masts.json",
        "hours": HERE.parent / "data/coincidence.json",
    }
    source = {k: read(p) for k, p in inputs.items()}
    wind, common = states(source)
    model = source["model"]["hours"]
    require(
        source["model"]["columns"] == ["linear", "nearest"] and len(model) == 224,
        "Weather panel",
    )
    high = {
        START + i * H
        for low, high in source["hours"]["pass_intervals"]
        for i in range(low, high)
    }
    dates = schedule()
    require(
        [t for t in dates["four_days"] if t in high and wind_status(wind[t]) == "calm"]
        == dates["with_pass"],
        "Matched calm runs changed",
    )
    by_window = {}
    for k, hours in dates.items():
        changes = [
            iso(t) for t in hours if model[iso(t)]["init"] != model[iso(t + H)]["init"]
        ]
        cases = {
            mode: evaluation(hours, temperature, model, wind, mode) for mode in MODES
        }
        by_window[k] = dict(
            hours=len(hours),
            start=iso(hours[0]),
            end=iso(hours[-1] + H),
            changed_cycles=changes,
            comparisons=cases,
        )
        for channel in ("both", "ferrania"):
            b = cases["hour"][channel]
            print(k, channel, b["counts"], "bias", round(b["errors"].get("bias", 0), 3))
    signs = {}
    for t in dates["six_days"] + dates["later"]:
        actual = {k: temperature[k].get(t) for k in SITES}
        contrasts = [estimate(actual, two) for two in (True, False)]
        signs[iso(t)] = {
            "positive": [x > 0 if x is not None else None for x in contrasts],
            "calm": [wind_status(wind[t + j * H]) for j in (-1, 0, 1)],
        }
    return dict(
        input_hashes={
            p.name: digest(p) for p in [*inputs.values(), HERE / "data/receipts.json"]
        },
        units="deg C or K for differences",
        offset="OPAS hour minus SIRA hour",
        common_wind_labels=common,
        hourly_classes=signs,
        results=by_window,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    arguments(p)
    args = p.parse_args()
    put("contrast.json", recalculate(args), args.write)
