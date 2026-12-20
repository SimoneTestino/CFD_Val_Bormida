"""Wind observed at another mast during reported Mazzucca calms."""

from pathlib import Path
from statistics import median
import argparse
import hashlib
from itertools import groupby
from math import fsum, isfinite
from datetime import datetime
import timing
from check_calendar_csv import parse, WINDOWS
from weather_calendar import require
from weather_calendar import put, read, HERE, histogram

PASS = "ME00200"
DEGO = "ME00338"


def category(v):
    require(
        v is not None and 0 <= v < 100 and isfinite(v), "Speed outside source range"
    )
    return sum(v >= x for x in (0.5, 2, 5))


def runs(mask):
    return [len(list(g)) for k, g in groupby(mask) if k]


def summary(xs):
    if not xs:
        return None
    return dict(
        mean=fsum(xs) / len(xs), median=median(xs), minimum=min(xs), maximum=max(xs)
    )


def pair(obs, external, first):
    """Table rows at Mazzucca, columns at the other mast. Gaps interrupt runs."""
    n = len(obs)
    require(n > 0 and n % 24 == 0 and len(external) == n, "Whole aligned days")
    table = [[0] * 5 for _ in range(4)]
    overlap = []
    unknown = []
    gap = []
    for i, (y, v) in enumerate(zip(obs, external, strict=True)):
        row = category(y)
        column = 4 if v is None else category(v)
        table[row][column] += 1
        if column == 4:
            unknown.append(timing.UTC[first + i])
        joint = row == 0 and column == 3
        overlap.append(joint)
        if joint:
            gap.append(v - y)
    simultaneous = runs(overlap)
    require(table[0][3] == sum(simultaneous), "Run lengths")
    require(sum(sum(r) for r in table) == n, "Hours not reconciled")
    return dict(
        table=table,
        unmatched_utc=unknown,
        overlap_duration_h=simultaneous,
        speed_gap_m_s=summary(gap),
    )


def test_model(obs, external, model):
    require(
        len(obs) == len(model) == len(external) > 0
        and all(x is not None for x in external),
        "Pass coverage",
    )
    out = {}
    for key, high in [("at_least_5", True), ("below_5", False)]:
        selection = [
            i for i, y in enumerate(obs) if y < 0.5 and (external[i] >= 5) == high
        ]
        series = [model[i] for i in selection]
        out[key] = dict(
            n=len(series),
            observed=summary([obs[i] for i in selection]),
            simulated=summary(series),
            at_pass=summary([external[i] for i in selection]),
            hits=sum(x < 0.5 for x in series),
        )
    require(
        sum(t["n"] for t in out.values()) == sum(x < 0.5 for x in obs),
        "Missing calm hour",
    )
    return out


def outcome(obs, masts, models, first):
    sub = {k: pair(obs, s, first) for k, s in masts.items()}
    modeled = {k: test_model(obs, masts[PASS], m) for k, m in models.items()}
    return dict(masts=sub, models=modeled)


def observations(project):
    p = project / timing.OBS
    source = read(p)
    o = timing.series(source)
    t0 = datetime.fromisoformat(source["first"]) - timing.HOUR
    idx = int((timing.ANCHOR - t0) / timing.HOUR)
    raw = [v[0] for v in source["values"][idx - 1 : idx + 145]]
    require(
        len(raw) == 146 and raw[1:] == o and 0 <= raw[0] < 100, "Mazzucca station clock"
    )
    station = HERE / ("Mazzucca" if (HERE / "Mazzucca").is_dir() else "mazzucca")
    grid = read(station / "data/surface.json")
    geog = read(station / "data/results.json")["geometry"]
    wind = read(HERE / "data/wind-check.json")
    models = {
        k: timing.probe(grid, geog, k, wind["locations"]["1043"]) for k in timing.FIELDS
    }
    for k, m in models.items():
        timing.authenticate(
            raw[1:-1], m, wind["mazzucca"]["blocks"]["all"]["scores"][k]
        )
    return raw, models, wind


def external(root, counts, receipts):
    result = {}
    for k, record in receipts.items():
        raw = (root / "2026" / (k + ".csv")).read_bytes()
        require(
            hashlib.sha256(raw).hexdigest() == record["receipts"]["2026"]["sha256"],
            "Changed mast capture " + k,
        )
        source = parse(raw, *WINDOWS["2026"])["speed"]
        speed = [
            float(source[t]) if t in source else None
            for t in (datetime.fromisoformat(c[:-1]) for c in timing.UTC)
        ]
        for j, hist in enumerate(counts["sites"][k][-6:]):
            actual = [0] * 4
            for u in speed[24 * j : 24 * j + 24]:
                if u is not None:
                    actual[category(u)] += 1
            require(actual == histogram(hist, "speed"), "Daily marginals " + k)
        result[k] = speed
    return result


def calculate(data, models, masts):
    periods = {"all": (0, 144), "after_spinup": (48, 144)} | {
        str(i + 3): (i * 24, i * 24 + 24) for i in range(2, 6)
    }
    blocks = {}
    for tag, (a, b) in periods.items():
        blocks[tag] = {
            str(d): outcome(
                data[a + 1 + d : b + 1 + d],
                {k: v[a:b] for k, v in masts.items()},
                {k: v[a:b] for k, v in models.items()},
                a,
            )
            for d in (-1, 0, 1)
        }
    return blocks


def audit(blocks, raw, models, wind, expected):
    require(set(blocks) == {"all", "after_spinup", "5", "6", "7", "8"}, "Periods")
    for key, doc in blocks.items():
        a, b = (
            (0, 144)
            if key == "all"
            else (48, 144)
            if key == "after_spinup"
            else (24 * (int(key) - 3), 24 * (int(key) - 2))
        )
        require(set(doc) == {"-1", "0", "1"}, "Shifts")
        for d, frame in doc.items():
            short = raw[a + 1 + int(d) : b + 1 + int(d)]
            count = [sum(category(v) == j for v in short) for j in range(4)]
            require(set(frame["masts"]) == set(expected["sites"]), "Mast inventory")
            for k, station in frame["masts"].items():
                table = station["table"]
                require(
                    len(table) == 4
                    and all(
                        len(r) == 5 and all(type(v) is int and v >= 0 for v in r)
                        for r in table
                    ),
                    "Contingency shape",
                )
                require([sum(r) for r in table] == count, "Mazzucca marginals")
                rows = expected["sites"][k][365 + a // 24 : 365 + b // 24]
                total = [sum(t) for t in zip(*rows, strict=True)]
                require(
                    [sum(t) for t in zip(*table, strict=True)]
                    == histogram(total, "speed") + [total[0]],
                    "Second mast marginals",
                )
                require(
                    len(station["unmatched_utc"]) == total[0], "Missing observations"
                )
                require(
                    sum(station["overlap_duration_h"]) == table[0][3], "Overlap totals"
                )
                gap = station["speed_gap_m_s"]
                require((gap is None) == (table[0][3] == 0), "Gap availability")
                if gap is not None:
                    require(
                        4.5 < gap["minimum"] <= gap["median"] <= gap["maximum"],
                        "Matched wind gap",
                    )
            compared = frame["masts"][PASS]["table"][0][3]
            for f, m in models.items():
                sample = frame["models"][f]
                require(
                    sample["at_least_5"]["n"] == compared
                    and sample["below_5"]["n"] == count[0] - compared,
                    "Model subsets",
                )
                hits = sum(
                    y < 0.5 and x < 0.5 for y, x in zip(short, m[a:b], strict=True)
                )
                require(
                    sum(block["hits"] for block in sample.values()) == hits,
                    "Hit counts",
                )
                if d == "0":
                    spec = wind["mazzucca"]["blocks"][key]["scores"][f]
                    require(
                        hits == spec["hits"] and count[0] == spec["calm"],
                        "Disagreement with published model audit",
                    )
    for shift in ("-1", "0", "1"):
        for k, r in blocks["after_spinup"][shift]["masts"].items():
            for i, line in enumerate(r["table"]):
                for j, v in enumerate(line):
                    require(
                        sum(
                            blocks[str(t)][shift]["masts"][k]["table"][i][j]
                            for t in range(5, 9)
                        )
                        == v,
                        "Day partition",
                    )


def high_intervals(values):
    """Half-open ranges, indexed from 3 December 00 UTC. No shifted clock."""
    require(
        len(values) == 144 and all(v is not None and 0 <= v < 100 for v in values),
        "Pass chronology",
    )
    mask = [int(v >= 5) for v in values]
    return [
        [i, j]
        for i, j in zip(
            [k for k in range(144) if mask[k] and (k == 0 or not mask[k - 1])],
            [k + 1 for k in range(144) if mask[k] and (k == 143 or not mask[k + 1])],
            strict=True,
        )
    ]


def decode(ranges):
    values = [False] * 144
    before = -1
    for p, q in ranges:
        require(
            type(p) is int and type(q) is int and before < p < q <= len(values),
            "Malformed pass interval",
        )
        values[p:q] = [True] * (q - p)
        before = q
    return values


def check_pass_clock(published, raw, models, blocks):
    """An independent replay with the disclosed pass classes and the two station vectors."""
    all_hours = decode(published)
    for k, (a, b) in {
        "all": (0, 144),
        "after_spinup": (48, 144),
        "5": (48, 72),
        "6": (72, 96),
        "7": (96, 120),
        "8": (120, 144),
    }.items():
        high = all_hours[a:b]
        for offset in (-1, 0, 1):
            frame = blocks[k][str(offset)]
            obs = raw[a + 1 + offset : b + 1 + offset]
            record = frame["masts"][PASS]
            indices = [h for h, w in enumerate(obs) if w < 0.5]
            joint = [h for h in indices if high[h]]
            require(record["table"][0][3] == len(joint), "Joint marginal")
            for j in range(4):
                require(
                    sum(high[t] and category(w) == j for t, w in enumerate(obs))
                    == record["table"][j][3],
                    "Mast speed groups",
                )
            require(not record["unmatched_utc"], "Pass series has a gap")
            spans = []
            for h in joint:
                if h - 1 not in joint:
                    spans.append(1)
                else:
                    spans[-1] += 1
            require(spans == record["overlap_duration_h"], "Event lengths")
            for key, sel in [
                ("at_least_5", joint),
                ("below_5", [t for t in indices if not high[t]]),
            ]:
                ref = None
                for field, field_values in models.items():
                    sample = frame["models"][field][key]
                    require(sample["n"] == len(sel), "Class denominator")
                    require(
                        sample["observed"] == summary([obs[t] for t in sel]),
                        "Observed speed subset",
                    )
                    predicted = [field_values[a + t] for t in sel]
                    require(
                        sample["simulated"] == summary(predicted), "Model speed subset"
                    )
                    require(
                        sample["hits"] == sum(v < 0.5 for v in predicted),
                        "Calm detection by group",
                    )
                    if sel:
                        reported = sample["at_pass"]
                        require(
                            (ref is None or ref == reported)
                            and 0
                            <= reported["minimum"]
                            <= reported["mean"]
                            <= reported["maximum"]
                            < 100,
                            "Reported pass speed",
                        )
                        if key == "at_least_5":
                            require(reported["minimum"] >= 5, "Pass threshold")
                            gap = record["speed_gap_m_s"]
                            require(
                                abs(
                                    gap["mean"]
                                    - reported["mean"]
                                    + sample["observed"]["mean"]
                                )
                                < 1e-10,
                                "Wind gap mismatch",
                            )
                        else:
                            require(reported["maximum"] < 5, "Below threshold")
                        ref = reported
                    else:
                        require(sample["at_pass"] is None, "Empty class")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture", type=Path)
    parser.add_argument("--project", type=Path, default=HERE.parents[3])
    parser.add_argument("--write", action="store_true")
    a = parser.parse_args()
    require(not a.write or a.capture, "Supply source archive to rebuild")
    data = HERE / "data"
    path = data / "coincidence.json"
    frequencies = read(data / "calendar-days.json")
    receipts = read(data / "calendar-receipts.json")
    raw, models, record = observations(a.project)
    if a.capture:
        masts = external(a.capture, frequencies, receipts)
        blocks = calculate(raw, models, masts)
        high = high_intervals(masts[PASS])
    else:
        blocks = read(path)["results"]
        high = read(path)["pass_intervals"]
    audit(blocks, raw, models, record, frequencies)

    check_pass_clock(high, raw, models, blocks)

    def sha(p):
        return hashlib.sha256(p.read_bytes()).hexdigest()

    result = dict(
        bins_m_s=["[0,0.5)", "[0.5,2)", "[2,5)", "[5,100)"],
        extra_column="missing external speed",
        axes=["Mazzucca", "other mast"],
        offset="OPAS hour minus mast hour",
        input_hashes={
            p.name: sha(p)
            for p in (
                a.project / timing.OBS,
                data / "wind-check.json",
                data / "calendar-days.json",
                data / "calendar-receipts.json",
            )
        },
        pass_intervals=high,
        results=blocks,
    )
    put(path, result, a.write)
    print("Checked 342 tables, each with timing and both station marginals")
    for period in ("after_spinup", "all"):
        print(
            period,
            [(k, m["masts"][PASS]["table"][0]) for k, m in blocks[period].items()],
        )


if __name__ == "__main__":
    main()
