"""Coverage, minimum frequency shifts and rolling-window context for 19 masts."""

from pathlib import Path
import argparse
import hashlib
import json
from fractions import Fraction
from statistics import median

HERE = Path(__file__).resolve().parents[1]
LABELS = ["N", "NE", "E", "SE", "S", "SW", "W", "NW"]
BANDS = ["0.5–<2", "2–<5", "≥5"]
MODES = {
    "joint": ["calm"] + [v + " " + k for v in BANDS for k in LABELS],
    "direction": ["calm"] + LABELS,
    "speed": ["calm"] + BANDS,
}


def sources(project):
    coast = project / "Transport" / "Coastal_December"
    return dict(
        sites=coast / "WRF/Network/data/stations.json",
        year=coast / "WRF/Verification/ICON/data/annual-inputs.json",
        short=coast / "Transient/Assimilation/data/prior.json",
    )


def require(cond, explanation):
    if not cond:
        raise ValueError(explanation)


def read(path):
    return json.loads(path.read_bytes())


def put(path, result, write):
    payload = (
        json.dumps(
            result,
            ensure_ascii=False,
            sort_keys=True,
            allow_nan=False,
            separators=(",", ":"),
        )
        + "\n"
    ).encode()
    if write:
        path.write_bytes(payload)
    require(path.read_bytes() == payload, "Changed output " + path.name)


def verify_input(blocks, project):
    paths = sources(project)
    keys = set(read(paths["sites"])["stations"])
    require(len(keys) == 19 and set(blocks["sites"]) == keys, "Unexpected masts")
    require(
        blocks["utc_start"] == ["2025-12-01", "2026-12-03"]
        and blocks["days"] == [365, 6]
        and blocks["overlapping_hours_checked"] == 216,
        "Unexpected periods",
    )
    require(
        blocks["receipts"]
        == {k: hashlib.sha256(p.read_bytes()).hexdigest() for k, p in paths.items()},
        "Original source receipt changed",
    )
    for k, days in blocks["sites"].items():
        require(len(days) == 371, "Incomplete calendar at " + k)
        for d in days:
            require(
                len(d) == 29
                and all(type(x) is int and x >= 0 for x in d)
                and sum(d) == 24,
                "Daily totals at " + k,
            )
    return keys


def histogram(row, mode):
    if mode == "joint":
        return [row[1]] + row[5:]
    if mode == "direction":
        return [row[1]] + [sum(row[5 + i :: 8]) for i in range(8)]
    if mode == "speed":
        return [row[1]] + [
            row[2 + i] + sum(row[5 + 8 * i : 13 + 8 * i]) for i in range(3)
        ]
    raise ValueError(mode)


def combine(days):
    return [sum(col) for col in zip(*days, strict=True)]


def tv(a, b):
    """Minimum frequency that must change bin. Compare exact ratios at ties."""
    n, m = sum(a), sum(b)
    require(n and m, "No classified hours")
    return Fraction(
        sum(abs(x * m - y * n) for x, y in zip(a, b, strict=True)), 2 * n * m
    )


def cautious(a, b, na, nb):
    """Conservative bounds over every assignment of the unclassified hours."""
    require(0 < na >= sum(a) and 0 < nb >= sum(b), "Coverage outside range")
    sums = na * nb
    few = sum(max(x * nb, y * na) for x, y in zip(a, b, strict=True))
    many = sum(min(x * nb, y * na) for x, y in zip(a, b, strict=True))
    return max(0, Fraction(few - sums, sums)), Fraction(sums - many, sums)


def enough(k, n):
    return 10 * k >= 9 * n


def rolling(days, width, inclusive):
    tot = combine(days)
    for start in range(len(days) - width + 1):
        a = combine(days[start : start + width])
        b = tot if inclusive else [x - y for x, y in zip(tot, a, strict=True)]
        if enough(sum(a), width * 24) and enough(
            sum(b), 24 * (len(days) - (0 if inclusive else width))
        ):
            yield tv(a, b)


def stats(points, t):
    return dict(
        count=len(points),
        closer=sum(p < t for p in points),
        same=sum(p == t for p in points),
        farther=sum(p > t for p in points),
        median=float(median(points)) if points else None,
    )


def period(days, width, mode):
    require(len(days) >= width * 2 + 1, "Not enough days")
    m = [histogram(d, mode) for d in days]
    reference = m[:-width]
    a, b = combine(m[-width:]), combine(reference)
    na, nb = 24 * width, 24 * len(reference)
    n, k = sum(a), sum(b)
    valid = enough(n, na) and enough(k, nb)
    out = dict(
        usable=valid,
        sample=a,
        reference=b,
        hours=[n, k],
        unclassified=[na - n, nb - k],
        possible_starts=len(reference) - width + 1,
    )
    if not valid:
        return out
    distance = tv(a, b)
    delta = [x * k - y * n for x, y in zip(a, b, strict=True)]
    bounds = cautious(a, b, na, nb)
    require(bounds[0] <= distance <= bounds[1], "Out of missing-data bounds")

    def edge(p):
        return dict(
            classes=[MODES[mode][i] for i, x in enumerate(delta) if x == p],
            difference=p / (n * k),
        )

    out.update(
        distance=float(distance),
        bounds=list(map(float, bounds)),
        uncovered_reference_share=sum(y for x, y in zip(a, b, strict=True) if x == 0)
        / k,
        excess=edge(max(delta)),
        shortfall=edge(min(delta)),
        excluding=stats(list(rolling(reference, width, False)), distance),
        inclusive=stats(list(rolling(reference, width, True)), distance),
    )
    return out


def summarise(raw, project):
    keys = verify_input(raw, project)
    results = {}
    for code in sorted(keys):
        data = raw["sites"][code]
        results[code] = {}
        for label, count in [("winter", 90), ("year", 365)]:
            results[code][label] = {
                str(width): {
                    method: period(data[:count] + data[-width:], width, method)
                    for method in MODES
                }
                for width in (4, 6)
            }
    return dict(groups=MODES, sites=results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=HERE.parents[3])
    parser.add_argument("--write", action="store_true")
    a = parser.parse_args()
    p = HERE / "data/calendar-days.json"
    result = summarise(read(p), a.project)
    result["input_sha256"] = hashlib.sha256(p.read_bytes()).hexdigest()
    put(HERE / "data/calendar.json", result, a.write)
    print("Exact replay of 228 period / site / classification checks")
    for key in ("ME00338", "ME00200", "ME00045"):
        for label in ("year", "winter"):
            x = result["sites"][key][label]["4"]["joint"]
            if not x["usable"]:
                print(key, label, "Insufficient coverage", x["hours"])
                continue
            print(
                key,
                label,
                round(x["distance"] * 100, 2),
                x["excluding"]["closer"],
                x["excluding"]["count"],
                x["excess"]["classes"],
                x["shortfall"]["classes"],
            )


if __name__ == "__main__":
    main()
