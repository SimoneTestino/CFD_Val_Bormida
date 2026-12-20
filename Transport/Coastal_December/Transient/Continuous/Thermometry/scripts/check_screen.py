"""Independent portable check of all published classes and counts. No external files required."""

from datetime import datetime, timedelta
from hashlib import sha256
import json
from math import isclose, isfinite
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
ONE = timedelta(hours=1)
PERIODS = {
    "six_days": (0, 144),
    "four_days": (48, 144),
    "first": (42, 66),
    "second": (114, 138),
    "later": (311, 383),
    "spell1": (48, 56),
    "spell2": (94, 105),
    "spell3": (115, 127),
}
BASE = datetime(2026, 12, 3)
SITES = ("ME00325", "ME00077", "ME00075", "ME00214")
TAGS = ["other_other", "other_warm", "warm_other", "warm_warm"]


def ensure(ok, label):
    if not ok:
        raise ValueError(label)


def validate(r, n, mean):
    ensure(r["n"] == n and isclose(r["model"], mean, abs_tol=1e-8), "Paired model mean")
    ensure(
        isclose(r["observed"] + r["bias"], r["model"], abs_tol=1e-8), "Bias convention"
    )
    ensure(all(isfinite(float(v)) for v in r.values()), "Missing statistic")
    ensure(
        abs(r["bias"]) <= r["mae"] + 1e-10 and r["mae"] <= r["rmse"] + 1e-10,
        "Error bounds",
    )


def weather(model, t, kind):
    x = model[stamp(t)]
    y = model[stamp(t + 1)]
    if kind == "same_cycle" and x["init"] != y["init"]:
        return None

    def value(k):
        a, b = x["model_C"][k], y["model_C"][k]
        return {
            "start": a[0],
            "end": b[0],
            "nearest": (a[1] + b[1]) / 2,
            "same_cycle": (a[0] + b[0]) / 2,
            "hour": (a[0] + b[0]) / 2,
        }[kind]

    F, C, M, S = map(value, SITES)
    return dict(
        zip(
            (*SITES, "both", "ferrania"),
            (F, C, M, S, M - max(F, C), M - F),
            strict=True,
        )
    )


def stamp(i):
    return (BASE + i * ONE).isoformat() + "Z"


def replay(data, field, alternative=None):
    hours = data["hourly_classes"]
    model = field["hours"]
    ensure(
        set(hours) == {stamp(i) for i in [*range(144), *range(311, 383)]},
        "Temperature classes",
    )
    ensure(
        set(model) == {stamp(i) for i in [*range(145), *range(305, 384)]},
        "Temperature samples",
    )
    for label, obs in hours.items():
        ensure(
            len(obs["positive"]) == 2 and all(type(v) is bool for v in obs["positive"]),
            "Contrast flags",
        )
        ensure(not obs["positive"][0] or obs["positive"][1], "Impossible sign pair")
        ensure(
            len(obs["calm"]) == 3 and set(obs["calm"]) <= {"calm", "wind", "missing"},
            "Calm flags",
        )
        nxt = (datetime.fromisoformat(label[:-1]) + ONE).isoformat() + "Z"
        if nxt in hours:
            ensure(hours[nxt]["calm"][:2] == obs["calm"][1:], "OPAS clock continuity")
    dates = {k: list(range(a, b)) for k, (a, b) in PERIODS.items()}
    dates["with_pass"] = sum([dates["spell" + str(i)] for i in (1, 2, 3)], [])
    ensure(
        len(dates["with_pass"]) == 31
        and all(hours[stamp(i)]["calm"][1] == "calm" for i in dates["with_pass"]),
        "Calm spells",
    )
    ensure(set(data["results"]) == set(dates), "Comparison periods")
    n = 0
    for name, ids in dates.items():
        target = data["results"][name]
        ensure(
            [target["start"], target["end"], target["hours"]]
            == [stamp(ids[0]), stamp(ids[-1] + 1), len(ids)],
            "Support labels",
        )
        ensure(
            target["changed_cycles"]
            == [
                stamp(j)
                for j in ids
                if model[stamp(j)]["init"] != model[stamp(j + 1)]["init"]
            ],
            "Weather cycles",
        )
        modes = ("hour", "start", "end", "nearest")
        if alternative is None:
            modes += ("same_cycle",)
            series, summaries = model, target["comparisons"]
        else:
            series, summaries = alternative["hours"], alternative["comparisons"][name]
            ensure(
                set(series) == set(model) and set(summaries) == set(modes),
                "Other field coverage",
            )
        for kind in modes:
            sample = {i: s for i in ids if (s := weather(series, i, kind)) is not None}
            r = summaries[kind]
            ensure(len(sample) == r["eligible"] > 0, "Cycle subset")
            for key in (*SITES, "both", "ferrania"):
                summary = r["thermometers"][key] if key in SITES else r[key]["errors"]
                ref = target["comparisons"][kind]
                other = ref["thermometers"][key] if key in SITES else ref[key]["errors"]
                ensure(summary["observed"] == other["observed"], "Station reference")
                validate(
                    summary,
                    len(sample),
                    sum(s[key] for s in sample.values()) / len(sample),
                )
            for ix, key in enumerate(("both", "ferrania")):
                c = r[key]
                seq = {
                    i: TAGS[2 * hours[stamp(i)]["positive"][ix] + (s[key] > 0)]
                    for i, s in sample.items()
                }
                for tag in TAGS:
                    chosen = [i for i in seq if seq[i] == tag]
                    ensure(len(chosen) == c["counts"][tag], "Sign table")
                    for delta in (-1, 0, 1):
                        raw = [hours[stamp(i)]["calm"][1 + delta] for i in chosen]
                        ensure(
                            c["calms"][str(delta)][tag]
                            == {
                                "calm": raw.count("calm"),
                                "available": len(raw) - raw.count("missing"),
                            },
                            "Wind clocks",
                        )
                        n += 1
    return n


def packets():
    bundles = {
        p.name: json.loads(p.read_bytes())
        for p in (DATA / "receipts.json", DATA / "model.json", DATA / "contrast.json")
    }
    a, b, c = (bundles[k + ".json"] for k in ("receipts", "model", "contrast"))
    for name in ("model.json", "receipts.json"):
        ensure(
            sha256((DATA / name).read_bytes()).hexdigest() == c["input_hashes"][name],
            "Input changed " + name,
        )
    ensure(
        b["input_hashes"]["receipts.json"] == c["input_hashes"]["receipts.json"],
        "Locations",
    )
    for code in SITES:
        meta = a[code]
        ensure(
            meta["intersection"]
            == {
                "identical": 312,
                "different": 0,
                "new_only": 0,
                "old_only": 0,
                "used": 384,
            },
            "Overlap",
        )
        site = meta["site"]
        geometry = b["sites"][code]
        ensure(
            site["code"] == code and meta["followup"]["station"] == code,
            "Record identity",
        )
        ensure(
            isclose(
                geometry["model_height_m"] - site["elevation_m"],
                geometry["height_difference_m"],
                abs_tol=1e-8,
            ),
            "Ground offset",
        )
        ensure(
            isclose(sum(geometry["weights"]), 1, abs_tol=1e-10)
            and len(set(geometry["grid_ids"])) == 3,
            "Triangle",
        )
    return c, b


if __name__ == "__main__":
    print("Paired sign, calm and coverage counts checked:", replay(*packets()))
