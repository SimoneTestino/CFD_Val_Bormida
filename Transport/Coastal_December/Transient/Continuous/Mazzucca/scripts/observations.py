"""Reconstruct the dated OPAS wind extract without overwriting prior observations."""

from collections import Counter
from datetime import datetime, timedelta
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "data"
H = timedelta(hours=1)
BEGIN = datetime(2026, 12, 3)
TIMES = [BEGIN + i * H for i in range(144)]
LOW = 0.5
OPERATOR = "OPERATORE_PRIMO_LIVELLO"
AUTO = "STRUMENTALE"
FORMAT = "%d-%m-%Y %H"
CODES = {"1043", "1044", "1045", "1047", "1187"}


def load(p):
    return json.loads(p.read_bytes())


def clock(label):
    return datetime.strptime(label, FORMAT) - H


def row_hash(rows):
    data = json.dumps(rows, ensure_ascii=False, separators=(",", ":")) + "\n"
    return sha256(data.encode()).hexdigest()


def read_prior(project):
    obs = project / "Observations/Cairo_Stations/Wind_Pairing/data/pairs.json"
    old = load(obs)
    assert old["columns"][:2] == ["speed", "from_deg"]
    assert old["units"][:2] == ["m/s", "°"]
    assert len(old["values"]) == 1056
    source = old["source"]["1043"]
    assert all(r["status"] == {OPERATOR: 720} for r in (source["first"], source["second"]))
    start = datetime.fromisoformat(old["first"]) - H
    seq = {start+i*H: tuple(row[:2]) for i, row in enumerate(old["values"])}
    tr = project / "Transport/Coastal_December/Transient"
    extra = load(tr / "Assimilation/Local_History/data/new-hours.json")
    assert extra["flag"] == OPERATOR and extra["station"] == "1043"
    assert extra["older_sha256"] == source["second"]["sha256"]
    assert len(extra["values"]) == 48
    for i, row in enumerate(extra["values"]):
        t = datetime.fromisoformat(extra["first_label"]) + (i-1)*H
        assert seq.get(t) == ((None, None) if i < 24 else None)
        seq[t] = tuple(row)
    assert len(seq) == 1080 and all(v is not None and d is not None for v, d in seq.values())
    return seq


def compress(capture, prior):
    # The receipt retains response and wind-only digests. Null rows need no payload.
    receipts = load(capture / "sources.json")
    extra = {}
    seen = dict(prior)
    for r in receipts:
        rows = load(capture / r["local"])
        assert row_hash(rows) == r["wind_sha256"]
        r["flag_runs"] = [[key, len(list(g))] for key, g in groupby(rows, lambda z: z[3])]
        if r["code"] == "1043":
            for label, v, d, flag in rows:
                t = clock(label)
                pair = float(v), float(d)
                if t in seen:
                    assert seen[t] == pair
                else:
                    extra[label] = [v, d, flag]
                    seen[t] = pair
        else:
            assert all(v is None and d is None for label, v, d, flag in rows)
    return dict(provider="ARPAL via ISPRA OPAS", licence="IODL 2.0",
                columns=["OPAS label", "VEL. VENTO", "DIR. VENTO", "VALIDAZIONE"],
                station="1043", additions=[[k, *v] for k, v in extra.items()],
                receipts=receipts)


def records(prior, bundle):
    # Rebuild all 7,205 wind rows, including empty channels and contiguous QA runs.
    extra = bundle["additions"]
    assert len(extra) == 97 and bundle["station"] == "1043"
    union = {t: (v, d, OPERATOR) for t, (v, d) in prior.items()}
    for label, v, d, flag in extra:
        t = clock(label)
        assert t not in union
        union[t] = (float(v), float(d), flag)
    assert max(union)-min(union) == H*(len(union)-1)
    assert all(0 <= v < 100 and 0 <= d <= 360 for v, d, q in union.values())
    assert len(bundle["receipts"]) == 10
    assert {(r["code"], r["channel"]) for r in bundle["receipts"]} == {
        (code, ch) for code in CODES for ch in ("val", "nrt")
    }
    channels = {}
    for r in bundle["receipts"]:
        rows = []
        first = datetime.strptime(r["first_label"], FORMAT)
        for flag, num in r["flag_runs"]:
            for _ in range(num):
                label = (first+len(rows)*H).strftime(FORMAT)
                v = d = None
                if r["code"] == "1043":
                    speed, bearing, status = union[clock(label)]
                    assert flag == status
                    v, d = f"{speed:.1f}", f"{bearing:.1f}"
                    assert (float(v), float(d)) == (speed, bearing)
                rows.append([label, v, d, flag])
        assert rows[-1][0] == r["last_label"]
        assert len(rows) == r["number"]
        assert sum(v is not None for _, v, d, q in rows) == r["available_speed"]
        assert row_hash(rows) == r["wind_sha256"]
        if r["code"] == "1043":
            channels[r["channel"]] = {clock(t): (v, d, q) for t, v, d, q in rows}
    keys = set(channels["val"]) & set(channels["nrt"])
    assert all(channels["val"][t] == channels["nrt"][t] for t in keys)
    assert all(t in keys and union[t][2] == OPERATOR for t in TIMES)
    level = {t for t, (_, _, q) in union.items() if q == OPERATOR}
    fresh = {t for t, (_, _, q) in union.items() if q == AUTO}
    assert sorted(fresh) == [datetime(2026,12,18,23)+i*H for i in range(25)]
    assert len(level) == 1152 and len(keys) == 696

    def period(times):
        return dict(n=len(times), first_utc=min(times).isoformat()+"Z",
                    last_utc=max(times).isoformat()+"Z",
                    calms=sum(union[t][0] < LOW for t in times),
                    zeros=sum(union[t][0] == 0 for t in times))

    runs = []
    for calm, hours in groupby(TIMES, lambda t: union[t][0] < LOW):
        if calm:
            runs.append(period(list(hours)))
    low = Counter(str(union[t][0]) for t in TIMES if union[t][0] <= LOW)
    return dict(common_val_nrt=len(keys), common_prior_val=len(set(prior)&set(channels["val"])),
                first_level=period(level), added_first_level=period(level-set(prior)),
                provisional_19_CET=period(sorted(fresh)[:-1]),
                provisional_19_UTC=period(sorted(fresh)[1:]), six_days=period(TIMES),
                low_bins=dict(sorted(low.items())), runs_inside_window=runs)
