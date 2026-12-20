"""Diagnostic using only published input definitions and local SIRA CSVs."""

import argparse
import csv
from datetime import datetime
from hashlib import sha256
import io
import struct
from pathlib import Path
from statistics import mean

from observations import H, HERE, LOW, OUT, TIMES, load, read_prior

WIND = {
    "ME00338": ("DEGO - GIRINI", "e00687b92311364bfa0d13db2c46f88998fceaf2b766c83fb0aceea433d15b2e"),
    "ME00200": ("COLLE DI CADIBONA", "b9771b6ff730030050fdf83d5eff4e2f96a568f45e3e5d97c6053f4036c40bae"),
}
TEMPS = ["ME00325", "ME00077", "ME00075"]
TEMP = "TEMPERATURA - TEMPERATURA MEDIA DELL'ARIA (Gradi_C)"
SPEED = "VENTO - INTENSITÀ MEDIA DEL VENTO (m/s)"
DIRECTION = "VENTO - DIREZIONE DI PROVENIENZA DEL VENTO PREVALENTE (Gradi_Nord)"
FORMAT = "%d/%m/%Y %H:%M"


def read_csv(path, site, channel, digest):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == digest, f"Source revision at {site}"
    current = None
    values = {}
    for row in csv.reader(io.StringIO(data.decode("cp1252"))):
        if not row:
            continue
        if row[0] == "Stazione":
            assert row[1] == site
        if row[0] == "Parametro":
            current = row[1]
        if current != channel or len(row) != 5 or row[0] == "Inizio rilevazione":
            continue
        t, end = [datetime.strptime(s, FORMAT) for s in row[:2]]
        assert end - t == H and t.minute == 0 and t not in values
        if row[-1] == "Sì" and row[2]:
            values[t] = float(row[2].replace(",", "."))
    assert values
    return values


def diagnostic(project, weather, wind):
    prior = read_prior(project)
    history = project / "Transport/Coastal_December/Transient/Assimilation"
    therm = load(history / "Valley_Weather/data/temperatures.json")
    fields = {}
    for code in TEMPS:
        r = next(a for a in therm if a["station"] == code and a["first_utc"].startswith("2026"))
        fields[code] = read_csv(weather/(code+"-2026.csv"), r["name"], TEMP, r["sha256"])
    panels = load(project / "Transport/Coastal_December/WRF/Verification/ICON/data/panels.json")
    for code, (site, digest) in WIND.items():
        fields[code] = read_csv(wind/(code+".csv"), site, SPEED, digest)
        bearing = read_csv(wind/(code+".csv"), site, DIRECTION, digest)
        # Rebuild the public panel hash directly from decimal m/s and hourly starts.
        pairs = bytearray()
        for i in range(1080):
            t = datetime(2026, 11, 1) + i*H
            speed, direction = fields[code][t], bearing[t]
            if speed < LOW or not 0 < direction <= 360:
                direction = float("nan")
            pairs.extend(struct.pack("<dd", speed, direction))
        assert sha256(pairs).hexdigest() == panels["2026-"+code]["data_sha256"]
    times = sorted(t for t in prior if t >= datetime(2026, 11, 1))
    assert len(times) == 1079 and max(times) == datetime(2026,12,15,22)
    common = [t for t in times if all(t in series for series in fields.values()) and
              all(t-3*H in fields[key] for key in TEMPS[:2])]

    def count(sub):
        return dict(n=len(sub), calms=sum(prior[t][0] < LOW for t in sub),
                    dates=len(set(t.date() for t in sub)))

    def contrast(sub):
        fav = {}
        for t in sub:
            floor = [fields[key][t] for key in TEMPS[:2]]
            warm = fields[TEMPS[2]][t] > max(floor)
            fall = all(fields[key][t] < fields[key][t-3*H] for key in TEMPS[:2])
            fav[t] = dict(upper_warmer=warm, both_cooling=fall, both_conditions=warm and fall)
        groups = {}
        for k in ("upper_warmer", "both_cooling", "both_conditions"):
            groups[k] = {"yes": count([t for t in sub if fav[t][k]]),
                         "no": count([t for t in sub if not fav[t][k]])}
        return groups

    def wind_values(sub):
        return {key: {"n": len(sub), "mean_m_s": round(mean(fields[key][t] for t in sub), 6),
                      "calms": sum(fields[key][t] < LOW for t in sub)}
                for key in WIND}

    result = dict(available=len(times), complete=len(common), wind_inputs={
        k: dict(site=v[0], sha256=v[1]) for k,v in WIND.items()
    }, comparisons={})
    for key, sub in {
        "november": [t for t in common if t.month == 11],
        "six_days": [t for t in common if t in TIMES],
        "rest_december": [t for t in common if t.month == 12 and t not in TIMES],
    }.items():
        night = [t for t in sub if t.hour >= 20 or t.hour < 6]
        result["comparisons"][key] = {
            "all": count(sub), "thermal": contrast(sub), "night": contrast(night),
            "mazzucca_calm": wind_values([t for t in sub if prior[t][0] < LOW]),
            "mazzucca_other": wind_values([t for t in sub if prior[t][0] >= LOW]),
        }
    assert len(set(common) & set(TIMES)) == 144
    assert sum(prior[t][0] < LOW for t in times) == 209
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("temperatures", type=Path)
    cli.add_argument("wind_2026", type=Path)
    cli.add_argument("--project", type=Path, default=HERE.parents[4])
    args = cli.parse_args()
    result = diagnostic(args.project, args.temperatures, args.wind_2026)
    assert result == load(OUT / "thermal.json")
    print("SIRA wind and temperature inputs and all paired contrasts agree.")
