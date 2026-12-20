"""Audit the three cooling windows using only observations and site metadata.

Run 'python3 -B scripts/mast_data.py PROJECT' for an offline check of masts.json
against CFD_Val_Bormida. For full source replay add --cache OBSERVATIONS
--panel measurements-2026.npz --points-12 NETWORK --points-16 VERIFICATION.
NETWORK and VERIFICATION contain the 12 and 16 December Bergalli GeoJSON
captures, respectively. --opas CAPTURE also verifies all ten original wind
extracts against Continuous/Mazzucca. --fetch only populates missing public
feeds and OMIRL exports. Rolling feeds move and cannot replace dated captures.
--write creates a new file once. Verification never overwrites a reference.
"""

from argparse import ArgumentParser
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
from pathlib import Path
import sys
from unittest.mock import patch
from urllib.parse import urlencode

import numpy as np

from episodes import DATA, EPISODES, HOUR, read, require, utc

COAST = Path("Transport/Coastal_December")
NET = COAST / "WRF/Network/data"
VER = COAST / "WRF/Verification/data"
TRANSIENT = COAST / "Transient"
MAZ = TRANSIENT / "Continuous/Mazzucca/data"
OUTPUT = DATA / "masts.json"
FROZEN_SHA256 = "3dc42c03d8429a2a962552cb357e20033bb7a0e63c219683b564ece9319b450d"
BOX = [431000, 4904000, 455000, 4928000]
MARGIN = 3000
OMIRL = ("ME00338", "ME00200")
BERGALLI = "PIE-004201900"
FERRERE = "LIMET-Ferrere"
PADDING = 2
SPINUP = 6
TIMES = {
    key: [start + i * HOUR for i in range(-PADDING, n + PADDING)]
    for key, (start, n) in EPISODES.items()
}
GRID = [t for block in TIMES.values() for t in block]
LABELS = [utc(t) for t in GRID]
EARLY = [utc(t) for k in ("first", "second") for t in TIMES[k]]


def encode(obj):
    return (
        json.dumps(
            obj,
            ensure_ascii=False,
            sort_keys=True,
            allow_nan=False,
            separators=(",", ":"),
        )
        + "\n"
    ).encode()


def schedule():
    require(
        list(map(len, TIMES.values())) == [34, 34, 82] and len(set(LABELS)) == 150,
        "Window lengths or overlap",
    )
    return {
        key: dict(
            start_utc=utc(t),
            stop_utc=utc(t + n * HOUR),
            evaluation_start_utc=utc(t + SPINUP * HOUR),
            spinup_hours=SPINUP,
            pad_hours=PADDING,
            first_label_utc=utc(TIMES[key][0]),
            last_label_utc=utc(TIMES[key][-1]),
        )
        for key, (t, n) in EPISODES.items()
    }


def edge(x, y):
    return round(min(x - BOX[0], y - BOX[1], BOX[2] - x, BOX[3] - y), 3)


def site(row):
    keep = (
        "name",
        "network",
        "latitude",
        "longitude",
        "elevation_m",
        "x_m",
        "y_m",
        "grid_convergence_deg",
        "anemometer_height_m",
        "direction_height_m",
        "short_code",
        "municipality",
        "sira_card",
        "card_sha256",
    )
    return dict(
        {k: row[k] for k in keep if k in row}, edge_m=edge(row["x_m"], row["y_m"])
    )


def inventory(project):
    within = {}
    for stem in ("stations", "piemonte", "context"):
        for code, row in read(project / NET / (stem + ".json"))["stations"].items():
            if edge(row["x_m"], row["y_m"]) >= 0:
                require(code not in within, "Repeated identifier")
                within[code] = site(row)
    for row in read(project / TRANSIENT / "data/stations.json")["sites"]:
        x, y = row["main"]["utm_m"]
        if edge(x, y) < 0:
            continue
        if row["id"] in within:
            ref = within[row["id"]]
            require(math.dist((x, y), (ref["x_m"], ref["y_m"])) < 1, "Site discrepancy")
        else:
            lon, lat = row["main"]["lonlat"]
            within[row["id"]] = dict(
                name=row["name"],
                network="air receptor",
                latitude=lat,
                longitude=lon,
                x_m=x,
                y_m=y,
                edge_m=edge(x, y),
                source=row["source"],
            )
    station = read(project / MAZ / "station.json")
    maz = within["1043"]
    require(
        station["id"] == "1043"
        and station["name"] == maz["name"]
        and station["lon_lat"] == [maz["longitude"], maz["latitude"]]
        and (station["elevation_m"], station["nominal_m_agl"], station["height_year"])
        == (343, 10, 2025),
        "Mazzucca station identity",
    )
    maz.update(
        elevation_m=343,
        anemometer_height_m=10,
        direction_height_m=10,
        height_year=2025,
        height_status="Nominal in 2025. Installation in December 2026 unconfirmed.",
    )
    for code in OMIRL:
        within[code]["height_status"] = "Height above ground unverified."
    for code in (*OMIRL, "1043", BERGALLI):
        require(within[code]["edge_m"] >= MARGIN, "Station within the edge zone")
    excluded = {}
    for code, item in within.items():
        if item["edge_m"] < MARGIN:
            reason = "Air receptor within 3 km of the boundary. No wind series used."
        elif code in ("1044", "1045", "1047", "1187"):
            reason = "Both ISPRA OPAS channels have empty speed and direction fields."
        elif code == FERRERE:
            reason = "Cumulus wind feeds end in June. No data in either December chart request."
        else:
            require(code in (*OMIRL, "1043", BERGALLI), "Check additional site " + code)
            continue
        excluded[code] = dict(item, reason=reason)
    return within, excluded


def calendar_receipts(project, cache, fetch, n):
    old = read(project / TRANSIENT / "Continuous/data/availability.json")["ferrere"]
    urls = {k: n.SOURCES[k] for k in ("omirl-Vento.json", "velv", "idir")}
    urls.update(
        {
            "004201900.geojson": n.PIE + "velv/004201900.geojson",
            "004201900.dirv.geojson": n.PIE + "dirv/004201900.geojson",
        }
    )
    for name in ("winddata", "wdirdata"):
        urls[name + ".json"] = old["files"][name]["url"]
    urls["chart.json"] = (
        old["chart_receipt"]["url"].split("?")[0]
        + "?"
        + urlencode(
            dict(startFrom="2026-12-15 13:00:00", end="2026-12-19 04:00:00", bucket=60)
        )
    )
    receipts = {}
    for name, url in urls.items():
        path = cache / name
        meta = cache / (name + ".receipt.json")
        if fetch and not path.exists():
            body = n.curlopen(url, timeout=20).read()
            require(len(body) <= 1000000, "Review feed size")
            json.loads(body)
            path.write_bytes(body)
            n.save(
                meta,
                dict(
                    url=url,
                    utc=datetime.now(timezone.utc).isoformat(),
                    sha256=n.digest(path),
                ),
            )
        row = read(meta)
        require(
            row["url"] == url and row["sha256"] == n.digest(path),
            "Source receipt " + name,
        )
        receipts[name] = row
    for name in ("winddata", "wdirdata"):
        require(
            receipts[name + ".json"]["sha256"] == old["files"][name]["sha256"],
            "Review Ferrere",
        )
    require(
        old["chart_rows"] == 0
        and read(cache / "chart.json") == {"result": "OK", "data": []},
        "Additional Ferrere data",
    )
    return receipts


def check_feeds(cache, roster, n):
    expected = {roster[c]["short_code"]: roster[c] for c in OMIRL}
    for v in read(cache / "omirl-Vento.json"):
        if edge(*n.TRANSFORM(v["lon"], v["lat"])) < 0:
            continue
        row = expected.pop(v["shortCode"])
        require(
            [v["lon"], v["lat"], v["alt"]]
            == [row["longitude"], row["latitude"], row["elevation_m"]],
            "OMIRL station moved",
        )
    require(not expected, "Missing current OMIRL site")
    point = roster[BERGALLI]
    features = {}
    for channel, filename in (("velv", "velv"), ("dirv", "idir")):
        found = [
            f
            for f in read(cache / filename)["features"]
            if edge(*n.TRANSFORM(*f["geometry"]["coordinates"][:2])) >= 0
        ]
        require(
            len(found) == 1
            and found[0]["properties"]["sensor"] == BERGALLI[4:]
            and found[0]["geometry"]["coordinates"]
            == [point["longitude"], point["latitude"], point["elevation_m"]],
            "Review Piemonte inventory",
        )
        features[channel] = found[0]
    return features


def omirl(a, code, n):
    path = a.cache / (code + ".csv")
    name = n.acquire.STATIONS[code]
    if a.fetch and not path.exists():
        with patch.object(n.acquire, "urlopen", n.curlopen):
            body, receipt = n.acquire.extract(code, name, 2026, "04/12", "19/12")
        receipt["retrieved_utc"] = datetime.now(timezone.utc).isoformat()
        n.save(path.with_suffix(".json"), receipt)
        path.write_bytes(body)
    data, qa = n.read_export(path, code)
    receipt = read(path.with_suffix(".json"))
    require(
        qa["station_name"] == name
        and receipt["station_select"]["CodUbic"] == code
        and qa["requested_first_utc"] == "2026-12-04T00:00Z"
        and qa["requested_last_utc"] == "2026-12-19T23:00Z"
        and qa["expected_hours"] == 384,
        "Check archived OMIRL request",
    )
    require(
        all(sum(q.values()) == 0 for q in qa["excluded_rows"].values()),
        "Resolve rejected OMIRL flags before reducing",
    )
    hours, quality = {}, {}
    for t in GRID:
        s = data["speed"].get(t)
        d = data["bearing"].get(t)
        pair = n.pair(None if s is None else s / 10, d)
        hours[utc(t)] = pair
        q = dict(
            speed_flag="Sì" if s is not None else "absent",
            direction_flag="Sì" if d is not None else "absent",
        )
        if d is not None and d != pair["from_deg"]:
            q["reported_direction"] = d
        quality[utc(t)] = q
    qa.update(
        provider="Regione Liguria / ARPAL",
        station=code,
        url=n.acquire.ENDPOINT + "PubAccessoDatiMeteo.asp",
        utc=receipt["retrieved_utc"],
    )
    return dict(
        hours=hours,
        quality=quality,
        support="UTC hourly mean speed and prevailing bearing",
    ), qa


def panel_check(a, records):
    signatures = read(a.project / COAST / "WRF/Verification/ICON/data/panels.json")
    with np.load(a.panel) as panel:
        stamps = panel["t"].tolist()
        require(
            stamps == [utc(datetime(2026, 11, 1) + i * HOUR) for i in range(1080)],
            "Unexpected observation panel calendar",
        )
        for code in OMIRL:
            j = panel["sites"].tolist().index(code)
            v = np.column_stack(
                (panel["speed"][:, j], panel["direction"][:, j])
            ).astype("<f8")
            require(
                sha256(v.tobytes()).hexdigest()
                == signatures["2026-" + code]["data_sha256"],
                "Changed observation panel",
            )
            for t in EARLY:
                pair = records[code]["hours"][t]
                require(
                    np.array_equal(
                        v[stamps.index(t)],
                        np.array([pair["speed_m_s"], pair["from_deg"]], float),
                        equal_nan=True,
                    ),
                    "Different OMIRL observation " + code + " " + t,
                )
    return dict(
        panel_hours_per_site=1080,
        matched_hours_per_site=len(EARLY),
        padded_blocks=["first", "second"],
    )


def opas(a, n, o):
    doc = read(a.project / MAZ / "observations.json")
    prior = o.read_prior(a.project)
    if a.opas:
        require(
            o.compress(a.opas, prior) == doc,
            "OPAS capture disagrees with public extract",
        )
    values = {t: (s, d, o.OPERATOR) for t, (s, d) in prior.items()}
    for label, s, d, flag in doc["additions"]:
        t = o.clock(label)
        require(
            t not in values and flag in (o.OPERATOR, o.AUTO),
            "Duplicate OPAS label or flag",
        )
        values[t] = (float(s), float(d), flag)
    receipts = {}
    for rec in doc["receipts"]:
        code, ch = rec["code"], rec["channel"]
        key = code + "-" + ch
        require(key not in receipts, "Duplicate OPAS channel")
        rows = []
        first = datetime.strptime(rec["first_label"], o.FORMAT)
        for flag, count in rec["flag_runs"]:
            for _ in range(count):
                label = (first + len(rows) * HOUR).strftime(o.FORMAT)
                s = d = None
                if code == "1043":
                    speed, bearing, status = values[o.clock(label)]
                    require(status == flag, "Wind flag changed")
                    s, d = f"{speed:.1f}", f"{bearing:.1f}"
                    require(
                        (float(s), float(d)) == (speed, bearing),
                        "Wind precision changed",
                    )
                rows.append([label, s, d, flag])
        require(
            len(rows) == rec["number"]
            and rows[-1][0] == rec["last_label"]
            and o.row_hash(rows) == rec["wind_sha256"],
            "OPAS labels or readings changed",
        )
        receipts[key] = {
            k: rec[k]
            for k in (
                "source",
                "utc",
                "source_sha256",
                "wind_sha256",
                "number",
                "first_label",
                "last_label",
                "available_speed",
            )
        }
    require(
        set(receipts) == {c + "-" + ch for c in o.CODES for ch in ("val", "nrt")},
        "Incomplete OPAS inventory",
    )
    hours, quality, provisional = {}, {}, {}
    for t in GRID:
        s, d, flag = values.get(t, (None, None, "absent"))
        k = utc(t)
        quality[k] = dict(flag=flag, label=(t + HOUR).strftime(o.FORMAT))
        pair = n.pair(s, d)
        if d is not None and d != pair["from_deg"]:
            quality[k]["reported_direction"] = d
        if flag == o.AUTO:
            provisional[k] = pair
        hours[k] = pair if flag == o.OPERATOR else n.pair(None, None)
    record = dict(
        hours=hours,
        quality=quality,
        provisional_hours=provisional,
        support="CET starting label assumed. Wind averaging interval and algorithm unconfirmed.",
        offset_hours=[-1, 0, 1],
        offset_rule="Use the record at UTC t + offset, holding model t fixed.",
    )
    return record, receipts


def piedmont(a, p, n, features):
    old = read(a.project / NET / "piemonte.json")["stations"][BERGALLI]["metadata"]
    mid = read(a.project / VER / "piemonte-window.json")["instruments"][BERGALLI]
    traces = {}
    for var, key in (("velv", "speed"), ("dirv", "direction")):
        filename = "004201900" + (".dirv" if var == "dirv" else "") + ".geojson"
        complete = {}
        for folder, ref in (
            (a.points_12, old[var]),
            (a.points_16, mid[key]),
            (a.cache, None),
        ):
            require((folder / filename).is_file(), "Missing dated point observations")
            stream, meta = p.load_feed(folder, BERGALLI[4:], var, features[var])
            require(
                meta["sensor_altitude"] == 10 and (ref is None or ref == meta),
                "Bergalli capture, location or height changed",
            )
            overlap = set(stream) & set(complete)
            require(
                all(stream[t] == complete[t] for t in overlap),
                "Bergalli observations revised",
            )
            if ref is None:
                require(len(overlap) == 60, "Rolling point feed changed")
            complete.update(stream)
        traces[var] = complete
    hours, quality = {}, {}
    for t in GRID:
        label = t.isoformat(timespec="minutes")
        v, d = (traces[k].get(label) for k in ("velv", "dirv"))
        speed, bearing = p.valid(v), p.valid(d)
        pair = n.pair(speed, 360 if bearing == 0 else bearing)
        hours[utc(t)] = pair
        q = dict(speed_flag=p.flag(v), direction_flag=p.flag(d))
        if bearing is not None and pair["from_deg"] != bearing:
            q["reported_direction"] = bearing
        quality[utc(t)] = q
    return dict(
        hours=hours,
        quality=quality,
        support="Point readings at UTC hour marks. Analyse separately from hourly means.",
    )


def sources(project, n):
    paths = [NET / (name + ".json") for name in ("stations", "piemonte", "context")]
    paths += [
        VER / "piemonte-window.json",
        VER / "valley.json",
        COAST / "WRF/Verification/ICON/data/panels.json",
        TRANSIENT / "data/stations.json",
        TRANSIENT / "Nested/data/wind-C.json",
        TRANSIENT / "Continuous/data/availability.json",
        TRANSIENT / "Assimilation/Local_History/data/new-hours.json",
        Path("Observations/Cairo_Stations/Wind_Pairing/data/pairs.json"),
        MAZ / "station.json",
        MAZ / "observations.json",
    ]
    return {str(k): n.digest(project / k) for k in paths}


def build(a, n, p, o):
    roster, excluded = inventory(a.project)
    if a.fetch:
        a.cache.mkdir(parents=True, exist_ok=True)
    live = calendar_receipts(a.project, a.cache, a.fetch, n)
    features = check_feeds(a.cache, roster, n)
    records, regional = {}, {}
    for code in OMIRL:
        row, regional[code] = omirl(a, code, n)
        records[code] = dict(roster[code], **row)
    check = panel_check(a, records)
    op, channels = opas(a, n, o)
    records["1043"] = dict(roster["1043"], **op)
    points = {BERGALLI: dict(roster[BERGALLI], **piedmont(a, p, n, features))}
    guide = read(a.project / NET / "piemonte.json")["guide"]
    source = dict(
        project="CFD_Val_Bormida",
        reference_sha256=sources(a.project, n),
        omirl=regional,
        live=live,
        opas=channels,
        opas_credit="ARPAL via ISPRA OPAS, IODL 2.0",
        piedmont_credit="Arpa Piemonte, CC BY 4.0",
        piedmont_guide=guide,
        ferrere_credit="LIMET, Strada Ferrere and ReteMet device 230",
    )
    return dict(
        crs="EPSG:32632",
        bounds_m=BOX,
        minimum_edge_m=MARGIN,
        episodes=schedule(),
        interval="UTC start inclusive, stop exclusive. Two additional labels on each side.",
        inventory_scope="OMIRL, Arpa Piemonte wind, project air sites and Ferrere. Public feeds only.",
        speed_m_s="Reported speed in m/s. Null means missing or excluded.",
        from_deg="Wind from, clockwise from geographic north. Resolve at speed >= 0.5 m/s and (0,360] degrees. Piemonte 0 means north.",
        quality_rules=dict(
            OMIRL="Tutti i dati, Sì. Accept speed independently of bearing.",
            OPAS="OPERATORE_PRIMO_LIVELLO. STRUMENTALE kept separately.",
            Piemonte="OK/0 only, separately for both sensors.",
        ),
        stations=records,
        point_stations=points,
        excluded=excluded,
        provenance=source,
        omirl_panel_check=check,
    )


def frozen_checks(a, data, n, o):
    weather = data["stations"]
    network = read(a.project / NET / "stations.json")["stations"]
    for code in OMIRL:
        for t, pair in network[code]["hours"].items():
            require(pair == weather[code]["hours"][t], "OMIRL target changed")
    op, channels = opas(a, n, o)
    require(
        all(weather["1043"][k] == v for k, v in op.items())
        and data["provenance"]["opas"] == channels,
        "OPAS provenance or clock changed",
    )
    valley = read(a.project / VER / "valley.json")["hours"]
    overlap = set(EARLY) & set(valley)
    require(len(overlap) == 55, "OPAS overlap with the original verification window")
    for t in overlap:
        require(valley[t] == op["hours"][t], "OPAS reference hour changed")
    nested = read(a.project / TRANSIENT / "Nested/data/wind-C.json")
    fields = nested["fields"]
    expected = [
        utc(datetime(2026, 12, day, h) + i * HOUR)
        for day, h in ((5, 2), (8, 5))
        for i in range(12)
    ]
    require([f["utc"] for f in fields] == expected, "Original nested hours changed")
    for f in fields:
        for code in weather:
            ref = f["withheld"][code]
            require(
                ref["observed"] == weather[code]["hours"][f["utc"]],
                "Nested observation changed",
            )
            require(
                math.dist(ref["xy_m"], (weather[code]["x_m"], weather[code]["y_m"]))
                < 0.002,
                "Nested sample location changed",
            )
    point = data["point_stations"][BERGALLI]
    for k, row in nested["bergalli"].items():
        require(
            dict(point["hours"][k], **point["quality"][k]) == row,
            "Bergalli point history changed",
        )
    require(
        all(point["hours"][t]["speed_m_s"] is None for t in EARLY),
        "Check new early point measurements",
    )


def coverage(row, t):
    return sum(row["hours"][utc(h)]["speed_m_s"] is not None for h in t)


def validate(a, data, n, o):
    roster, excluded = inventory(a.project)
    require(
        data["crs"] == "EPSG:32632"
        and data["bounds_m"] == BOX
        and data["minimum_edge_m"] == MARGIN
        and data["episodes"] == schedule(),
        "Geometry or clock",
    )
    require(
        set(data["stations"]) == {*OMIRL, "1043"}
        and set(data["point_stations"]) == {BERGALLI}
        and data["excluded"] == excluded,
        "Station selection",
    )
    require(
        sources(a.project, n) == data["provenance"]["reference_sha256"],
        "Historical reference changed",
    )
    frozen_checks(a, data, n, o)
    for code, row in {**data["stations"], **data["point_stations"]}.items():
        require(
            all(row[k] == v for k, v in roster[code].items()),
            "Station metadata mismatch",
        )
        require(
            set(row["hours"]) == set(row["quality"]) == set(LABELS), "Missing labels"
        )
        xy = n.TRANSFORM(row["longitude"], row["latitude"])
        require(math.dist(xy, (row["x_m"], row["y_m"])) < 0.001, "UTM projection")
        north = n.PROJECTION.get_factors(row["longitude"], row["latitude"])
        require(
            abs(north.meridian_convergence - row["grid_convergence_deg"]) < 1e-7,
            "Grid convergence",
        )
        for t, pair in row["hours"].items():
            s, d = pair["speed_m_s"], pair["from_deg"]
            require(s is None or 0 <= s < 100, "Invalid speed")
            require(
                d is None or (s is not None and s >= 0.5 and 0 < d <= 360),
                "Unresolved direction",
            )
            q = row["quality"][t]
            good = (
                q["flag"] == o.OPERATOR
                if code == "1043"
                else (q["speed_flag"] == ("OK/0" if code == BERGALLI else "Sì"))
            )
            require(good == (s is not None), "Unexpected quality handling")
            if code != "1043" and d is not None:
                require(
                    q["direction_flag"] == ("OK/0" if code == BERGALLI else "Sì"),
                    "Unexpected direction flag",
                )
        for key, times in TIMES.items():
            subset = times[PADDING + SPINUP : -PADDING]
            print(
                code,
                key,
                "speed coverage",
                coverage(row, subset),
                "/",
                len(subset),
                "including spin-up and padding",
                coverage(row, times),
                "/",
                len(times),
            )
    for key, times in TIMES.items():
        subset = times[PADDING + SPINUP : -PADDING]
        shifted = [
            coverage(data["stations"]["1043"], [t + i * HOUR for t in subset])
            for i in (-1, 0, 1)
        ]
        print("1043", key, "first-level coverage at offsets -1, 0, +1", shifted)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path, help="CFD_Val_Bormida project root")
    for name in ("cache", "panel", "points-12", "points-16", "opas"):
        parser.add_argument("--" + name, type=Path)
    parser.add_argument(
        "--fetch",
        action="store_true",
        help="Retrieve missing current public inputs only",
    )
    parser.add_argument(
        "--write", action="store_true", help="Create masts.json after validation"
    )
    a = parser.parse_args()
    require(__debug__, "Run Python with assertions enabled")
    args = (a.cache, a.panel, a.points_12, a.points_16)
    if (any(args) or a.fetch or a.write) and not all(args):
        parser.error(
            "Source replay requires --cache, --panel, --points-12 and --points-16"
        )
    sys.path[:0] = [str(a.project / path.parent / "scripts") for path in (NET, MAZ)]
    import network
    import piemonte
    import observations

    data = build(a, network, piemonte, observations) if a.cache else read(OUTPUT)
    validate(a, data, network, observations)
    blob = encode(data)
    require(
        sha256(blob).hexdigest() == FROZEN_SHA256,
        "The December observation extract or a source receipt changed",
    )
    if a.write and not OUTPUT.exists():
        with OUTPUT.open("xb") as f:
            f.write(blob)
    require(
        OUTPUT.read_bytes() == blob, "Source replay differs from saved observations"
    )
    print(
        "Validated",
        len(LABELS),
        "timestamps per site. SHA-256",
        sha256(blob).hexdigest(),
    )


if __name__ == "__main__":
    main()
