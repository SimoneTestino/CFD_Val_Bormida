"""Recheck PDF tables and the EEA register, using an external cache."""

import argparse
import csv
import hashlib
import json
import re
import subprocess
import tempfile
from pathlib import Path

from compare import (
    ROOT,
    BENCHMARK,
    CAIRO,
    MODENA,
    NOX,
    REGISTRY_YEARS,
    YEARS,
    build,
    load,
    reconcile,
    require,
)


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def verify(blob, descriptor):
    require(
        len(blob) == descriptor["bytes"] and digest(blob) == descriptor["sha256"],
        "Unexpected size or SHA-256. Review changes before using this source.",
    )


def select_rows(stream, descriptor):
    # Hash every original byte. Keep the header and the two facility IDs only.
    h = hashlib.sha256()
    identifiers = ((CAIRO + ",").encode(), (MODENA + ",").encode())
    kept = bytearray()
    count = 0
    for i, line in enumerate(stream):
        h.update(line)
        count += len(line)
        if i == 0 or any(key in line for key in identifiers):
            kept.extend(line)
    require(
        count == descriptor["bytes"] and h.hexdigest() == descriptor["sha256"],
        "Unexpected EEA facility file",
    )
    verify(kept, descriptor["selected"])
    return bytes(kept)


def download(source):
    args = [
        "curl",
        "-q",
        "--proto",
        "=https",
        "--proto-redir",
        "=https",
        "--connect-timeout",
        "35",
        "--max-time",
        "180",
        "--max-filesize",
        str(source.get("bytes", 500000)),
        "-fsSL",
        source["url"],
    ]
    if "selected" not in source:
        return subprocess.check_output(args)
    with subprocess.Popen(args, stdout=subprocess.PIPE) as proc:
        result = select_rows(proc.stdout, source)
        require(proc.wait() == 0, "EEA stream failed")
    return result


def cache_sources(cache, sources, fetch):
    require(
        not cache.is_relative_to(ROOT),
        "Use a separate source cache outside this directory",
    )
    if fetch:
        cache.mkdir(parents=True, exist_ok=True)
    records = {
        **sources["reports"],
        **sources["eea_v16_mirror"],
        "site-map.json": sources["eea_site_map"],
    }
    for name, info in records.items():
        path = cache / name
        if not path.exists():
            require(fetch, f"Missing {name}. Run with --fetch to retrieve it.")
            print(f"Retrieving {name}", flush=True)
            blob = download(info)
            if name == "site-map.json":
                check_map(json.loads(blob))
            else:
                verify(blob, info.get("selected", info))
            with path.open("xb") as file:
                file.write(blob)
        if name != "site-map.json":
            verify(path.read_bytes(), info.get("selected", info))
        elif digest(path.read_bytes()) != info["snapshot_sha256"]:
            print(
                "Site map response differs from the original snapshot. Checking selected fields."
            )


def page(path, number):
    txt = subprocess.check_output(
        ["pdftotext", "-layout", "-f", str(number), "-l", str(number), str(path), "-"],
        encoding="utf-8",
    )
    return "\n".join(" ".join(line.split()) for line in txt.splitlines())


def single(pattern, text):
    hits = re.findall(pattern, text, re.MULTILINE)
    require(len(hits) == 1, f"Expected exactly one occurrence of {pattern}")
    return hits[0]


def check_raster(path, number, raster):
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        subprocess.run(
            [
                "pdfimages",
                "-f",
                str(number),
                "-l",
                str(number),
                str(path),
                str(Path(tmp) / "table"),
            ],
            check=True,
        )
        magic, shape, scale, pixels = (
            (Path(tmp) / "table-001.ppm").read_bytes().split(b"\n", 3)
        )
    require(
        magic == b"P6"
        and shape.decode() == f"{raster['width']} {raster['height']}"
        and scale == b"255"
        and digest(pixels) == raster["rgb_sha256"],
        f"Different embedded table image for {path.name}",
    )


# Independent visual transcription of embedded raster tables. Pixel bounds are in data/sources.json.
VISUAL = {
    2021: ("Fumi di combustione", "0.82", "421", "172.8", 41),
    2024: ("Fumi di combustione", "0.82", "401.51", "240.62", 60),
}


def operator(cache, reports):
    result = []
    feeds = {}
    for year in YEARS:
        path = cache / f"cairo-{year}.pdf"
        meta = reports[path.name]
        note = page(path, meta["notes"])
        require(
            re.search(r"protocollo di determinazione sito-\s*specifico", note),
            f"Check site protocol note for {year}",
        )
        if year == 2023:
            history = page(path, 7)
            require(
                all(
                    key in history
                    for key in (
                        "1/3/2023",
                        "monitoraggio in continuo",
                        "E2, E3, E4, E5",
                        "NOx",
                    )
                ),
                "Check the monitoring change",
            )
            require(
                "cadenza settimanale" in page(path, 52),
                "Check the monitoring reference",
            )
        coal = single(r"Carboni fossili \[t\] ([\d. ]+)$", page(path, meta["coal"]))
        for offset, t in enumerate(reversed(coal.split())):
            value = int(t.replace(".", ""))
            require(
                feeds.setdefault(year - offset, value) == value,
                "Overlapping coal tonnages do not agree",
            )
        if "raster" in meta:
            check_raster(path, meta["nox"], meta["raster"])
            phase, factor, calculated, mixed, percent = VISUAL[year]
        else:
            body = page(path, meta["nox"])
            require(
                "misurazioni e stime" in body and "EPA AP42" in body,
                "Review NOx table header",
            )
            activity = single(
                r"([\d.]+) tonnellate di carboni fossili da coke infornati", body
            )
            require(
                int(activity.replace(".", "")) == feeds[year],
                "Mismatched activity and consumption",
            )
            phase, factor, calculated, mixed, percent = single(
                r"^(?:(Fumi di combustione(?: \(1\))?) )?NOx kg/t DA ([\d,]+) t/a ([\d,]+) ([\d,]+) (\d+)%$",
                body,
            )
        result.append(
            {
                "year": year,
                "phase_as_printed": phase or None,
                "coal_t": feeds[year],
                "factor_kg_per_t_coal": factor.replace(",", "."),
                "ap42_t": calculated.replace(",", "."),
                "measurements_and_estimates_t": mixed.replace(",", "."),
                "printed_percent": int(percent),
            }
        )
    return result


def modena(cache, reports):
    history = {}
    result = []
    for year in BENCHMARK:
        path = cache / f"modena-{year}.pdf"
        meta = reports[path.name]
        require(
            "NOx (mg NO2/Nmc)" in page(path, meta["basis"]), "Check the NO2 convention"
        )
        body = page(path, meta["history"]).split("FLUSSI DI MASSA ANNUALI", 1)[1]
        dates = [int(y) for y in single(r"^((?:20\d\d ){9}20\d\d)$", body).split()]
        require(
            dates == list(range(year - 9, year + 1)), "Unexpected Modena year columns"
        )
        waste = single(r"^Rifiuti Inceneriti ([\d ]+)$", body).split()
        nox = single(r"^Ossidi di Azoto ([\d ]+)$", body).split()
        for y, t, kg in zip(dates, waste, nox, strict=True):
            pair = int(t), int(kg)
            require(
                history.setdefault(y, pair) == pair, "Overlapping ARPAE tables disagree"
            )
        totals = page(path, meta["totals"])
        actual = int(
            single(r"^Ossidi di Azoto \(kg/anno\) \d+ \d+ (\d+) [\d.,]+%$", totals)
        )
        tonnes = int(single(r"^Rifiuti Inceneriti \(t/anno\) (\d+)$", totals))
        require(
            history[year] == (tonnes, actual),
            "Check reported annual flow against actuals",
        )
        result.append({"year": year, "waste_t": tonnes, "nox_as_no2_kg": actual})
    return result


def check_map(data):
    require(not data.get("exceededTransferLimit"), "Incomplete EEA site map response")
    rows = [f["attributes"] for f in data["features"]]
    for year in REGISTRY_YEARS:
        at_site = [
            r
            for r in rows
            if r["InspireSiteId"] == CAIRO.replace(".FACILITY", ".SITE")
            and r["Site_reporting_year"] == year
        ]
        require(len(at_site) == 1, f"Check EEA site metadata for {year}")
        site = at_site[0]
        require(
            site["countryCode"] == "IT"
            and site["nFacilities"] == site["nInstallations"] == 1
            and all(
                a in site["eprtr_AnnexIActivity"]
                for a in ("1(d) - Coke ovens", "1(c) - Thermal power")
            )
            and NOX in site["pollutants"],
            f"Check the EEA site scope for {year}",
        )


def register(cache):
    check_map(json.loads((cache / "site-map.json").read_bytes()))
    metadata = cache / "metadata-v16.pdf"
    require(
        "kg/year" in page(metadata, 8)
        and "totalPollutantQuantityKg" in page(metadata, 22)
        and all(
            key in page(metadata, 36)
            for key in ("F1_3_Air_Releases", "F1_4_Air_Releases")
        ),
        "Verify EEA units and table definitions",
    )
    register_rows = {}
    seen = set()
    for filename in ("air-selected.csv", "air-activities.csv"):
        with (cache / filename).open(encoding="utf-8-sig", newline="") as src:
            for row in csv.DictReader(src):
                year = int(row["reportingYear"])
                if row["countryName"] != "Italy" or year not in REGISTRY_YEARS:
                    continue
                require(
                    row["PublicationDate"] == "2026/02/13", "Different EEA CSV revision"
                )
                activity = row["EPRTRAnnexIMainActivity"]
                identifier = row.get("FacilityInspireId", "national")
                if identifier == "national":
                    if activity != "1(d)":
                        continue
                else:
                    require(
                        identifier in {CAIRO, MODENA} and row["TargetRelease"] == "AIR",
                        "Unexpected facility or medium",
                    )
                    check = (
                        ("1(d)", "CAIRO MONTENOTTE")
                        if identifier == CAIRO
                        else ("5(b)", "MODENA")
                    )
                    require(
                        (activity, row["city"]) == check,
                        "Unexpected activity or location",
                    )
                    if row["Pollutant"] == "Carbon dioxide (CO2)":
                        seen.add((identifier, year))
                if row["Pollutant"] == NOX:
                    key = (identifier, year)
                    require(key not in register_rows, f"Duplicate NOx entry for {key}")
                    register_rows[key] = int(row["Releases"])
    require(
        seen == {(site, y) for site in (CAIRO, MODENA) for y in REGISTRY_YEARS},
        "Facility ID or year missing",
    )
    return {
        "cairo_id": CAIRO,
        "modena_id": MODENA,
        "medium": "AIR",
        "pollutant": NOX,
        "unit": "kg/year",
        "records": [
            {
                "year": y,
                "cairo_kg": register_rows[CAIRO, y],
                "italy_main_activity_1d_kg": register_rows["national", y],
                "modena_kg": register_rows.get((MODENA, y)),
            }
            for y in REGISTRY_YEARS
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache",
        type=Path,
        required=True,
        help="External directory for the original sources",
    )
    parser.add_argument(
        "--fetch",
        action="store_true",
        help="Download missing sources to the external cache",
    )
    parser.add_argument(
        "--write", action="store_true", help="Rebuild data/inputs.json after validation"
    )
    args = parser.parse_args()
    cache = args.cache.expanduser().resolve()
    sources = load("sources.json")
    cache_sources(cache, sources, args.fetch)
    inputs = {
        "quantity": "annual_NOx_mass",
        "operator": operator(cache, sources["reports"]),
        "modena": modena(cache, sources["reports"]),
        "eprtr_mirror": register(cache),
    }
    build(inputs)
    reconcile("inputs.json", inputs, args.write)
    print(
        "Verified 5 Cairo reports, 2 ARPAE reports, 2 EEA mirror tables, their metadata and 4 EEA site-years."
    )
    print("Cairo 2021 and 2024 use verified raster images and a visual transcription.")


if __name__ == "__main__":
    main()
