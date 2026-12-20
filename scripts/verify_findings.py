"""Recompute the public comparisons with Python 3.11+ and no packages.

This is an arithmetic and consistency review of stored evidence. It does not
rerun OpenFOAM, revalidate the monitoring data or infer exposure or health risk.
"""

from argparse import ArgumentParser
from datetime import datetime, timedelta
from hashlib import sha256
from json import dumps, loads
from math import fsum, hypot, isclose, isfinite
from pathlib import Path
from statistics import fmean, median

ROOT = Path(__file__).resolve().parents[1]
CONT = Path("Transport/Coastal_December/Transient/Continuous")
AIR = Path("Observations/Cairo_Stations")
CARS = Path("Observations/Stack_Scenarios/Traffic/data")
START = datetime(2026, 12, 3)
HOUR = timedelta(hours=1)
PERIOD = range(144)
CLOCK = [(START + i * HOUR).isoformat() + "Z" for i in PERIOD]
RECEPTORS = ("1043", "1044", "1187")
FIELDS = {"regional": "R", "L": "L"}
SITES = {"ferrania": [445893.014, 4912191.419], "cengio": [436998.168, 4915606.317]}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def close(x, y, message, tol=1e-10):
    require(
        isfinite(x) and isfinite(y) and isclose(x, y, abs_tol=tol, rel_tol=0),
        f"{message} ({x} versus {y})",
    )


class Evidence:
    def __init__(self, base=ROOT):
        self.base = base
        self.sha256 = {}

    def __call__(self, name):
        b = (self.base / name).read_bytes()
        self.sha256[name.as_posix()] = sha256(b).hexdigest()
        return loads(b)


def measured_wind(data):
    base = data(AIR / "Wind_Pairing/data/pairs.json")
    require(
        base["columns"][:2] == ["speed", "from_deg"]
        and base["units"][:2] == ["m/s", "°"],
        "OPAS units",
    )
    require(
        base["source"]["1043"]["second"]["status"] == {"OPERATORE_PRIMO_LIVELLO": 720},
        "November validation",
    )
    # OPAS labels are interpreted as the start of the hour in fixed CET.
    first_utc = datetime.fromisoformat(base["first"]) - HOUR
    require(
        base["interval"] == "OPAS local labels, hourly, oldest snapshot first"
        and first_utc + len(base["values"]) * HOUR
        == datetime.fromisoformat(base["last"]),
        "OPAS clock",
    )
    speed = {first_utc + i * HOUR: r[0] for i, r in enumerate(base["values"])}
    result = [speed[START + i * HOUR] for i in PERIOD]
    require(
        all(v is not None and 0 <= v < 80 for v in result), "incomplete Mazzucca series"
    )
    return result


def four_cell_speed(grid, x, y):
    """The centre of the 3 x 3 extract is the containing cell, at 1 km spacing."""
    require(
        len(grid) == 9 and all(len(v) == 2 and all(map(isfinite, v)) for v in grid),
        "3 by 3 wind",
    )

    def weights(z):
        d = z / 1000 - int(z // 1000) - 0.5
        return [max(-d, 0.0), 1 - abs(d), max(d, 0.0)]

    w = [a * b for b in weights(y) for a in weights(x)]
    close(fsum(w), 1.0, "horizontal weights")
    # Rotation from grid north to true north preserves horizontal speed.
    return hypot(
        *(fsum(k * v[axis] for k, v in zip(w, grid, strict=True)) for axis in (0, 1))
    )


def mazzucca(data):
    observed = measured_wind(data)
    station = CONT / "Mazzucca/data"
    xy = data(station / "results.json")["geometry"]["utm32_m"]
    cube = data(station / "surface.json")
    require(
        cube["first_utc"] == CLOCK[0]
        and cube["step_h"] == 1
        and cube["order"] == "row major, south to north then west to east within a row"
        and cube["components"] == ["grid_east_m_s", "grid_north_m_s"],
        "Mazzucca sampling frame",
    )
    ref = data(CONT / "data/wind-check.json")["mazzucca"]["blocks"]["all"]["scores"]
    methods = {}
    for method in FIELDS:
        predicted = [four_cell_speed(grid, *xy) for grid in cube["fields"][method]]
        pairs = list(zip(observed, predicted, strict=True))
        calm = [(x, y) for x, y in pairs if x < 0.5]
        ventilated = [(x, y) for x, y in pairs if x >= 0.5]
        total = fsum(abs(x - y) for x, y in pairs)
        metrics = dict(
            n=len(pairs),
            calm=len(calm),
            hits=sum(y < 0.5 for x, y in calm),
            false=sum(y < 0.5 for x, y in ventilated),
            obs=fmean(observed),
            calc=fmean(predicted),
            nmae=total / fsum(observed),
            mae=total / len(pairs),
            bias=fmean(y - x for x, y in pairs),
        )
        for key, value in metrics.items():
            close(value, ref[method][key], f"1043 {method} {key}", 2e-6)
        metrics.update(
            calm_bias_m_s=fmean(y - x for x, y in calm),
            other_bias_m_s=fmean(y - x for x, y in ventilated),
            calm_error_share=fsum(abs(x - y) for x, y in calm) / total,
        )
        methods[method] = metrics
    return methods


def balance(rows):
    require(len(rows) == 144, "missing transport hours")
    previous = 0.0
    worst = 0.0
    for i, r in enumerate(rows):
        require(r["utc"] == CLOCK[i], "out-of-order transport hours")
        budget = r["budget"]
        require(budget["steps"] == budget["dt_s"] == 60, "time discretisation")
        close(budget["source_per_s"], 1, "unit source")
        close(budget["initial_s"], previous, "mass at continuation", 1e-7)
        flux = budget["net_out_s"]
        require(
            set(flux) == {"west", "east", "south", "north", "top", "ground"},
            "domain faces",
        )
        delta = (
            budget["final_s"]
            - previous
            + fsum(flux.values())
            - 3600 * budget["source_per_s"]
        )
        require(
            isfinite(delta) and 0 <= budget["final_s"] <= (i + 1) * 3600 + 0.001,
            "airborne inventory",
        )
        worst = max(worst, abs(delta) / 3600)
        previous = budget["final_s"]
    require(worst < 1e-7, "hourly mass closure")
    return worst


def factorial(data):
    ledger = data(CONT / "data/crossed.json")
    require(
        ledger["corner_order"] == ["flux", "release"]
        and tuple(ledger["stations"][:3]) == RECEPTORS
        and len(ledger["stations"]) == len(set(ledger["stations"])) == 15
        and ledger["units"] == "µg/m³ for a continuous 1 g/s passive tracer"
        and ledger["intervals"]["last_96"] == [48, 144],
        "release comparison frame",
    )
    rates = {}
    phi, source, mix = {}, {}, {}
    worst = 0.0

    def same(table, key, digest):
        require(
            len(digest) == 64
            and set(digest) <= set("0123456789abcdef")
            and table.setdefault(key, digest) == digest,
            f"inconsistent field {key}",
        )

    for method, code in FIELDS.items():
        for release, point in FIELDS.items():
            pair = code + point
            rates[pair] = {}
            for site in SITES:
                test = "history" if code == point else "crossed"
                run = data(CONT / "data/runs" / f"{site}-{method}-{test}.json")
                meta = run["config"]
                require(
                    (
                        meta["field"],
                        meta.get("release_field", method),
                        meta["site"],
                        meta["test"],
                    )
                    == (method, release, site, test)
                    and meta["id"] == f"{site}-{method}-{test}"
                    and meta["stack_xy_m"] == SITES[site]
                    and [meta["start"], meta["stop"], meta["dt"]] == [0, 144, 60],
                    "mismatched carrier or source",
                )
                rows = run["hours"]
                worst = max(worst, balance(rows))
                for i, row in enumerate(rows):
                    require(
                        all(
                            len(row[k]) == 15
                            and all(isfinite(x) and x >= 0 for x in row[k])
                            for k in ("cell", "patch")
                        ),
                        "invalid receptor concentrations",
                    )
                    same(phi, (method, i), row["phi"])
                    same(source, (site, release, i), row["source"])
                    require(row["mixing"] == "diagnostic", "mixing scheme")
                    same(mix, i, row["nut"])
                rates[pair][site] = {
                    k: [
                        fmean(r[k][i] for r in rows[48:])
                        for i in range(len(ledger["stations"]))
                    ]
                    for k in ("cell", "patch")
                }
                for scale, values in rates[pair][site].items():
                    expected = ledger["means"][site][scale]["last_96"][pair]
                    for x, y in zip(values, expected, strict=True):
                        close(x, y, f"{site} {pair} {scale} absolute response")
    contrasts = {}
    for scale in ("cell", "patch"):
        contrast = contrasts[scale] = {}
        for pair, sites in rates.items():
            available = ledger["means"]["difference"][scale]["last_96"][pair]
            differences = {}
            for station, f, c, value in zip(
                ledger["stations"],
                sites["ferrania"][scale],
                sites["cengio"][scale],
                available,
                strict=True,
            ):
                close(f - c, value, f"{scale} {station} {pair} difference")
                differences[station] = f - c
            contrast[pair] = differences
    return dict(
        max_relative_hour_residual=worst,
        difference_ferrania_minus_cengio_ug_m3_per_g_s=contrasts,
    )


def traffic(data):
    inp = data(CARS / "inputs.json")
    reference = data(CARS / "comparison.json")
    annual = inp["annual"]
    require([r["year"] for r in annual] == list(range(2014, 2024)), "ten Modena years")
    modena = annual[-1]
    result = {}
    for gas in ("NOx", "CO"):
        kg = gas + "_kg"
        factors = reference["gases"][gas]
        operating = modena[kg] * 1000 / (modena["hours"] * 3600)
        close(operating, factors["operating_g_s"], gas + " g/s")
        scale = [reference["comparison_t"] * r[kg] / r["waste_t"] for r in annual]
        transfer = {"min": min(scale), "median": median(scale), "max": max(scale)}
        for label, x in transfer.items():
            close(x, factors["comparison_kg"][label], gas + " transfer " + label, 1e-8)
        counts = {}
        for group in ("fleet", "diesel"):
            km = factors["by_vehicle"][group]["km"]
            g_km = inp["g_per_km"][group][gas]
            count = modena[kg] * 1000 / (g_km * km)
            close(
                count,
                reference["plants_2023"]["Modena"][gas][group]["cars_at_km"],
                gas + " annual vehicle mass",
                1e-8,
            )
            counts[group] = dict(km_per_year=km, g_km=g_km, car_years=count)
        result[gas] = dict(
            mass_kg=modena[kg],
            operating_g_s=operating,
            vehicles=counts,
            conditional_tonnes=reference["comparison_t"],
            conditional_kg=transfer,
        )
    return result


def ambient(data):
    report = data(AIR / "Annual_Context/comparison.json")
    series = data(AIR / "Annual_Context/bap.json")
    sites = report["sites"]
    require(
        sites == ["Bragno", "Mazzucca", "Villa Sanguinetti"] and report["year"] == 2025,
        "station and reference year",
    )
    rows = {r["code"]: r for r in report["annual"]}
    require(len(rows) == len(report["annual"]), "duplicate ambient series")
    pm, bap = rows["PM2.5"], rows["BaP"]
    require(pm["unit"] == "µg/m³" and bap["unit"] == "ng/m³", "ambient units")
    factors = {s: pm["stations"][s]["observed"] / pm["who2021"] for s in sites}
    values = series["values"]
    for s in sites:
        close(values[s]["2025"], bap["stations"][s]["observed"], s + " benzo[a]pyrene")
    years = [
        int(y)
        for y in sorted(set(values[sites[0]]) & set(values[sites[1]]))
        if all(values[s][y] > series["target_annual"] for s in sites[:2])
    ]
    require(years == report["bap_above_target_bragno_and_mazzucca"], "BaP years")
    return dict(
        pm25_annual_to_who=factors,
        bap_ng_m3={s: values[s]["2025"] for s in sites},
        both_above_bap_target=years,
    )


def verify():
    sources = Evidence()
    return dict(
        mazzucca=mazzucca(sources),
        six_days=factorial(sources),
        modena_2023=traffic(sources),
        cairo_2025=ambient(sources),
        evidence_sha256=sources.sha256,
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--json",
        action="store_true",
        help="Include all 15 receptor differences and input digests.",
    )
    args = parser.parse_args()
    audit = verify()
    if args.json:
        print(dumps(audit, indent=2, allow_nan=False))
        return
    print("Mazzucca · 3–8 December 2026 · wind at the withheld site")
    for key, tag in (("regional", "WRF"), ("L", "ICON with local history")):
        v = audit["mazzucca"][key]
        print(
            f"  {tag}   {v['nmae']:.1%} normalised absolute error  "
            f"{v['hits']}/{v['calm']} calms detected  {v['false']} false alarms"
        )
    print("5–8 December · Ferrania minus Cengio · µg/m³ per 1 g/s passive tracer")
    print(
        "  First letter = valley transport. Second = release. R = WRF, L = ICON with local history."
    )
    print("  Wind   Mazzucca     Bragno   Villa Sanguinetti")
    contrasts = audit["six_days"]["difference_ferrania_minus_cengio_ug_m3_per_g_s"][
        "cell"
    ]
    for tag in ("RR", "RL", "LR", "LL"):
        print(
            "  "
            + tag
            + "   "
            + " ".join(f"{contrasts[tag][s]:+10.5f}" for s in RECEPTORS)
        )
    print("Modena · 2023 · equal exhaust mass for a year of driving")
    for gas, row in audit["modena_2023"].items():
        cars = row["vehicles"]
        print(
            f"  {gas}   {row['mass_kg']:,.0f} kg   {cars['fleet']['car_years']:,.0f} fleet-average cars"
            f"   {cars['diesel']['car_years']:,.0f} diesel cars"
        )
    print("Cairo · 2025 · measured annual means")
    for site, ratio in audit["cairo_2025"]["pm25_annual_to_who"].items():
        print(
            f"  {site}   PM2.5 / WHO guideline {ratio:.1f}   BaP {audit['cairo_2025']['bap_ng_m3'][site]:.1f} ng/m³"
        )
    print(
        f"Checked {len(audit['evidence_sha256'])} files. Mass comparisons cannot quantify personal exposure."
    )


if __name__ == "__main__":
    main()
