"""Audit annual NOx mass inventories. No ambient concentrations are modelled."""

import argparse
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
CAIRO = "IT.CAED/170142003.FACILITY"
MODENA = "IT.CAED/411222010.FACILITY"
YEARS = range(2021, 2026)
REGISTRY_YEARS = range(2021, 2025)
BENCHMARK = (2022, 2023)
NOX = "Nitrogen oxides (NOX)"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load(filename):
    return json.loads((DATA / filename).read_text(encoding="utf-8"))


def reconcile(filename, value, write):
    path = DATA / filename
    content = json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    if write:
        path.write_text(content, encoding="utf-8")
    else:
        require(
            path.read_text(encoding="utf-8") == content, f"Output changed in {filename}"
        )


def by_year(rows, years, label):
    result = {row["year"]: row for row in rows}
    require(
        len(rows) == len(result) and set(result) == set(years),
        f"{label} has missing, duplicated or unexpected years",
    )
    return result


def positive(value):
    require(type(value) is int and value > 0, "Expected a positive whole number")
    return value


def tonnes(kg):
    return format(Decimal(kg) / 1000, ".3f")


def build(value):
    require(value["quantity"] == "annual_NOx_mass", "Unexpected quantity")
    cairo = by_year(value["operator"], YEARS, "Cairo")
    wte = by_year(value["modena"], BENCHMARK, "Modena")
    inventory = value["eprtr_mirror"]
    require(
        inventory["cairo_id"] == CAIRO and inventory["modena_id"] == MODENA,
        "Facility ID mismatch",
    )
    require(
        inventory["pollutant"] == NOX
        and inventory["unit"] == "kg/year"
        and inventory["medium"] == "AIR",
        "Incompatible register fields",
    )
    registry = by_year(inventory["records"], REGISTRY_YEARS, "E-PRTR")
    results = []
    for year, row in sorted(cairo.items()):
        factor = Decimal(row["factor_kg_per_t_coal"])
        require(factor == Decimal("0.82"), f"Unexpected NOx factor for {year}")
        exact = positive(row["coal_t"]) * factor / 1000
        precision = Decimal("1") if year < 2023 else Decimal("0.01")
        printed = Decimal(row["ap42_t"])
        mixed = Decimal(row["measurements_and_estimates_t"])
        require(
            exact.quantize(precision, rounding=ROUND_HALF_UP) == printed,
            f"Factor check failed for {year}",
        )
        require(mixed.is_finite() and mixed > 0, f"Invalid mixed estimate for {year}")
        percentage = (100 * mixed / printed).quantize(
            Decimal("1"), rounding=ROUND_HALF_UP
        )
        require(percentage == row["printed_percent"], f"Ratio check failed for {year}")
        phase = "Fumi di combustione"
        if year == 2022:
            phase = None
        if year == 2025:
            phase += " (1)"
        require(row["phase_as_printed"] == phase, f"Check process label for {year}")
        prior = registry.get(year)
        if prior is not None:
            reported_kg = positive(prior["cairo_kg"])
            require(
                reported_kg == prior["italy_main_activity_1d_kg"],
                f"Check national total for {year}",
            )
            require(prior["modena_kg"] is None, "A new Modena row requires review")
        if year in wte:
            positive(wte[year]["waste_t"])
            positive(wte[year]["nox_as_no2_kg"])
        results.append(
            {
                "year": year,
                "source": f"cairo-{year}.pdf",
                "ap42_rebuilt_t": format(exact, ".5f"),
                "ap42_printed_t": row["ap42_t"],
                "operator_measurements_and_estimates_t": row[
                    "measurements_and_estimates_t"
                ],
                "operator_to_printed_factor_percent": int(percentage),
                "eprtr_cairo_mirror_t": tonnes(prior["cairo_kg"]) if prior else None,
                "operator_minus_eprtr_kg": int(mixed * 1000) - prior["cairo_kg"]
                if prior
                else None,
                "modena_arpae_t_as_no2": tonnes(wte[year]["nox_as_no2_kg"])
                if year in wte
                else None,
            }
        )
    return {
        "scope": "Annual NOx accounting cross-check. Source boundaries and conventions differ.",
        "status": "Unreconciled. Do not use for a substitution balance, a dispersion source term or an exposure estimate.",
        "null_meaning": "Outside the selected series or no published row in the checked edition. Never zero.",
        "operator_minus_eprtr_kg": "Signed bookkeeping difference only. Positive means the operator column is larger.",
        "rows": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write",
        action="store_true",
        help="Regenerate data/comparison.json after checking the inputs",
    )
    args = parser.parse_args()
    output = build(load("inputs.json"))
    reconcile("comparison.json", output, args.write)
    print("Cairo NOx in t/year")
    print("Year   AP-42   Mixed   E-PRTR*   Modena (as NO2)")
    for r in output["rows"]:
        print(
            f"{r['year']}  {r['ap42_printed_t']:>6}  {r['operator_measurements_and_estimates_t']:>6}  {r['eprtr_cairo_mirror_t'] or '—':>8}   {r['modena_arpae_t_as_no2'] or '—':>6}"
        )
    print("* EEA v16 mirror. A dash denotes no value in the selected series.")
    print(output["status"])


if __name__ == "__main__":
    main()
