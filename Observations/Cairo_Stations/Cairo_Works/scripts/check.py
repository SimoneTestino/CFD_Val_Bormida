"""Offline regression and rejection tests for the Cairo NOx account."""

import io
import unittest

from compare import CAIRO, MODENA, build, load
from verify_sources import digest, select_rows


class InventoryTests(unittest.TestCase):
    def setUp(self):
        self.inputs = load("inputs.json")
        self.registry = self.inputs["eprtr_mirror"]

    def test_published_output(self):
        self.assertEqual(build(self.inputs), load("comparison.json"))

    def test_factor_rounding_and_operator_percentages(self):
        rows = build(self.inputs)["rows"]
        self.assertEqual(
            [x["ap42_printed_t"] for x in rows],
            ["421", "425", "411.31", "401.51", "360.45"],
        )
        self.assertEqual(
            [x["operator_to_printed_factor_percent"] for x in rows],
            [41, 42, 110, 60, 38],
        )

    def test_overlapping_years_and_units(self):
        rows = build(self.inputs)["rows"]
        self.assertEqual(
            [x["modena_arpae_t_as_no2"] for x in rows],
            [None, "59.275", "62.404", None, None],
        )
        self.assertEqual(
            [x["operator_minus_eprtr_kg"] for x in rows],
            [-60600, -17265, 343570, 6, None],
        )

    def test_no_zero_filling(self):
        self.assertIsNone(build(self.inputs)["rows"][-1]["eprtr_cairo_mirror_t"])
        self.registry["records"][0]["modena_kg"] = 0
        with self.assertRaises(ValueError):
            build(self.inputs)

    def test_join_by_year(self):
        original = build(self.inputs)
        self.registry["records"].reverse()
        self.inputs["operator"].reverse()
        self.inputs["modena"].reverse()
        self.assertEqual(build(self.inputs), original)

    def test_missing_year(self):
        self.registry["records"].pop()
        with self.assertRaises(ValueError):
            build(self.inputs)

    def test_duplicate_year(self):
        self.inputs["modena"].append(self.inputs["modena"][0])
        with self.assertRaises(ValueError):
            build(self.inputs)

    def test_different_identifier_and_unit(self):
        for field, altered in (
            ("unit", "t/year"),
            ("medium", "WATER"),
            ("cairo_id", MODENA),
            ("modena_id", CAIRO),
            ("pollutant", "NO2"),
        ):
            with self.subTest(field=field):
                changed = dict(
                    self.inputs, eprtr_mirror={**self.registry, field: altered}
                )
                with self.assertRaises(ValueError):
                    build(changed)

    def test_changed_operator_row(self):
        for field, altered in (
            ("ap42_t", "450.51"),
            ("factor_kg_per_t_coal", "0.082"),
            ("measurements_and_estimates_t", "45.051"),
            ("coal_t", 518143),
            ("printed_percent", 109),
        ):
            with self.subTest(field=field):
                changed = load("inputs.json")
                changed["operator"][2][field] = altered
                with self.assertRaises(ValueError):
                    build(changed)

    def test_inferred_phase_rejected(self):
        self.inputs["operator"][1]["phase_as_printed"] = "Fumi di combustione"
        with self.assertRaises(ValueError):
            build(self.inputs)

    def test_unreconciled_national_release(self):
        self.registry["records"][2]["cairo_kg"] = 450510
        with self.assertRaises(ValueError):
            build(self.inputs)

    def test_check_full_stream_and_subset(self):
        header = b"FacilityInspireId,Releases\r\n"
        records = f"{CAIRO},106940\r\n{MODENA},0\r\n".encode()
        selected = header + records
        raw = header + b"OTHER,1\r\n" + records
        meta = {
            "bytes": len(raw),
            "sha256": digest(raw),
            "selected": {"bytes": len(selected), "sha256": digest(selected)},
        }
        self.assertEqual(select_rows(io.BytesIO(raw), meta), selected)
        with self.assertRaises(ValueError):
            select_rows(io.BytesIO(raw.replace(b"OTHER,1", b"OTHER,2")), meta)
        meta["selected"]["sha256"] = digest(b"tampered")
        with self.assertRaises(ValueError):
            select_rows(io.BytesIO(raw), meta)


if __name__ == "__main__":
    unittest.main()
