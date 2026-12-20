"""Independent arithmetic and single-fault tests for the entry-point audit.

Run from the root with python3 -B -S -m unittest discover -s scripts/tests.
"""

from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import unittest

from scripts import verify_findings as study


def change(path, transform):
    # Evidence returns fresh objects. Never write into a reference file.
    source = study.Evidence()

    def modified(name):
        obj = source(name)
        if name == path:
            transform(obj)
        return obj

    return modified


def replace(path, *keys, value):
    def edit(obj):
        for key in keys[:-1]:
            obj = obj[key]
        obj[keys[-1]] = value

    return change(path, edit)


class AuditTests(unittest.TestCase):
    runfile = study.CONT / "data/runs/cengio-L-crossed.json"

    def test_command_is_offline_and_traceable(self):
        p = study.ROOT / "scripts/verify_findings.py"
        b = subprocess.check_output(
            [sys.executable, "-B", "-I", "-S", str(p), "--json"], cwd=p.parent
        )
        findings = json.loads(b)
        self.assertEqual(findings, study.verify())
        self.assertEqual(len(findings["evidence_sha256"]), 17)
        for path, digest in findings["evidence_sha256"].items():
            self.assertEqual(
                sha256((study.ROOT / Path(path)).read_bytes()).hexdigest(), digest
            )
        local = findings["mazzucca"]["L"]
        self.assertEqual(
            (local["n"], local["calm"], local["hits"], local["false"]), (144, 68, 1, 0)
        )
        self.assertAlmostEqual(local["nmae"], 0.520774, places=5)
        self.assertGreater(local["calm_error_share"], 0.70)
        calc = findings["six_days"]
        self.assertLess(calc["max_relative_hour_residual"], 1e-7)
        for corners in calc["difference_ferrania_minus_cengio_ug_m3_per_g_s"].values():
            for pair, values in corners.items():
                self.assertEqual(len(values), 15)
                self.assertEqual(values["1043"] > 0, pair[1] == "L")
                self.assertGreater(values["1044"], 0)
                self.assertGreater(values["1187"], 0)

    def test_interpolate_components_before_speed(self):
        field = [[0, 0] for _ in range(9)]
        field[4] = [4, 0]
        field[3] = [-4, 0]
        self.assertEqual(study.four_cell_speed(field, 1000, 1500), 0)
        field[6] = [0, 6]
        field[7] = [0, 2]
        self.assertEqual(study.four_cell_speed(field, 1000, 1750), 1)
        field[0], field[1] = [0, 2], [0, 6]
        self.assertEqual(study.four_cell_speed(field, 1000, 1000), 2)
        self.assertEqual(study.four_cell_speed(field, 1500, 1500), 4)

    def test_missing_or_invalid_vector(self):
        for field in ([[0, 0]] * 8, [[0, float("nan")]] * 9):
            with self.assertRaisesRegex(ValueError, "3 by 3"):
                study.four_cell_speed(field, 0, 0)

    def test_clock_and_units(self):
        path = study.AIR / "Wind_Pairing/data/pairs.json"
        with self.assertRaisesRegex(ValueError, "OPAS units"):
            study.measured_wind(replace(path, "units", 0, value="km/h"))
        with self.assertRaisesRegex(ValueError, "OPAS clock"):
            study.measured_wind(change(path, lambda a: a["values"].pop(784)))
        with self.assertRaisesRegex(ValueError, "incomplete"):
            study.measured_wind(replace(path, "values", 780, 0, value=None))

    def test_false_alarm_count_and_station_bias(self):
        path = study.CONT / "data/wind-check.json"
        for k in ("hits", "false", "bias", "nmae"):
            with self.subTest(k=k), self.assertRaisesRegex(ValueError, "1043 L " + k):
                study.mazzucca(
                    replace(
                        path, "mazzucca", "blocks", "all", "scores", "L", k, value=213
                    )
                )

    def test_missing_hour_or_duplicate(self):
        rows = study.Evidence()(self.runfile)["hours"]
        with self.assertRaisesRegex(ValueError, "missing transport"):
            study.balance(rows[:-1])
        rows[67] = rows[66]
        with self.assertRaisesRegex(ValueError, "out-of-order"):
            study.balance(rows)

    def test_wrong_continuation_and_side_flux(self):
        rows = study.Evidence()(self.runfile)["hours"]
        rows[62]["budget"]["initial_s"] += 0.1
        with self.assertRaisesRegex(ValueError, "mass at continuation"):
            study.balance(rows)
        rows = study.Evidence()(self.runfile)["hours"]
        rows[83]["budget"]["net_out_s"]["west"] += 0.01
        with self.assertRaisesRegex(ValueError, "hourly mass closure"):
            study.balance(rows)

    def test_reject_inconsistent_inputs_even_if_means_agree(self):
        for name in ("phi", "nut", "source"):
            with (
                self.subTest(name=name),
                self.assertRaisesRegex(ValueError, "inconsistent field"),
            ):
                study.factorial(
                    replace(self.runfile, "hours", 17, name, value="e" * 64)
                )

    def test_site_and_release_are_checked_separately(self):
        for k, v in (
            ("site", "ferrania"),
            ("release_field", "L"),
            ("stack_xy_m", study.SITES["ferrania"]),
        ):
            with (
                self.subTest(k=k),
                self.assertRaisesRegex(ValueError, "mismatched carrier or source"),
            ):
                study.factorial(replace(self.runfile, "config", k, value=v))

    def test_absolute_response_even_when_contrast_kept(self):
        ref = study.CONT / "data/crossed.json"
        with self.assertRaisesRegex(ValueError, "absolute response"):
            study.factorial(
                replace(ref, "means", "cengio", "patch", "last_96", "LR", 0, value=3.0)
            )
        with self.assertRaisesRegex(ValueError, "release comparison frame"):
            study.factorial(replace(ref, "units", value="ppm"))
        with self.assertRaisesRegex(ValueError, "invalid receptor"):
            study.factorial(replace(self.runfile, "hours", 23, "cell", 12, value=-1))

    def test_mass_and_concentration_are_distinct(self):
        with self.assertRaisesRegex(ValueError, "annual vehicle mass"):
            study.traffic(
                replace(
                    study.CARS / "inputs.json", "g_per_km", "diesel", "NOx", value=0.1
                )
            )
        with self.assertRaisesRegex(ValueError, "ambient units"):
            study.ambient(
                change(
                    study.AIR / "Annual_Context/comparison.json",
                    lambda t: next(k for k in t["annual"] if k["code"] == "BaP").update(
                        unit="µg/m³"
                    ),
                )
            )


if __name__ == "__main__":
    unittest.main()
