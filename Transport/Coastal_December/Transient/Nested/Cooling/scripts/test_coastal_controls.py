"""Cross-check clocks, interpolation and isolation of the diagnostic comparison."""

from copy import deepcopy
from json import loads
from unittest import TestCase, main
from unittest.mock import patch

import coastal_controls as cc


def fixture(masts):
    ledgers = {}
    for key in ("first", "second"):
        run, _, _ = cc.ev.calendar(masts["episodes"][key], key)
        for k, arm in enumerate(("active", "passive", "insulated"), 1):
            # Scalar means need not equal the norm of the mean vector.
            station = {s: dict(mean_speed=k, mean_en=[0, -0.75 * k]) for s in cc.SITES}
            parent = {s: dict(mean_speed=4, mean_en=[4, 0]) for s in cc.SITES}
            rows = [
                dict(
                    utc=cc.ev.utc(t),
                    stations=deepcopy(station),
                    parent=deepcopy(parent),
                )
                for t in run
            ]
            ledgers[key + "-" + arm] = dict(rows=rows)
    return ledgers


class CoastalControls(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.masts = loads((cc.audit.DATA / "masts.json").read_bytes())

    def test_linear_interpolation_and_true_east(self):
        points = [(x, y) for y in (500, 1500, 2500) for x in (500, 1500, 2500)]
        a = cc.reconstruct([1225, 1780], 0, points)
        self.assertAlmostEqual(a.real, 1225)
        self.assertAlmostEqual(a.imag, 1780)
        b = cc.reconstruct([1750, 1130], 90, points)
        self.assertAlmostEqual(b.real, 1130)
        self.assertAlmostEqual(b.imag, -1750)
        with self.assertRaisesRegex(ValueError, "surface shape"):
            cc.reconstruct([1500, 1500], 0, points[:-1])

    def test_no_later_observations(self):
        masts = deepcopy(self.masts)
        del masts["episodes"]["later"]
        ledgers = fixture(masts)
        for v in ledgers.values():
            # Perturb the spin-up only.
            for row in v["rows"][:6]:
                for field in ("stations", "parent"):
                    for val in row[field].values():
                        val.update(mean_speed=100, mean_en=[0, 100])
        result = cc.matched(masts, ledgers)
        self.assertTrue(result["earlier_diagnostic_hours_only"])
        self.assertEqual(len(result["source_sha256"]), 4)
        self.assertEqual(set(result["periods"]), {"first", "second"})
        for stations in result["periods"].values():
            self.assertEqual(set(stations), {"1043", "ME00200", "ME00338"})
            for blocks in stations.values():
                for label, n in (
                    ("all", 24),
                    ("day", 12),
                    ("night", 12),
                    ("nested", 12),
                ):
                    stats = blocks[label]
                    self.assertEqual(stats["with_speed"], n)
                    scores = stats["scores"]
                    self.assertEqual(
                        set(scores),
                        {
                            "active",
                            "passive",
                            "insulated",
                            "parent",
                            "coastal_WRF",
                            "coastal_history",
                        },
                    )
                    for k, run in enumerate(
                        ("active", "passive", "insulated", "parent"), 1
                    ):
                        self.assertEqual(scores[run]["calc"], k)

    def test_clock_duplicate(self):
        ledgers = fixture(self.masts)
        rows = ledgers["first-active"]["rows"]
        rows[7]["utc"] = rows[8]["utc"]
        with self.assertRaisesRegex(ValueError, "duplicate"):
            cc.matched(self.masts, ledgers)

    def test_missing_speed(self):
        ledgers = fixture(self.masts)
        ledgers["second-insulated"]["rows"][-1]["stations"]["1043"]["mean_speed"] = None
        with self.assertRaisesRegex(ValueError, "missing paired hour"):
            cc.matched(self.masts, ledgers)

    def test_changed_location(self):
        masts = deepcopy(self.masts)
        masts["stations"]["ME00338"]["x_m"] += 10
        with self.assertRaisesRegex(ValueError, "survey point"):
            cc.archived(masts)

    def test_excluded_site_leak(self):
        source = cc.fetch

        def tamper(root, rel, proof):
            data = source(root, rel, proof)
            if rel.endswith("projections.json"):
                row = data["hours"][0]["cases"]["regional"]
                row["used"] = [*row["used"], "ME00338"]
            return data

        with (
            patch.object(cc, "fetch", tamper),
            self.assertRaisesRegex(ValueError, "holdout"),
        ):
            cc.archived(self.masts)

    def test_changed_cube(self):
        source = cc.fetch

        def tamper(root, rel, proof):
            data = source(root, rel, proof)
            if rel.endswith("surface.json"):
                for grid in data["fields"]["L"]:
                    for pair in grid:
                        pair[0] += 2
            return data

        with patch.object(cc, "fetch", tamper), self.assertRaises(ValueError):
            cc.archived(self.masts)


if __name__ == "__main__":
    main()
