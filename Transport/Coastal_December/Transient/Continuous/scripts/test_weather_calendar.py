"""Independent arithmetic and time-selection checks for the frequency comparison."""

import itertools
from fractions import Fraction
import unittest

from daily_winds import bin_id, panel_dates
from weather_calendar import (
    cautious,
    combine,
    histogram,
    enough,
    period,
    rolling,
    stats,
    tv,
    MODES,
)

NA = float("nan")


def day(items):
    counts = [0] * 29
    for at, v in items.items():
        counts[at] = v
    return counts


class Tests(unittest.TestCase):
    def test_calendar_bridge(self):
        dates = panel_dates()
        self.assertEqual(len(set(dates)), 576)
        self.assertEqual(dates[215], "2026-08-07T23:00:00Z")
        self.assertEqual(dates[216], "2026-12-01T00:00:00Z")
        self.assertEqual(dates[-1], "2026-12-15T23:00:00Z")

    def test_degrees_of_origin(self):
        for d in (360, 359.9, 337.5, 22.4999):
            self.assertEqual(bin_id(0.5, d), 5)
        for d in (22.5, 45, 67.49):
            self.assertEqual(bin_id(0.5, d), 6)
        for anchor in (45, 90, 135, 180, 225, 270, 315, 360):
            self.assertEqual(bin_id(0.5, anchor), 5 + int(anchor / 45) % 8)
        for d in (0, -1, 361):
            with self.assertRaises(ValueError):
                bin_id(2.0, d)

    def test_calm_and_missing(self):
        self.assertEqual(bin_id(NA, NA), 0)
        self.assertEqual(bin_id(0.0, NA), 1)
        self.assertEqual(bin_id(0.4999, NA), 1)
        self.assertEqual(bin_id(0.5, NA), 2)
        self.assertEqual(bin_id(2.0, NA), 3)
        self.assertEqual(bin_id(5.0, NA), 4)
        self.assertEqual(bin_id(5.0, 270), 27)
        for s, d in [(NA, 216), (0.0, 225), (-1.0, NA), (float("inf"), NA)]:
            with self.assertRaises(ValueError):
                bin_id(s, d)

    def test_merge_counts(self):
        row = day({0: 1, 1: 3, 2: 2, 3: 1, 4: 2, 5: 4, 13: 2, 21: 6, 28: 3})
        self.assertEqual(histogram(row, "speed"), [3, 6, 3, 11])
        self.assertEqual(histogram(row, "direction"), [3, 12, 0, 0, 0, 0, 0, 0, 3])
        self.assertEqual(sum(histogram(row, "joint")), 18)
        for mode, labels in MODES.items():
            self.assertEqual(len(labels), len(histogram(row, mode)))

    def test_distance_identities(self):
        self.assertEqual(tv([8, 2], [2, 8]), Fraction(3, 5))
        self.assertEqual(tv([8, 2], [32, 8]), 0)
        self.assertEqual(tv([9, 0], [0, 20]), 1)
        a, b = [0, 5, 1, 7], [1, 1, 1, 1]
        agreement = sum(
            min(Fraction(x, sum(a)), Fraction(y, sum(b))) for x, y in zip(a, b)
        )
        self.assertEqual(tv(a, b), 1 - agreement)
        self.assertEqual(tv(a, b), tv(b, a))
        self.assertEqual(cautious(a, b, sum(a), sum(b)), (tv(a, b),) * 2)
        with self.assertRaises(ValueError):
            tv([0, 0], [1, 0])

    def test_all_completions_with_different_denominators(self):
        for a, b in itertools.product(
            ([0, 1], [1, 1], [3, 0]), ([0, 1], [2, 1], [4, 2])
        ):
            za, zb = sum(a) + 2, sum(b) + 3
            lo, hi = cautious(a, b, za, zb)
            for i, j in itertools.product(range(3), range(4)):
                x = tv([a[0] + i, a[1] + 2 - i], [b[0] + j, b[1] + 3 - j])
                self.assertLessEqual(lo, x)
                self.assertGreaterEqual(hi, x)

    def test_context_excludes_block(self):
        days = [[24, 0], [24, 0], [0, 24], [0, 24]]
        self.assertEqual(list(rolling(days, 2, False)), [1, 0, 1])
        self.assertEqual(list(rolling(days, 2, True)), [0.5, 0, 0.5])
        self.assertEqual(
            stats([Fraction(1, 3), Fraction(1, 2), 1], Fraction(1, 2)),
            {"count": 3, "closer": 1, "same": 1, "farther": 1, "median": 0.5},
        )

    def test_incomplete_windows(self):
        self.assertTrue(enough(90, 100))
        self.assertFalse(enough(89, 100))
        a = [day({1: 24})] * 8
        self.assertFalse(period(a + [day({2: 24})] * 4, 4, "joint")["usable"])
        self.assertEqual(period(a + [day({2: 24})] * 4, 4, "speed")["distance"], 1)
        self.assertEqual(
            period(a + [day({0: 24})] * 4, 4, "speed")["unclassified"], [96, 0]
        )
        self.assertEqual(
            list(rolling([[0, 0], [0, 24], [24, 0], [24, 0]], 2, False)), []
        )

    def test_exact_context_and_coverage(self):
        x = [day({1: 24})] * 365
        for w in (4, 6):
            r = period(x + [day({5: 24})] * w, w, "joint")
            self.assertEqual(r["distance"], 1)
            self.assertEqual(r["bounds"], [1, 1])
            self.assertEqual(r["excess"]["classes"], ["0.5–<2 N"])
            self.assertEqual(r["shortfall"]["classes"], ["calm"])
            self.assertEqual(r["excluding"]["closer"], 366 - w)
            self.assertEqual(r["uncovered_reference_share"], 1)
        self.assertEqual(combine([[0, 2], [6, 0]]), [6, 2])


if __name__ == "__main__":
    unittest.main()
