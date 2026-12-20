"""Fault-injection tests for the joint calm / pass comparison."""

import unittest
from copy import deepcopy
from coincidence import (
    PASS,
    calculate,
    high_intervals,
    decode,
    check_pass_clock,
    test_model as classify_model,
    pair,
)


class Checks(unittest.TestCase):
    def setUp(self):
        self.obs = [0.4 if i % 7 < 3 else 1.0 for i in range(-1, 145)]
        self.models = {"L": [0.5] * 144, "regional": [0.1] * 144}
        self.masts = {PASS: [5.0 if i % 4 < 2 else 4.9 for i in range(144)]}
        self.cases = calculate(self.obs, self.models, self.masts)
        self.intervals = high_intervals(self.masts[PASS])

    def check(self):
        check_pass_clock(self.intervals, self.obs, self.models, self.cases)

    def test_intervals(self):
        self.check()
        for v in (
            [5.0] * 144,
            [0.2] * 144,
            [0.3, 5.1] * 72,
            [6.0] * 24 + [0.0] * 6 + [5.0] * 114,
        ):
            self.assertEqual(decode(high_intervals(v)), [x >= 5 for x in v])
        self.assertEqual(high_intervals([5.0] * 144), [[0, 144]])
        self.assertEqual(high_intervals([4.99] * 144), [])
        for bad in (
            [[0, 0]],
            [[0, 1], [1, 2]],
            [[145, 146]],
            [[0, 10], [4, 20]],
            [[-1, 1]],
        ):
            with self.assertRaises(ValueError):
                decode(bad)

    def test_interrupted_episodes(self):
        x = pair([0.1] * 24, [5.0, 5.0, None, 6.0, 5.0, 5.0] + [0.1] * 18, 48)
        self.assertEqual(x["overlap_duration_h"], [2, 3])
        self.assertEqual(x["table"][0], [18, 0, 0, 5, 1])
        self.assertEqual(x["unmatched_utc"], ["2026-12-05T02:00:00Z"])

    def test_calms_and_boundary(self):
        x = classify_model(
            [0.49, 0.5, 0.0, 0.4], [5.0, 5.0, 6.0, 4.99], [0.5, 0.1, 0.49, 0.5]
        )
        self.assertEqual(x["at_least_5"]["n"], 2)
        self.assertEqual(x["at_least_5"]["hits"], 1)
        self.assertEqual(x["below_5"]["n"], 1)
        self.assertEqual(x["below_5"]["hits"], 0)
        with self.assertRaises(ValueError):
            classify_model([0.1], [None], [0.1])

    def test_shifted_mast(self):
        self.cases["5"]["1"] = deepcopy(self.cases["5"]["-1"])
        with self.assertRaises(ValueError):
            self.check()

    def test_changed_speed(self):
        self.cases["after_spinup"]["0"]["models"]["L"]["at_least_5"]["simulated"][
            "mean"
        ] = 3
        with self.assertRaises(ValueError):
            self.check()

    def test_compensating_misses(self):
        r = self.cases["after_spinup"]["0"]["models"]["regional"]
        r["at_least_5"]["hits"] -= 1
        r["below_5"]["hits"] += 1
        with self.assertRaises(ValueError):
            self.check()

    def test_wrong_gaps(self):
        self.cases["all"]["0"]["masts"][PASS]["speed_gap_m_s"]["mean"] += 0.1
        with self.assertRaises(ValueError):
            self.check()

    def test_change_in_time(self):
        self.intervals = self.intervals[1:]
        with self.assertRaises(ValueError):
            self.check()

    def test_shapes(self):
        with self.assertRaises(ValueError):
            pair([0] * 23, [0] * 23, 0)
        with self.assertRaises(ValueError):
            pair([0] * 24, [0] * 23, 0)


if __name__ == "__main__":
    unittest.main()
