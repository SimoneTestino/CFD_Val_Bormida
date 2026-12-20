"""Fault-injection and arithmetic tests for the temporal comparison."""

import copy
import math
import unittest

import timing as t


class Windows(unittest.TestCase):
    def setUp(self):
        self.x = [1.0] * 72 + [0.0] * 24
        self.y = [0.0] * 72 + [4.0] * 24

    def test_equal_and_opposite(self):
        d = t.concentration(self.x, self.y)
        self.assertEqual(d["all"]["signed_all_hours"], -0.25)
        self.assertEqual(d["all"]["absolute_all_hours"], 1.75)
        self.assertEqual(d["hours_for_half_absolute"], 21)
        self.assertEqual(d["top6_utc"], t.CLOCK[72:78])
        self.assertEqual(d["leave_out"]["day"]["opposite"], 1)
        self.assertEqual(
            d["leave_out"]["day"]["maximum"]["start_omitted_utc"], t.CLOCK[72]
        )
        self.assertEqual(d["leave_out"]["day"]["maximum"]["remaining_mean"], 1.0)

    def test_window_counts_and_crossing_midnight(self):
        diffs = [1.0] * 96
        diffs[20:32] = [-10.0] * 12
        for k in (6, 12, 24):
            self.assertEqual(t.direction_test(diffs, k, False)["possible"], 97 - k)
        z = t.direction_test(diffs, 12, False)
        self.assertEqual(z["maximum"]["start_omitted_utc"], t.CLOCK[20])
        self.assertEqual(z["maximum"]["remaining_mean"], 1.0)
        self.assertEqual(t.direction_test(diffs, 24, True)["possible"], 4)

    def test_cancellation(self):
        d = t.concentration([0.0, 1.0] * 48, [1.0, 0.0] * 48)
        self.assertEqual(d["all"]["signed_all_hours"], 0)
        self.assertEqual(d["hours_for_half_absolute"], 48)
        self.assertEqual(d["leave_out"]["24"]["ties"], 73)
        zeros = t.concentration(self.x, self.x)
        self.assertIsNone(zeros["largest_six"]["absolute_share"])
        self.assertIsNone(zeros["hours_for_half_absolute"])
        self.assertFalse(zeros["top6_utc"])

    def test_all_wind_groups(self):
        d = t.groups(
            self.x, self.y, [0.0, 0.4, 0.5, 1.0] * 24, [0.0, 0.5, 0.4, 1.201] * 24
        )
        for k in t.GROUPS:
            self.assertEqual(d[k]["n"], 24)
        self.assertEqual(d["observed_calm"]["n"], 48)
        self.assertEqual(t.category(0, 0.5), "calm_missed")
        self.assertEqual(t.category(0.5, 0.6), "noncalm_within20")
        self.assertEqual(t.category(0.5, 0.6001), "noncalm_above20")
        self.assertEqual(t.category(1.0, 0.0), "noncalm_above20")
        self.assertEqual(t.category(0.49999, 0.0), "calm_detected")

    def test_empty_groups(self):
        z = t.groups(self.x, self.y, [0.0] * 96, [0.5] * 96)
        self.assertEqual(z["calm_missed"]["signed_all_hours"], -0.25)
        self.assertIsNone(z["calm_detected"]["mean_f"])
        self.assertEqual(z["calm_detected"]["absolute_share"], 0)
        self.assertEqual(z["observed_noncalm"]["absolute_share"], 0)

    def test_no_dropped_samples(self):
        with self.assertRaises(ValueError):
            t.concentration(self.x[:95], self.y)
        with self.assertRaises(ValueError):
            t.concentration(self.x, [math.inf] * 96)
        with self.assertRaises(ValueError):
            t.groups(self.x, self.y, [0.0] * 96, [-1.0] * 96)
        with self.assertRaises(ValueError):
            t.groups(self.x, self.y, [math.nan] * 96, [1.0] * 96)
        with self.assertRaises(ValueError):
            t.reconcile([], t.contribution(range(96), self.x, self.y))

    def test_compare_structure_and_values(self):
        a = t.concentration(self.x, self.y)
        b = copy.deepcopy(a)
        t.compare(a, b)
        b["largest_six"]["n"] = True
        with self.assertRaises(ValueError):
            t.compare(a, b)
        b = copy.deepcopy(a)
        b["leave_out"]["day"]["minimum"]["remaining_mean"] += 0.008
        with self.assertRaises(ValueError):
            t.compare(a, b)


class Sensors(unittest.TestCase):
    def test_wind_cancellation(self):
        loc = dict(x=443000.0, y=4915000.0)
        geo = dict(
            utm32_m=list(loc.values()),
            cells_utm32_m=[
                [442500, 4914500],
                [443500, 4914500],
                [442500, 4915500],
                [443500, 4915500],
            ],
            weights=[0.25] * 4,
        )
        row = [[3.0, -4.0]] * 9
        row[5] = row[7] = [-3.0, 4.0]
        surface = dict(
            first_utc=t.UTC[0],
            step_h=1,
            shape=[144, 9, 2],
            components=["grid_east_m_s", "grid_north_m_s"],
            order="row major, south to north then west to east within a row",
            fields={"L": [row] * 144},
        )
        self.assertEqual(t.probe(surface, geo, "L", loc), [0.0] * 144)
        row[7] = [3.0, -4.0]
        self.assertEqual(t.probe(surface, geo, "L", loc), [2.5] * 144)
        geo["weights"][0] += 0.001
        with self.assertRaises(ValueError):
            t.probe(surface, geo, "L", loc)
        geo["weights"][0] = 0.25
        surface["first_utc"] = t.UTC[1]
        with self.assertRaises(ValueError):
            t.probe(surface, geo, "L", loc)

    def test_observed_labels_and_padding(self):
        subset = dict(
            columns=["speed", "from_deg"],
            units=["m/s", "°"],
            source={
                "1043": {
                    k: dict(status={"OPERATORE_PRIMO_LIVELLO": 720})
                    for k in ("first", "second")
                }
            },
            first="2026-11-01T00",
            values=[[i, 10] for i in range(1056)],
        )
        self.assertEqual(t.series(subset), list(range(769, 914)))
        subset["values"][913][0] = None
        with self.assertRaises(ValueError):
            t.series(subset)
        subset["first"] = "2026-11-01T01"
        with self.assertRaises(ValueError):
            t.series(subset)

    def test_wind_anchor(self):
        anchor = dict(n=144, nmae=1.0, mae=1.0, bias=1.0, hits=0, false=0)
        t.authenticate([1.0] * 144, [2.0] * 144, anchor)
        for field in anchor:
            with self.assertRaises(ValueError):
                t.authenticate(
                    [1.0] * 144, [2.0] * 144, {**anchor, field: anchor[field] + 1}
                )

    def test_tracer_alignment(self):
        cfg = dict(
            site="cengio",
            field="L",
            dt=60,
            test="history",
            start=0,
            stop=144,
            id="cengio-L-history",
            registry="frozen",
        )
        rows = [dict(utc=utc, cell=[1.0] * 15, patch=[1.0] * 15) for utc in t.UTC]
        for when in (0, 48, 143):
            doc = dict(config=cfg, hours=copy.deepcopy(rows))
            self.assertEqual(t.source(doc, "cengio", "L", "frozen"), rows[48:])
            doc["hours"][when]["utc"] = "out of order"
            with self.assertRaises(ValueError):
                t.source(doc, "cengio", "L", "frozen")
        with self.assertRaises(ValueError):
            t.source(dict(config=cfg, hours=rows), "ferrania", "L", "frozen")


if __name__ == "__main__":
    unittest.main()
