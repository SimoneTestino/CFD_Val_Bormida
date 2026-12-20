"""Faults in clocks, spatial interpolation, masks and thermal comparisons."""

from datetime import datetime
import unittest

import capture_screen as grab
import screen_test as temp
import check_screen as test


class Tests(unittest.TestCase):
    def test_published(self):
        self.assertEqual(test.replay(*test.packets()), 1080)

    def test_hourly_means(self):
        t = datetime(2026, 12, 16, 2)

        def block(v, label):
            return {
                "init": label,
                "model_C": {k: [float(v), float(4 * v)] for k in grab.SITES},
            }

        panel = {temp.iso(t): block(2, "A"), temp.iso(t + temp.H): block(4, "B")}
        for mode, expected in (("hour", 3), ("start", 2), ("end", 4), ("nearest", 12)):
            self.assertEqual(set(temp.field(t, panel, mode).values()), {expected})
        self.assertIsNone(temp.field(t, panel, "same_cycle"))

    def test_boundary_precedence(self):
        c = grab.CUT
        merged, checks = grab.join({c - temp.H: 1, c: 0}, {c - temp.H: 2, c: 3})
        self.assertEqual(merged, {c - temp.H: 1, c: 3})
        self.assertEqual(checks["different"], 1)

    def test_not_enough_data(self):
        t = {grab.MONTENOTTE: 1, grab.CAIRO: None, grab.FERRANIA: 0}
        self.assertIsNone(temp.estimate(t, True))
        self.assertEqual(temp.estimate(t, False), 1)
        self.assertEqual(temp.scores([]), {"n": 0})
        self.assertEqual(temp.wind_status(None), "missing")

    def test_threshold(self):
        self.assertEqual(temp.sign(0, 0), "other_other")
        self.assertEqual(temp.sign(-1, 0.001), "other_warm")
        self.assertEqual(temp.wind_status(0.5), "wind")

    def test_pair(self):
        self.assertEqual(
            temp.estimate({grab.MONTENOTTE: 2, grab.CAIRO: 3, grab.FERRANIA: 1}, True),
            -1,
        )
        score = temp.scores([(-4, -2), (0, -2)])
        self.assertEqual(score["bias"], 0)
        self.assertEqual(score["mae"], 2)
        self.assertEqual(score["rmse"], 2)

    def test_card_identity(self):
        with self.assertRaises(ValueError):
            grab.point(b"<TD>Wrong</TD>", "ME00325", "FERRANIA")

    def test_changed_mast(self):
        c, b = test.packets()
        c["hourly_classes"][test.stamp(50)]["calm"][0] = "missing"
        with self.assertRaisesRegex(ValueError, "OPAS clock continuity"):
            test.replay(c, b)

    def test_changed_init(self):
        c, b = test.packets()
        b["hours"][test.stamp(30)]["init"] = "other"
        with self.assertRaisesRegex(ValueError, "Weather cycles"):
            test.replay(c, b)

    def test_changed_model_sample(self):
        c, b = test.packets()
        b["hours"][test.stamp(51)]["model_C"]["ME00325"][1] += 12
        with self.assertRaisesRegex(ValueError, "Paired model mean"):
            test.replay(c, b)

    def test_changed_sign(self):
        c, b = test.packets()
        c["results"]["later"]["comparisons"]["hour"]["both"]["counts"][
            "warm_other"
        ] += 1
        with self.assertRaisesRegex(ValueError, "Sign table"):
            test.replay(c, b)

    def test_changed_clock(self):
        c, b = test.packets()
        c["results"]["first"]["comparisons"]["start"]["both"]["calms"]["-1"][
            "warm_other"
        ]["calm"] += 1
        with self.assertRaisesRegex(ValueError, "Wind clocks"):
            test.replay(c, b)

    def test_bad_mean(self):
        c, b = test.packets()
        c["results"]["first"]["comparisons"]["end"]["thermometers"]["ME00075"][
            "bias"
        ] += 1
        with self.assertRaisesRegex(ValueError, "Bias convention"):
            test.replay(c, b)


if __name__ == "__main__":
    unittest.main()
