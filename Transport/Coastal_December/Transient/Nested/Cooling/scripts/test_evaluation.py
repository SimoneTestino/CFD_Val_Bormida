"""Synthetic-only checks of the frozen wind evaluation protocol."""

from copy import deepcopy
from datetime import datetime, timedelta
from math import cos, radians, sin, sqrt
import json
import unittest

from evaluation import evaluate


H = timedelta(hours=1)
ARMS = ("passive", "active", "parent", "insulated")
MAZ = "1043"
POINT = "PIE-004201900"


def stamp(t):
    return t.isoformat() + "Z"


def model(s=1.0, en=None, start=None):
    return dict(
        mean_speed=s,
        mean_en=[0, -s] if en is None else en,
        start_en=[0, -s] if start is None else start,
    )


def observation(s=1.0, d=360):
    return dict(speed_m_s=s, from_deg=d if s is not None and s >= 0.5 else None)


def sample(key="first", points=False):
    # Independent calendar, completely synthetic values.
    day, h, n = {"first": (4, 12, 30), "second": (7, 12, 30), "later": (15, 17, 78)}[
        key
    ]
    start = datetime(2026, 12, day, h)
    times = [stamp(start + j * H) for j in range(n)]
    episode = dict(
        start_utc=times[0],
        evaluation_start_utc=times[6],
        stop_utc=stamp(start + n * H),
        spinup_hours=6,
    )
    site = {"hours": {stamp(start + j * H): observation() for j in range(-2, n + 2)}}
    stations = {MAZ: site}
    masts = dict(
        episodes={key: episode},
        stations=stations,
        point_stations={POINT: deepcopy(site)} if points else {},
    )
    codes = [MAZ, POINT] if points else [MAZ]
    runs = {
        arm: [dict(utc=t, stations={k: model() for k in codes}) for t in times]
        for arm in ARMS
    }
    return masts, runs, times[6:]


def short_case(actual, predicted):
    m, r, t = sample()
    for i, k in enumerate(t):
        m["stations"][MAZ]["hours"][k] = observation(
            actual[i] if i < len(actual) else None
        )
    for i, s in enumerate(predicted):
        r["active"][i + 6]["stations"][MAZ] = model(s)
    return evaluate(m, "first", r)["stations"][MAZ]["all"]


class EvaluationTests(unittest.TestCase):
    def test_calendar_and_archived_subperiods(self):
        for key, a, b, night in (
            (
                "first",
                "2026-12-05T02:00:00Z",
                "2026-12-05T14:00:00Z",
                "night_2026-12-04",
            ),
            (
                "second",
                "2026-12-08T05:00:00Z",
                "2026-12-08T17:00:00Z",
                "night_2026-12-07",
            ),
        ):
            m, r, _ = sample(key)
            windows = evaluate(m, key, r)["windows"]
            self.assertEqual(windows["nested"], dict(slots=12, start_utc=a, stop_utc=b))
            self.assertFalse(windows[night]["partial"])
        m, r, _ = sample("later")
        w = evaluate(m, "later", r)["windows"]
        self.assertNotIn("nested", w)
        self.assertEqual([w[k]["slots"] for k in ("all", "day", "night")], [72, 36, 36])
        self.assertEqual(
            [
                (v["slots"], v["partial"])
                for k, v in w.items()
                if k.startswith("night_")
            ],
            [(7, True), (12, False), (12, False), (5, True)],
        )

    def test_units_zero_denominator_and_thresholds(self):
        b = short_case([0, 0.5, 1, 1.25], [0.4, 0.4, 1.2, 1.7])
        a = b["scores"]["active"]
        self.assertEqual((a["n"], a["calm"], a["hits"], a["false"]), (4, 1, 1, 1))
        self.assertEqual((a["nonzero"], a["within20"], a["outside20"]), (3, 2, 1))
        self.assertAlmostEqual(a["within20_fraction"], 2 / 3)
        self.assertAlmostEqual(a["mae"], 1.15 / 4)
        self.assertAlmostEqual(a["nmae"], 1.15 / 2.75)
        self.assertAlmostEqual(a["bias"], 0.95 / 4)
        self.assertFalse(a["aggregate_within20"])
        self.assertAlmostEqual(b["active_minus_passive"]["nmae"], (1.15 - 1.75) / 2.75)
        self.assertEqual((b["with_vector"], b["common_direction"]), (3, 2))
        a = short_case([0, 0], [0, 0.3])["scores"]["active"]
        for field in (
            "within20_fraction",
            "nmae",
            "aggregate_within20",
            "direction_deg",
            "vector_mae",
        ):
            self.assertIsNone(a[field])
        a = short_case([0.5], [0.6])["scores"]["active"]
        self.assertTrue(a["aggregate_within20"])
        self.assertEqual(a["calm"], 0)

    def test_true_north_wrap_and_opposite(self):
        m, r, _ = sample()
        for row in m["stations"][MAZ]["hours"].values():
            row["from_deg"] = 350
        for f in r["active"]:
            f["stations"][MAZ] = model(en=[-sin(radians(10)), -cos(radians(10))])
        for f in r["parent"]:
            f["stations"][MAZ] = model(en=[-sin(radians(170)), -cos(radians(170))])
        b = evaluate(m, "first", r)["stations"][MAZ]["all"]
        a = b["scores"]["active"]
        self.assertAlmostEqual(a["direction_deg"], 20)
        self.assertAlmostEqual(a["vector_mae"], 2 * sin(radians(10)))
        self.assertAlmostEqual(a["common_vector"], a["vector_mae"])
        self.assertAlmostEqual(b["scores"]["parent"]["direction_deg"], 180)
        self.assertAlmostEqual(b["scores"]["parent"]["vector_mae"], 2)

    def test_effective_vector_and_scalar_mean_are_distinct(self):
        m, r, _ = sample()
        for f in r["active"]:
            f["stations"][MAZ] = model(1, [0, 0])
        b = evaluate(m, "first", r)["stations"][MAZ]["all"]
        self.assertEqual(
            (b["with_speed"], b["with_vector"], b["common_direction"]), (24, 24, 0)
        )
        a = b["scores"]["active"]
        self.assertEqual(a["mae"], 0)
        self.assertEqual(a["calm"], 0)
        self.assertEqual(a["resultant_speed"]["mae"], 1)
        self.assertEqual(a["vector_mae"], 1)
        self.assertIsNone(a["common_vector"])
        self.assertTrue(all(v["direction_deg"] is None for v in b["scores"].values()))
        self.assertIsNone(b["active_minus_passive"]["direction_deg"])

    def test_point_marks_use_only_start_vector(self):
        m, r, t = sample(points=True)
        for f in r["active"]:
            f["stations"][POINT] = model(3, [0, -3], [-1, 0])
        m["point_stations"][POINT]["hours"][t[0]] = observation(None)
        r["parent"][7]["stations"][POINT]["start_en"] = None
        out = evaluate(m, "first", r)
        b = out["point_stations"][POINT]["all"]
        self.assertEqual(b["with_speed"], 22)
        self.assertEqual(out["stations"][MAZ]["all"]["with_speed"], 24)
        a = b["scores"]["active"]
        self.assertEqual(a["mae"], 0)
        self.assertAlmostEqual(a["direction_deg"], 90)
        self.assertAlmostEqual(a["vector_mae"], sqrt(2))
        self.assertNotIn("resultant_speed", a)

    def test_shared_missing_and_no_interpolation(self):
        m, r, t = sample()
        r["passive"][6]["stations"].clear()
        r["insulated"][7]["complete"] = False
        r["active"][8]["stations"][MAZ]["mean_speed"] = float("nan")
        r["parent"][9]["stations"][MAZ]["mean_en"] = [float("inf"), 1]
        del r["parent"][10]
        m["stations"][MAZ]["hours"][t[6]] = observation(None)
        out = evaluate(m, "first", r)
        json.dumps(out, allow_nan=False)
        b = out["stations"][MAZ]["all"]
        self.assertEqual(
            (b["excluded"], b["with_speed"], b["missing_observation"]), (6, 18, 1)
        )
        self.assertEqual(
            b["missing_by_arm"], dict(active=1, parent=2, passive=1, insulated=1)
        )
        self.assertTrue(all(row["n"] == 18 for row in b["scores"].values()))
        self.assertEqual(b["transition_pairs"], 16)
        self.assertEqual(b["persistence"]["with_speed"], 17)

    def test_previous_hour_only_and_spinup(self):
        m, r, t = sample()
        for f in r["active"][:6]:
            f["stations"][MAZ] = model(0.1)
        m["stations"][MAZ]["hours"][r["passive"][5]["utc"]] = observation(2)
        m["stations"][MAZ]["hours"][t[0]] = observation(0.4)
        b = evaluate(m, "first", r)["stations"][MAZ]["all"]
        self.assertEqual(b["transition_pairs"], 23)
        self.assertAlmostEqual(b["scores"]["active"]["bias"], 0.6 / 24)
        self.assertEqual(b["scores"]["active"]["onsets"]["observed"], 0)
        self.assertEqual(b["scores"]["active"]["recoveries"]["observed"], 1)
        self.assertAlmostEqual(
            b["persistence"]["scores"]["persistence"]["mae"], 2.2 / 24
        )
        self.assertEqual(b["persistence"]["with_vector"], 22)

    def test_onsets_recoveries_and_episode_fragments(self):
        b = short_case([1, 0.49, 0.49, 1, 1, 0.1, 1], [1, 0.2, 1, 1, 0.6, 1, 0.25])
        a = b["scores"]["active"]
        self.assertEqual(
            a["onsets"], dict(observed=2, predicted=2, hits=1, miss=1, false=1)
        )
        self.assertEqual(
            a["recoveries"], dict(observed=2, predicted=1, hits=0, miss=2, false=1)
        )
        self.assertEqual(a["episodes"]["observed_complete"], 2)
        self.assertEqual(a["episodes"]["predicted_complete"], 1)
        self.assertEqual(a["episodes"]["hits"], 1)
        self.assertEqual(a["episodes"]["false"], 1)
        self.assertEqual(a["episodes"]["exact_complete"], 0)
        b = short_case([0.2, None, 0.2, 1, 0.2, 1], [0.2, 0.2, 0.2, 1, 0.2, 1])
        a = b["scores"]["active"]
        self.assertEqual(a["episodes"]["observed"], 3)
        self.assertEqual(a["episodes"]["left_censored"], 2)
        self.assertEqual(a["episodes"]["right_censored"], 1)
        self.assertEqual(a["episodes"]["exact_complete"], 1)
        self.assertEqual(a["onsets"]["observed"], 1)
        self.assertEqual(b["transition_pairs"], 3)

    def test_boundary_transitions_are_assigned_to_arrival_band(self):
        m, r, t = sample()
        self.assertTrue(t[12].endswith("T06:00:00Z"))
        m["stations"][MAZ]["hours"][t[12]] = observation(0.2)
        r["active"][18]["stations"][MAZ] = model(0.2)
        b = evaluate(m, "first", r)["stations"][MAZ]
        self.assertEqual(b["day"]["scores"]["active"]["onsets"]["hits"], 1)
        self.assertEqual(b["night"]["scores"]["active"]["onsets"]["hits"], 0)
        self.assertEqual(b["day"]["scores"]["active"]["episodes"]["left_censored"], 1)
        self.assertEqual(b["all"]["scores"]["active"]["episodes"]["exact_complete"], 1)
        self.assertEqual(
            b["night"]["transition_pairs"] + b["day"]["transition_pairs"], 23
        )

    def test_clock_intersection_holds_model_labels_fixed(self):
        m, r, t = sample("later")
        site = m["stations"][MAZ]
        site["hours"][m["episodes"]["later"]["stop_utc"]] = observation(None)
        site["provisional_hours"] = {m["episodes"]["later"]["stop_utc"]: observation()}
        site["hours"][t[10]] = observation(2)
        site["hours"][t[20]]["from_deg"] = None
        r["active"][16]["stations"][MAZ] = model(2)
        out = evaluate(m, "later", r)
        self.assertEqual(out["stations"][MAZ]["all"]["with_speed"], 72)
        for k, blocks in out["mazzucca_offsets"].items():
            b = blocks["all"]
            self.assertEqual(
                (b["with_speed"], b["with_vector"], b["common_direction"]), (71, 68, 68)
            )
            self.assertAlmostEqual(
                b["scores"]["active"]["mae"], 0 if k == "0" else 2 / 71
            )
            self.assertEqual(b["transition_pairs"], 70)
        # Asymmetric lag: a larger measurement at t+1 must move to model t for +1.
        r["active"][16]["stations"][MAZ] = model(1)
        r["active"][15]["stations"][MAZ] = model(2)
        out = evaluate(m, "later", r)["mazzucca_offsets"]
        self.assertEqual(out["1"]["all"]["scores"]["active"]["mae"], 0)
        self.assertGreater(out["-1"]["all"]["scores"]["active"]["mae"], 0)

    def test_optional_histories_are_matched_separately(self):
        m, r, _ = sample()
        r["previous_chain"] = deepcopy(r["parent"][8:12])
        r["inactive"] = []
        before = deepcopy((m, r))
        b = evaluate(m, "first", r)["stations"][MAZ]["all"]
        self.assertEqual((m, r), before)
        self.assertEqual(b["with_speed"], 24)
        self.assertEqual(b["optional"]["previous_chain"]["with_speed"], 4)
        self.assertTrue(
            all(v["n"] == 4 for v in b["optional"]["previous_chain"]["scores"].values())
        )
        self.assertEqual(b["optional"]["inactive"]["with_speed"], 0)
        self.assertIsNone(b["optional"]["inactive"]["scores"]["active"]["nmae"])
        json.dumps(b, allow_nan=False)

    def test_exact_calm_limit_survives_rotation_of_observations(self):
        m, r, _ = sample()
        for i, k in enumerate(m["stations"][MAZ]["hours"]):
            m["stations"][MAZ]["hours"][k] = observation(0.5, 1 + i)
        b = evaluate(m, "first", r)["stations"][MAZ]["all"]["persistence"]
        self.assertEqual(
            (b["with_speed"], b["with_vector"], b["common_direction"]), (24, 24, 24)
        )
        prev = b["scores"]["persistence"]
        self.assertEqual((prev["calm"], prev["predicted_calm"]), (0, 0))
        self.assertAlmostEqual(prev["direction_deg"], 1)

    def test_invalid_units_geometry_flags_and_duplicate_labels(self):
        def rejects(change):
            m, r, t = sample()
            change(m, r, t)
            with self.assertRaises(ValueError):
                evaluate(m, "first", r)

        rejects(lambda m, r, t: r["parent"].append(r["parent"][0]))
        rejects(lambda m, r, t: r["passive"][6].update(utc="2026-12-05T00:00:00+01:00"))
        rejects(lambda m, r, t: r.pop("insulated"))
        rejects(lambda m, r, t: r.update(persistence=[]))
        rejects(
            lambda m, r, t: r["active"][6]["stations"][MAZ].update(mean_en=[1, 2, 3])
        )
        rejects(lambda m, r, t: r["active"][6]["stations"][MAZ].update(mean_speed=-1))
        rejects(
            lambda m, r, t: r["active"][6]["stations"][MAZ].update(mean_en=[0, 3.6])
        )
        rejects(lambda m, r, t: m["stations"][MAZ]["hours"][t[0]].update(from_deg=370))
        rejects(
            lambda m, r, t: m["stations"][MAZ]["hours"].update(
                {t[0]: dict(speed_km_h=3.6)}
            )
        )
        rejects(
            lambda m, r, t: m["stations"][MAZ].update(
                quality={t[0]: {"flag": "STRUMENTALE"}}
            )
        )
        rejects(lambda m, r, t: m["episodes"]["first"].update(spinup_hours=5))


if __name__ == "__main__":
    unittest.main()
