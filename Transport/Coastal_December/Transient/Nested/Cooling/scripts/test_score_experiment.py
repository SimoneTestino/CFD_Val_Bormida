"""Synthetic-only source checks and public replay. Never read a running case."""

from contextlib import redirect_stdout
from copy import deepcopy
from datetime import datetime
from hashlib import sha256
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import score_experiment as sc

SITES = sorted(sc.SITES)
SOFTWARE = {"scripts/synthetic.py": sc.digest("fixture")}


def receipt(t):
    stamp = sc.ev.utc(t)
    low = dict(
        utc=stamp,
        file=t.strftime("%d-%H.npz"),
        url=sc.PORTAL + t.strftime("%Y/%m/%d/wrf5_d02_%Y%m%dZ%H00.nc"),
        init=t.strftime("%Y-%m-%d_%H:%M:%S"),
        etag="test",
        bytes=1,
        arrays_sha256=sc.digest(["low", stamp]),
    )
    return dict(
        low=low,
        upper=dict(
            utc=stamp,
            pbl=1,
            nlev=31,
            min_upper_m=9500.0,
            original_sha256=low["arrays_sha256"],
            arrays_sha256=sc.digest(["high", stamp]),
        ),
    )


def fixture_inputs():
    atmosphere = dict(
        crop_native_ij_exclusive=sc.CROP,
        hours=[receipt(datetime(2026, 12, 3) + i * sc.ev.HOUR) for i in range(145)],
    )
    forcing = dict(
        crop_native_ij_exclusive=sc.CROP,
        episodes={k: [receipt(t) for t in sc.dates(k)] for k in sc.KEYS},
    )
    episodes, hours = {}, {}
    for k in sc.KEYS:
        dates = sc.dates(k)
        episodes[k] = dict(
            start_utc=sc.ev.utc(dates[0]),
            stop_utc=sc.ev.utc(dates[-1]),
            evaluation_start_utc=sc.ev.utc(dates[6]),
            spinup_hours=6,
        )
        for t in dates:
            hours[sc.ev.utc(t)] = dict(speed_m_s=1.0, from_deg=360.0)
    masts = dict(episodes=episodes, stations={}, point_stations={})
    locations = {}
    for i, code in enumerate(SITES):
        fixed = dict(
            name="Site " + str(i),
            x_m=435125.0 + i * 1000 + 62.5,
            y_m=4914125.0 + 187.5,
            longitude=8.2,
            latitude=44.4,
            elevation_m=425.0,
            anemometer_height_m=10.0,
        )
        locations[code] = fixed
        section = "point_stations" if code.startswith("PIE") else "stations"
        masts[section][code] = dict(
            **fixed,
            grid_convergence_deg=0.0,
            edge_m=4062.5 + i * 1000,
            hours=deepcopy(hours),
        )
    tests = {
        k: dict(
            steps=3,
            max_abs_K=0.0,
            max_velocity_m_s=0.0,
            peak_div_s=0.0,
            abs_thermal_residual_K_m3_s=0.0,
            forcing_sha256=sc.digest("mock"),
        )
        for k in (
            "active-rest",
            "passive-uniform",
            "passive-loss",
            "insulated-loss",
            "passive-gain",
        )
    }
    flow = dict(
        uniform=dict(min_K=1.0, max_K=1.0, peak_div_s=0.0),
        front=dict(min_K=1.0, max_K=7.0, peak_div_s=0.0),
        pressure=dict(
            gamg=dict(forcing_sha256=sc.digest("same")),
            preconditioned=dict(forcing_sha256=sc.digest("same")),
            max_U_m_s=0.0,
            max_theta_K=0.0,
            max_flux_m3_s=0.0,
        ),
        restart=dict(max_difference=0.0),
    )
    balance = dict(
        step_s=20,
        budget=dict(steps=20, max_velocity_m_s=0.0),
        peak_abs_w_m_s_by_layer=[0.0] * 13,
    )
    return dict(
        locations=locations,
        masts=masts,
        forcing=forcing,
        atmosphere=atmosphere,
        controls=tests,
        balance=balance,
        **{"flow-controls": flow},
    )


def geometry(items):
    return {
        code: dict(
            **items["locations"][code],
            native_cells=list(range(i * 4, i * 4 + 4)),
            weights=[0.1875, 0.0625, 0.5625, 0.1875],
            grid_ground_m=420.0,
            grid_height_m=10.0,
            rotation=[1.0, 0.0],
        )
        for i, code in enumerate(SITES)
    }


def sample():
    return dict(
        start_en=[0.0, -1.0], mean_en=[0.0, -1.0], end_en=[0.0, -1.0], mean_speed=1.0
    )


def environment():
    return dict(
        columns=21,
        bottom_u10_max_difference_m_s=0.0,
        mean_kinematic_heat_K_m_s=0.001,
        lowest_theta_K=287.0,
        lowest_diffusion_m2_s=5.0,
    )


def bundle(key, arm, t, step, previous):
    flux = 0.0 if arm == "insulated" else 0.001 * sc.AREA
    forcing = b"prefix" + sc.ev.utc(t).encode() + sc.ev.utc(t + sc.ev.HOUR).encode()
    budget = dict(
        steps=3600 // step,
        initial_div_s=1e-10,
        max_courant=0.5,
        max_velocity_m_s=2.0,
        max_edge_correction_m_s=0.1,
        theta_range_K=[280.0, 290.0],
        peak_div_s=1e-9,
        mean_div_s=1e-10,
        thermal_terms_K_m3_s=dict(tendency=flux, exterior=0.0, exchange=0.0, flux=flux),
        abs_thermal_residual_K_m3_s=0.0,
        relative_thermal_l1=0.0,
        layer_solver=True,
        pressure_iterations=1200,
        state_sha256=sc.digest([key, arm, step, sc.ev.utc(t)]),
        previous_sha256=previous,
        forcing_sha256=sha256(forcing).hexdigest(),
    )
    profiles = {c: [[0.0, -1.0, 0.0, 287.0, 5.0] for _ in range(3)] for c in SITES}
    endpoint = dict(
        max_abs_w_m_s=0.0,
        cell_yxz=[0, 0, 0],
        interior_max_abs_w_m_s=0.0,
        interior_p99_abs_w_m_s=0.0,
        profile_10_100_300m=profiles,
    )
    return dict(
        budget=budget,
        stations={c: dict(**sample(), theta_K=287.0) for c in SITES},
        endpoint=endpoint,
    )


def ledgers(items):
    result = {}
    for key, arm in sc.PAIRS:
        setup = dict(
            episode=key,
            arm=arm,
            step_s=20,
            pressure_corrections=[2, 1],
            software=SOFTWARE.copy(),
            fields_sha256=sc.digest(items["forcing"]["episodes"][key]),
            receptors=geometry(items),
        )
        rows = []
        previous = None
        for i, t in enumerate(sc.dates(key)[:-1]):
            row = bundle(key, arm, t, 20, previous)
            if i in (6, 18):
                row["half"] = bundle(key, arm, t, 10, previous)
            row.update(
                utc=sc.ev.utc(t),
                background_start=environment(),
                background_end=environment(),
                parent={c: sample() for c in SITES},
            )
            rows.append(row)
            previous = row["budget"]["state_sha256"]
        result[key + "-" + arm] = dict(setup=setup, rows=rows)
    return result


class ScoreChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.items = fixture_inputs()
        cls.runs = ledgers(cls.items)
        cls.refs = dict(
            masts=cls.items["masts"],
            locations=cls.items["locations"],
            hashes={},
            fields=cls.items["forcing"]["episodes"],
        )

    def setUp(self):
        pin = patch.object(sc, "SOFTWARE", sc.digest(SOFTWARE))
        pin.start()
        self.addCleanup(pin.stop)

    def rejected(self, changes):
        # Give each mutation its own ledger. Other runs remain untouched.
        for change in changes:
            altered = deepcopy(self.runs["first-active"])
            change(altered)
            with self.assertRaises((ValueError, KeyError)):
                sc.validate({**self.runs, "first-active": altered}, self.refs)

    def test_selective_export_refused(self):
        fewer = self.runs.copy()
        del fewer["later-insulated"]
        with self.assertRaises(ValueError):
            sc.validate(fewer, self.refs)
        self.rejected(
            [
                lambda d: d["rows"].pop(),
                lambda d: d["rows"][3].update(utc=d["rows"][4]["utc"]),
                lambda d: d["rows"][6].pop("half"),
                lambda d: d["rows"][18].pop("half"),
                lambda d: d["rows"][4].update(half=d["rows"][6]["half"]),
                lambda d: d["rows"][6]["half"]["budget"].update(steps=180),
                lambda d: d["rows"][0]["stations"].pop(SITES[1]),
                lambda d: d["rows"][0]["parent"].pop(SITES[-1]),
                lambda d: d["rows"][0].update(private_path="fixture/unlisted-file"),
            ]
        )

    def test_geometry_controls_and_pressure(self):
        self.rejected(
            [
                lambda d: d["setup"].update(step_s=10),
                lambda d: d["setup"].update(pressure_corrections=[1, 2]),
                lambda d: d["setup"].update(fields_sha256=sc.digest("different")),
                lambda d: d["setup"]["software"].clear(),
                lambda d: d["setup"]["receptors"][SITES[0]].update(rotation=[0, 1]),
                lambda d: d["setup"]["receptors"][SITES[0]].update(
                    native_cells=[0, 0, 1, 1]
                ),
                lambda d: d["setup"]["receptors"][SITES[0]].update(weights=[0.25] * 4),
                lambda d: d["setup"]["receptors"][SITES[0]].update(x_m=435100),
                lambda d: d["rows"][0]["budget"].update(layer_solver=False),
                lambda d: d["rows"][0]["budget"].update(pressure_iterations=-1),
            ]
        )

    def test_restarts_forcing_and_half_step_identity(self):
        self.rejected(
            [
                lambda d: d["rows"][0]["budget"].update(
                    previous_sha256=sc.digest("fake")
                ),
                lambda d: d["rows"][6]["budget"].update(previous_sha256=None),
                lambda d: d["rows"][6]["half"]["budget"].update(previous_sha256=None),
                lambda d: d["rows"][6]["half"]["budget"].update(
                    forcing_sha256=sc.digest("other")
                ),
                lambda d: d["rows"][6]["half"]["stations"][SITES[0]].update(
                    start_en=[0, 1]
                ),
                lambda d: d["rows"][7]["budget"].update(
                    previous_sha256=d["rows"][6]["half"]["budget"]["state_sha256"]
                ),
                lambda d: d["rows"][0]["budget"].update(state_sha256="../path"),
                lambda d: d["rows"][2]["budget"].update(
                    forcing_sha256=sc.digest("wrong")
                ),
                lambda d: d["rows"][3]["background_end"].update(columns=19),
            ]
        )

    def test_physical_invariants(self):
        self.rejected(
            [
                lambda d: d["rows"][0]["budget"].update(initial_div_s=2.1e-8),
                lambda d: d["rows"][0]["budget"].update(peak_div_s=3e-8),
                lambda d: d["rows"][18]["half"]["budget"].update(
                    relative_thermal_l1=2e-5
                ),
                lambda d: d["rows"][0]["budget"].update(theta_range_K=[210.0, 300.0]),
                lambda d: d["rows"][0]["budget"].update(max_velocity_m_s=65),
                lambda d: d["rows"][0]["budget"].update(max_courant=float("nan")),
                lambda d: d["rows"][0]["budget"]["thermal_terms_K_m3_s"].update(
                    tendency=0.0, flux=0.0
                ),
                lambda d: d["rows"][0]["budget"]["thermal_terms_K_m3_s"].update(
                    exchange=1.0
                ),
                lambda d: d["rows"][0]["endpoint"].update(cell_yxz=[96, 0, 0]),
                lambda d: d["rows"][0]["endpoint"]["profile_10_100_300m"][
                    SITES[-1]
                ].pop(),
                lambda d: d["rows"][0]["stations"][SITES[0]].update(mean_speed=0.1),
                lambda d: d["rows"][0]["parent"][SITES[0]].update(mean_speed=1.1),
            ]
        )
        wrong = deepcopy(self.runs["first-insulated"])
        wrong["rows"][0]["budget"]["thermal_terms_K_m3_s"].update(
            flux=1.0, tendency=1.0
        )
        with self.assertRaises(ValueError):
            sc.validate({**self.runs, "first-insulated": wrong}, self.refs)

    def test_public_weather_receipts_and_controls(self):
        early, later = self.items["atmosphere"], deepcopy(self.items["forcing"])
        sc.controls(self.items)
        self.assertEqual(sc.weather(early, later), later["episodes"])
        later["episodes"]["later"][0]["upper"]["original_sha256"] = sc.digest("other")
        with self.assertRaises(ValueError):
            sc.weather(early, later)
        broken = deepcopy(self.items["balance"])
        broken["budget"]["max_velocity_m_s"] = 1.0
        with self.assertRaises(ValueError):
            sc.controls({**self.items, "balance": broken})

    def test_parent_quadrature_with_reversal(self):
        entry = dict(
            start_en=[1.0, 0.0], end_en=[-1.0, 0.0], mean_en=[0.0, 0.0], mean_speed=0.5
        )
        sc.reading(entry, parent=True)
        with self.assertRaises(ValueError):
            sc.reading(dict(entry, mean_speed=0.0), parent=True)

    def test_synthetic_native_byte_replay(self):
        def manifest(key, step, corrections, book):
            return dict(
                episode=key,
                step_s=step,
                pressure_corrections=list(corrections),
                software=SOFTWARE.copy(),
                fields_sha256=sc.digest(list(book.values())),
            )

        fake = SimpleNamespace(
            native=lambda *a: SimpleNamespace(size=sc.CELLS),
            relaxation=lambda g: (b"ef", b"ix"),
            sensors=lambda g: ({}, b"pr", geometry(self.items)),
            manifest=manifest,
            read_parent=lambda t, c, r: sc.ev.utc(t).encode(),
            remap=lambda g, fields: (fields, None, environment()),
            wrf=lambda *a: None,
            parent=lambda *a: {code: sample() for code in SITES},
        )
        flow = SimpleNamespace(binary=lambda b: b, weather=lambda f, n: f)
        opts = SimpleNamespace(
            project=None,
            reference=None,
            study=None,
            later=None,
            regional=None,
            progress=Path("synthetic"),
        )
        # No solver, filesystem, native arrays or real weather are used.
        with (
            patch.dict("sys.modules", {"evolve_cases": fake, "flow": flow}),
            patch.object(sc, "final_state") as check,
            redirect_stdout(StringIO()),
        ):
            sc.verify_native(opts, self.runs, self.refs)
            self.assertEqual(check.call_count, 9)
            flow.weather = lambda f, n: b"corrupt"
            with self.assertRaises(ValueError):
                sc.verify_native(opts, self.runs, self.refs)

    def test_checkpoint_identity(self):
        g = SimpleNamespace(size=4, nfaces=5)
        body = b"\x00" * (8 * (5 * g.size + g.nfaces))
        sig = sha256(body).hexdigest()
        with TemporaryDirectory(dir=sc.HERE, prefix=".synthetic-") as root:
            folder = Path(root)
            path = folder / (sig + ".checkpoint")
            with self.assertRaises(ValueError):
                sc.checkpoint_bytes(folder, g, sig)
            path.write_bytes(body)
            self.assertEqual(sc.checkpoint_bytes(folder, g, sig), body)
            for wrong in (body[:-1], b"X" + body[1:]):
                path.write_bytes(wrong)
                with self.assertRaises(ValueError):
                    sc.checkpoint_bytes(folder, g, sig)

    def test_complete_locked_export_and_public_replay(self):
        import fcntl

        with TemporaryDirectory(dir=sc.HERE, prefix=".synthetic-") as root:
            root = Path(root)
            here = root / "Nested/Cooling"
            data = here / "data"
            progress = root / "progress"
            data.mkdir(parents=True)
            pins = {}
            for stem, item in self.items.items():
                target = root / "Continuous/data" if stem == "atmosphere" else data
                target.mkdir(parents=True, exist_ok=True)
                payload = sc.encode(item)
                (target / (stem + ".json")).write_bytes(payload)
                if stem in sc.PINS:
                    pins[stem] = sha256(payload).hexdigest()
            for name, run in self.runs.items():
                folder = progress / name
                folder.mkdir(parents=True)
                (folder / "lock").touch()
                (folder / "summary.json").write_bytes(sc.encode(run))
            with (
                patch.object(sc, "HERE", here),
                patch.object(sc, "DATA", data),
                patch.object(sc, "PINS", pins),
                patch.object(sc, "verify_native") as check,
            ):
                opts = SimpleNamespace(progress=progress, write=True)
                with (progress / "first-active/lock").open("a") as busy:
                    fcntl.flock(busy, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    with self.assertRaises(BlockingIOError):
                        sc.export(opts)
                    check.assert_not_called()
                check.side_effect = ValueError("Synthetic native mismatch")
                with self.assertRaises(ValueError):
                    sc.export(opts)
                self.assertFalse((data / "runs").exists())
                self.assertFalse((data / "evaluation.json").exists())
                check.side_effect = None
                sc.export(opts)
                report = sc.replay()
                self.assertEqual(len(list((data / "runs").glob("*.json"))), 9)
                self.assertNotIn(str(root).encode(), sc.encode(report))
                self.assertEqual(len(report["provenance"]["runs_sha256"]), 9)
                for key in sc.KEYS:
                    for arm in sc.ARMS:
                        self.assertEqual(
                            len(report["numerics"][key][arm]["refinements"]), 2
                        )
                    result = report["episodes"][key]["stations"]["1043"]["all"]
                    self.assertEqual(result["with_speed"], 72 if key == "later" else 24)
                    self.assertEqual(result["scores"]["active"]["nmae"], 0.0)
                sc.save_release(self.runs, report)
                ledger = data / "runs/first-active.json"
                raw = ledger.read_bytes()
                amended = deepcopy(self.runs["first-active"])
                amended["rows"][6]["stations"]["1043"]["mean_speed"] = 1.01
                ledger.write_bytes(sc.encode(amended))
                with patch.object(sc.ev, "evaluate") as score:
                    with self.assertRaisesRegex(ValueError, "identity mismatch"):
                        sc.replay()
                    score.assert_not_called()
                ledger.write_bytes(raw)
                result = data / "evaluation.json"
                altered = deepcopy(report)
                altered["episodes"]["later"]["stations"]["1043"]["all"][
                    "with_speed"
                ] -= 1
                result.write_bytes(sc.encode(altered))
                with self.assertRaises(ValueError):
                    sc.replay()
                with self.assertRaises(ValueError):
                    sc.save_release(self.runs, report)
                self.assertEqual(result.read_bytes(), sc.encode(altered))
                (data / "runs/first-active.json").write_bytes(
                    b'{"rows":[],"rows":[]}\n'
                )
                with self.assertRaises(ValueError):
                    sc.ledger_set(data / "runs")


if __name__ == "__main__":
    unittest.main()
