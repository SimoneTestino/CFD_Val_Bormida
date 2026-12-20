"""Validate all nine completed runs and reproduce the locked station analysis.

No arguments: audit the public JSON release and reproduce every score.
Source mode: pass --progress, --project, --reference, --study, --regional and
--later. Add --write to create the release after all checks. See SCORING.md.
"""

from __future__ import annotations

from argparse import ArgumentParser
from contextlib import ExitStack
from datetime import datetime
from hashlib import sha256
import json
import math
from pathlib import Path
import re
from tempfile import NamedTemporaryFile

import evaluation as ev

HERE = Path(__file__).resolve().parents[1]
DATA = HERE / "data"
ARMS = ("active", "passive", "insulated")
SITES = {"ME00338", "ME00200", "1043", "PIE-004201900"}
KEYS = ("first", "second", "later")
PAIRS = [(key, arm) for key in KEYS for arm in ARMS]
NAMES = {f"{key}-{arm}" for key, arm in PAIRS}
HALF = (6, 18)
CELLS = 96 * 96 * 13
AREA = 24_000**2
CROP = [76, 106, 212, 244]
PORTAL = "https://data.meteo.uniparthenope.it/files/wrf5/d02/history/"
# Pre-comparison identities. Never fit a new roster, solver or screen at export.
SOFTWARE = "1f660e0cf1e1613b82d332904acf376444795b80deb10eba0dc3980a594efe59"
EVALUATOR = "436fb458431e52568be7c03e0b25b989f2c78d4dab756c43ddd39c0f45b4d096"
PINS = {
    "masts": "3dc42c03d8429a2a962552cb357e20033bb7a0e63c219683b564ece9319b450d",
    "locations": "44bac56069c74cc8f7c3d8b064881bd6c31f710a2961626d738b544166da3a2c",
    "controls": "b6d5a19298c54fe0e915b338dc4f2c6ca8ed07900cbc34c8b5aeba54ee91e31c",
    "balance": "5befc3c39bc9c1f60ea7b0f67143d5b3f12d42c2776f23784d4c342c536c70e0",
    "flow-controls": "25a874de52fead28b765f4ed9db9de90b66e0443b398991da826f9fa055b132c",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def expect(row, keys, label):
    require(
        type(row) is dict and row.keys() == set(keys), "Unexpected " + label + " schema"
    )


def unique(items):
    result = dict(items)
    require(len(items) == len(result), "Duplicate JSON field")
    return result


def encode(obj):
    return (
        json.dumps(
            obj,
            sort_keys=True,
            ensure_ascii=False,
            allow_nan=False,
            separators=(",", ":"),
        )
        + "\n"
    ).encode()


def digest(obj):
    # This is the representation used by evolve_cases.manifest.
    return sha256(json.dumps(obj, sort_keys=True, allow_nan=False).encode()).hexdigest()


def read(path, canonical=False):
    data = path.read_bytes()
    item = json.loads(data, object_pairs_hook=unique)
    normalized = encode(item)
    require(not canonical or data == normalized, "Noncanonical or altered ledger")
    return item, sha256(data).hexdigest()


def token(value):
    require(
        isinstance(value, str) and re.fullmatch("[0-9a-f]{64}", value),
        "Invalid SHA-256",
    )
    return value


def scalar(x):
    require(type(x) in (float, int) and math.isfinite(x), "Expected a finite number")
    return x


def vector(v, length=2):
    require(type(v) is list and len(v) == length, "Incorrect vector length")
    return [scalar(x) for x in v]


def close(x, y, tol=2e-10):
    require(math.isclose(x, y, rel_tol=0, abs_tol=tol), "Inconsistent physical values")


def coordinates(a, b):
    for x, y in zip(a, b, strict=True):
        close(x, y)


def dates(key):
    day, hour, n = ev.WINDOWS[key]
    start = datetime(2026, 12, day, hour)
    return [start + i * ev.HOUR for i in range(n + 1)]


def weather(early, later):
    require(
        early["crop_native_ij_exclusive"] == later["crop_native_ij_exclusive"] == CROP,
        "Unexpected WRF crop",
    )
    require(
        [r["low"]["utc"] for r in early["hours"]]
        == [ev.utc(datetime(2026, 12, 3) + i * ev.HOUR) for i in range(145)],
        "Continuous WRF calendar",
    )
    old = {r["low"]["utc"]: r for r in early["hours"]}
    book = later["episodes"]
    require(set(book) in ({"later"}, set(KEYS)), "Unexpected weather episodes")
    records = {}
    for key in KEYS:
        stamps = dates(key)
        rows = book[key] if key == "later" else [old[ev.utc(t)] for t in stamps]
        if key in book:
            require(book[key] == rows, "Different archived WRF episode")
        require(len(rows) == len(stamps), "Missing weather endpoint")
        for t, record in zip(stamps, rows, strict=True):
            expect(record, ("low", "upper"), "weather")
            low, high = record["low"], record["upper"]
            require(
                low["utc"] == high["utc"] == ev.utc(t)
                and low["file"] == t.strftime("%d-%H.npz")
                and low["url"]
                == PORTAL + t.strftime("%Y/%m/%d/wrf5_d02_%Y%m%dZ%H00.nc")
                and datetime.strptime(low["init"], "%Y-%m-%d_%H:%M:%S") <= t
                and low["bytes"] > 0
                and low["etag"],
                "WRF source or chronology",
            )
            require(
                token(low["arrays_sha256"]) == high["original_sha256"]
                and token(high["arrays_sha256"])
                and high["pbl"] == 1
                and high["nlev"] > 0
                and high["min_upper_m"] >= 9200,
                "WRF profile provenance",
            )
        records[key] = rows
    return records


def controls(items):
    # These are manufactured checks. Production weather limits need not apply to rest tests.
    rest = items["controls"]
    expect(
        rest,
        (
            "active-rest",
            "passive-uniform",
            "passive-gain",
            "passive-loss",
            "insulated-loss",
        ),
        "heat controls",
    )
    for r in rest.values():
        require(
            r["steps"] == 3
            and r["max_abs_K"] < 1e-10
            and r["max_velocity_m_s"] < 1e-11
            and r["peak_div_s"] < 1e-10
            and r["abs_thermal_residual_K_m3_s"] < 0.02,
            "Failed rest or analytic heat control",
        )
    require(
        rest["passive-loss"]["forcing_sha256"]
        == rest["insulated-loss"]["forcing_sha256"],
        "Unmatched cooling control",
    )
    balance = items["balance"]
    require(
        balance["step_s"] * balance["budget"]["steps"] == 400
        and balance["budget"]["max_velocity_m_s"] < 3e-6
        and len(balance["peak_abs_w_m_s_by_layer"]) == 13,
        "Failed hydrostatic control",
    )
    tests = items["flow-controls"]
    for key, hi in (("uniform", 1), ("front", 7)):
        v = tests[key]
        require(
            1 - 1e-5 < v["min_K"] <= v["max_K"] < hi + 1e-5 and v["peak_div_s"] < 2e-8,
            "Failed advection control",
        )
    p = tests["pressure"]
    require(
        p["gamg"]["forcing_sha256"] == p["preconditioned"]["forcing_sha256"]
        and p["max_U_m_s"] < 2e-5
        and p["max_theta_K"] < 1e-5
        and p["max_flux_m3_s"] < 0.2
        and tests["restart"]["max_difference"] < 1e-6,
        "Failed pressure or restart control",
    )


def inputs():
    require(
        sha256(Path(ev.__file__).read_bytes()).hexdigest() == EVALUATOR,
        "Evaluation code changed",
    )
    items, hashes = {}, {}
    for stem in (*PINS, "forcing", "atmosphere"):
        if stem == "atmosphere":
            root = HERE.parent.parent
            path = next(
                root / k / "data/atmosphere.json"
                for k in ("Continuous", "continuous")
                if (root / k / "data/atmosphere.json").is_file()
            )
        else:
            path = DATA / (stem + ".json")
        items[stem], hashes[stem] = read(path)
        require(
            stem not in PINS or hashes[stem] == PINS[stem],
            "Changed frozen input " + stem,
        )
    controls(items)
    masts, locations = items["masts"], items["locations"]
    expect(locations, SITES, "registered sites")
    expect(masts["stations"], SITES - {"PIE-004201900"}, "hourly sites")
    expect(masts["point_stations"], {"PIE-004201900"}, "point sites")
    for code, site in {**masts["stations"], **masts["point_stations"]}.items():
        require(
            all(site[k] == v for k, v in locations[code].items())
            and site["edge_m"] > 3000,
            "Changed station or location",
        )
    return dict(
        masts=masts,
        locations=locations,
        hashes=hashes,
        fields=weather(items["atmosphere"], items["forcing"]),
    )


def receptors(sites, refs):
    expect(sites, SITES, "receptors")
    registered = {**refs["masts"]["stations"], **refs["masts"]["point_stations"]}
    occupied = set()
    for code, r in sites.items():
        fixed = refs["locations"][code]
        expect(
            r,
            (
                *fixed,
                "grid_height_m",
                "grid_ground_m",
                "native_cells",
                "weights",
                "rotation",
            ),
            "receptor",
        )
        require(all(r[k] == v for k, v in fixed.items()), "Receptor moved")
        require(
            0 < scalar(r["grid_height_m"]) < 4000
            and 0 <= scalar(r["grid_ground_m"]) < 4000,
            "Sample elevation",
        )
        cells = r["native_cells"]
        require(
            type(cells) is list
            and len(cells) == len(set(cells)) == 4
            and all(type(i) is int and 0 <= i < CELLS for i in cells)
            and not occupied.intersection(cells),
            "Invalid station stencil",
        )
        occupied.update(cells)
        dx = ((r["x_m"] - 431125) / 250) % 1
        dy = ((r["y_m"] - 4904125) / 250) % 1
        w = vector(r["weights"], 4)
        coordinates(w, [(1 - dx) * (1 - dy), dx * (1 - dy), (1 - dx) * dy, dx * dy])
        angle = math.radians(registered[code]["grid_convergence_deg"])
        coordinates(vector(r["rotation"]), [math.cos(angle), math.sin(angle)])


def background(env):
    expect(
        env,
        (
            "columns",
            "bottom_u10_max_difference_m_s",
            "mean_kinematic_heat_K_m_s",
            "lowest_theta_K",
            "lowest_diffusion_m2_s",
        ),
        "remapped background",
    )
    for v in env.values():
        scalar(v)
    require(
        0 < env["columns"] <= 32 * 30
        and env["lowest_diffusion_m2_s"] > 0
        and env["bottom_u10_max_difference_m_s"] >= 0,
        "Background support",
    )


def budget(b, step, previous, heat, insulated):
    expect(
        b,
        (
            "steps",
            "initial_div_s",
            "max_courant",
            "max_velocity_m_s",
            "max_edge_correction_m_s",
            "theta_range_K",
            "peak_div_s",
            "mean_div_s",
            "thermal_terms_K_m3_s",
            "abs_thermal_residual_K_m3_s",
            "relative_thermal_l1",
            "layer_solver",
            "pressure_iterations",
            "state_sha256",
            "previous_sha256",
            "forcing_sha256",
        ),
        "budget",
    )
    token(b["forcing_sha256"])
    require(
        token(b["state_sha256"]) != previous and b["previous_sha256"] == previous,
        "Broken checkpoint chain",
    )
    n = 3600 // step
    require(
        b["steps"] == n
        and b["layer_solver"] is True
        and type(b["pressure_iterations"]) is int
        and 0
        <= b["pressure_iterations"]
        <= 120 * (2 * n + (17 if previous is None else 0)),
        "Time step or pressure iteration count",
    )
    for k in (
        "initial_div_s",
        "peak_div_s",
        "mean_div_s",
        "max_courant",
        "max_velocity_m_s",
        "max_edge_correction_m_s",
        "abs_thermal_residual_K_m3_s",
        "relative_thermal_l1",
    ):
        require(scalar(b[k]) >= 0, "Negative numerical bound")
    lo, hi = vector(b["theta_range_K"])
    require(
        b["initial_div_s"] <= 2e-8
        and b["mean_div_s"] <= b["peak_div_s"] <= 2e-8
        and b["relative_thermal_l1"] < 2e-5
        and b["max_velocity_m_s"] < 65
        and 210 < lo <= hi < 360,
        "Failed production safeguard",
    )
    terms = b["thermal_terms_K_m3_s"]
    expect(terms, ("tendency", "exterior", "exchange", "flux"), "thermal terms")
    scale = math.fsum(abs(scalar(v)) for v in terms.values())
    residual = abs(
        terms["tendency"] + terms["exterior"] - terms["exchange"] - terms["flux"]
    )
    require(
        residual <= b["abs_thermal_residual_K_m3_s"] + 1e-11 * max(1, scale),
        "Thermal identity",
    )
    if insulated:
        require(terms["flux"] == 0, "Heat input in insulated arm")
    else:
        close(
            terms["flux"],
            AREA * math.fsum(heat) / 2,
            1e-5 + 1e-10 * AREA * max(map(abs, heat)),
        )


def reading(row, previous=None, parent=False):
    keys = ("mean_speed", "mean_en", "start_en", "end_en")
    expect(row, keys if parent else (*keys, "theta_K"), "sample")
    a, b = vector(row["start_en"]), vector(row["end_en"])
    mean = vector(row["mean_en"])
    speed = scalar(row["mean_speed"])
    require(speed >= 0 and math.hypot(*mean) <= speed + 1e-8, "Inconsistent mean speed")
    if previous is not None:
        coordinates(a, previous["end_en"])
    if parent:
        coordinates(mean, [(x + y) * 0.5 for x, y in zip(a, b)])
        # Independent one-second trapezoidal rule, without NumPy.
        if a == b:
            estimate = math.hypot(*a)
        else:
            e, n = a
            de, dn = (b[0] - e) / 3600, (b[1] - n) / 3600
            centre = math.fsum(
                math.hypot(e + i * de, n + i * dn) for i in range(1, 3600)
            )
            estimate = (centre + 0.5 * (math.hypot(*a) + math.hypot(*b))) / 3600
        close(speed, estimate)
    else:
        require(210 < scalar(row["theta_K"]) < 360, "Sample temperature")


def solution(row, step, previous, heat, insulated):
    b = row["budget"]
    budget(
        b,
        step,
        previous["budget"]["state_sha256"] if previous else None,
        heat,
        insulated,
    )
    endpoint = row["endpoint"]
    expect(
        endpoint,
        (
            "max_abs_w_m_s",
            "cell_yxz",
            "interior_max_abs_w_m_s",
            "interior_p99_abs_w_m_s",
            "profile_10_100_300m",
        ),
        "endpoint",
    )
    cell = endpoint["cell_yxz"]
    require(
        type(cell) is list
        and len(cell) == 3
        and all(type(i) is int and 0 <= i < n for i, n in zip(cell, (96, 96, 13))),
        "Peak cell address",
    )
    peak = scalar(endpoint["max_abs_w_m_s"])
    require(
        0
        <= scalar(endpoint["interior_p99_abs_w_m_s"])
        <= scalar(endpoint["interior_max_abs_w_m_s"])
        <= peak
        <= b["max_velocity_m_s"] + 1e-8,
        "Vertical velocity bounds",
    )
    profile = endpoint["profile_10_100_300m"]
    expect(profile, SITES, "sounding sites")
    expect(row["stations"], SITES, "model sites")
    for code, station in row["stations"].items():
        reading(station, previous["stations"][code] if previous else None)
        require(
            math.hypot(*station["end_en"]) <= b["max_velocity_m_s"] + 1e-8,
            "Surface speed bound",
        )
        require(
            type(profile[code]) is list and len(profile[code]) == 3, "Missing height"
        )
        for value in profile[code]:
            u, v, w, theta, k = vector(value, 5)
            require(
                k > 0
                and abs(w) <= peak + 1e-8
                and math.hypot(u, v, w) <= b["max_velocity_m_s"] + 1e-8
                and b["theta_range_K"][0] - 1e-8
                <= theta
                <= b["theta_range_K"][1] + 1e-8,
                "Sounding outside recorded bounds",
            )


def milestones(row):
    """The prescribed diffusivity and input bytes are identical across interventions."""
    profiles = row["endpoint"]["profile_10_100_300m"]
    return (
        row["budget"]["forcing_sha256"],
        {k: [v[4] for v in levels] for k, levels in profiles.items()},
    )


def refinement(row):
    finer = row["half"]

    def delta(code):
        a, b = row["stations"][code], finer["stations"][code]
        return dict(
            speed_change_m_s=b["mean_speed"] - a["mean_speed"],
            mean_vector_distance_m_s=math.dist(a["mean_en"], b["mean_en"]),
            end_vector_distance_m_s=math.dist(a["end_en"], b["end_en"]),
            theta_change_K=b["theta_K"] - a["theta_K"],
        )

    return dict(
        utc=row["utc"],
        stations={code: delta(code) for code in sorted(SITES)},
        peak_div_s=finer["budget"]["peak_div_s"],
        max_courant=finer["budget"]["max_courant"],
        relative_thermal_l1=finer["budget"]["relative_thermal_l1"],
    )


def validate_run(key, arm, ledger, refs, reference, fixed_sites):
    expect(ledger, ("setup", "rows"), "ledger")
    setup = ledger["setup"]
    expect(
        setup,
        (
            "episode",
            "arm",
            "step_s",
            "pressure_corrections",
            "fields_sha256",
            "software",
            "receptors",
        ),
        "setup",
    )
    require(
        setup["episode"] == key
        and setup["arm"] == arm
        and setup["step_s"] == 20
        and setup["pressure_corrections"] == [2, 1],
        "Different production configuration",
    )
    require(
        digest(setup["software"]) == SOFTWARE
        and setup["fields_sha256"] == digest(refs["fields"][key]),
        "Different software or weather archive",
    )
    receptors(setup["receptors"], refs)
    require(setup["receptors"] == fixed_sites, "Different station geometry across runs")
    rows = ledger["rows"]
    stamps = dates(key)[:-1]
    require(type(rows) is list and len(rows) == len(stamps), "Incomplete episode")
    previous = None
    basic = ("budget", "stations", "endpoint")
    common = ("parent", "background_start", "background_end")
    for i, (row, t) in enumerate(zip(rows, stamps, strict=True)):
        required = (*basic, *common, "utc")
        expect(
            row, (*required, "half") if i in HALF else required, "hour or refinement"
        )
        require(row["utc"] == ev.utc(t), "Unexpected or repeated UTC hour")
        start, end = row["background_start"], row["background_end"]
        background(start)
        background(end)
        require(
            previous is None or start == previous["background_end"],
            "Background discontinuity",
        )
        heat = [env["mean_kinematic_heat_K_m_s"] for env in (start, end)]
        solution(row, 20, previous, heat, arm == "insulated")
        expect(row["parent"], SITES, "parent sites")
        if reference is None:
            for code, r in row["parent"].items():
                reading(r, previous["parent"][code] if previous else None, parent=True)
        else:
            base = reference[i]
            require(
                all(row[k] == base[k] for k in common)
                and milestones(row) == milestones(base),
                "Inconsistent parent, forcing, background or diffusivity",
            )
            if i == 0:
                for code, s in row["stations"].items():
                    coordinates(s["start_en"], base["stations"][code]["start_en"])
        if i in HALF:
            finer = row["half"]
            expect(finer, basic, "refinement")
            solution(finer, 10, previous, heat, arm == "insulated")
            require(
                milestones(finer) == milestones(row), "Different refinement forcing"
            )
            for code, station in finer["stations"].items():
                coordinates(station["start_en"], row["stations"][code]["start_en"])
        previous = row
    budgets = [r["budget"] for r in rows]
    extrema = {
        k: max(b[k] for b in budgets)
        for k in (
            "initial_div_s",
            "peak_div_s",
            "mean_div_s",
            "max_courant",
            "max_velocity_m_s",
            "max_edge_correction_m_s",
            "abs_thermal_residual_K_m3_s",
            "relative_thermal_l1",
        )
    }
    return dict(
        hours=len(rows),
        step_s=20,
        half_step_s=10,
        **extrema,
        theta_range_K=[
            min(b["theta_range_K"][0] for b in budgets),
            max(b["theta_range_K"][1] for b in budgets),
        ],
        thermal_integrals_K_m3={
            k: 3600 * math.fsum(b["thermal_terms_K_m3_s"][k] for b in budgets)
            for k in ("tendency", "exterior", "exchange", "flux")
        },
        refinements=[refinement(rows[i]) for i in HALF],
    )


def validate(ledgers, refs):
    expect(ledgers, NAMES, "complete nine-run set")
    fixed_sites = ledgers["first-active"]["setup"]["receptors"]
    diagnostics = {k: {} for k in KEYS}
    seen_states = set()
    for key, arm in PAIRS:
        record = ledgers[f"{key}-{arm}"]
        ref = None if arm == "active" else ledgers[key + "-active"]["rows"]
        diagnostics[key][arm] = validate_run(key, arm, record, refs, ref, fixed_sites)
        for row in record["rows"]:
            for solution_ in [row] + ([row["half"]] if "half" in row else []):
                state = solution_["budget"]["state_sha256"]
                require(state not in seen_states, "Repeated solution state")
                seen_states.add(state)
    return diagnostics


def provenance(ledgers, refs):
    return dict(
        inputs_sha256=refs["hashes"],
        solver_sources_digest=SOFTWARE,
        evaluation_py_sha256=EVALUATOR,
        runs_sha256={
            k + ".json": sha256(encode(r)).hexdigest() for k, r in ledgers.items()
        },
    )


def score(ledgers, refs, diagnostics):
    results = {}
    for key in KEYS:
        runs = {
            arm: [
                dict(utc=r["utc"], stations=r["stations"])
                for r in ledgers[key + "-" + arm]["rows"]
            ]
            for arm in ARMS
        }
        runs["parent"] = [
            dict(utc=r["utc"], stations=r["parent"])
            for r in ledgers[key + "-active"]["rows"]
        ]
        results[key] = ev.evaluate(refs["masts"], key, runs)
    return dict(
        episodes=results, numerics=diagnostics, provenance=provenance(ledgers, refs)
    )


def ledger_set(folder, source=False):
    expected = NAMES if source else {k + ".json" for k in NAMES}
    found = (
        {p.parent.name for p in folder.glob("*/summary.json")}
        if source
        else {p.name for p in folder.glob("*.json")}
    )
    require(found == expected, "Incomplete or unexpected run set")

    def load(name):
        p = folder / name / "summary.json" if source else folder / (name + ".json")
        require(
            p.is_file() and not p.is_symlink() and not p.parent.is_symlink(),
            "Missing or linked run",
        )
        return read(p, canonical=True)[0]

    return {f"{k}-{a}": load(f"{k}-{a}") for k, a in PAIRS}


def replay():
    refs = inputs()
    ledgers = ledger_set(DATA / "runs")
    recorded, _ = read(DATA / "evaluation.json", canonical=True)
    require(
        recorded["provenance"] == provenance(ledgers, refs), "Release identity mismatch"
    )
    actual = score(ledgers, refs, validate(ledgers, refs))
    compare_tree(actual, recorded)
    return actual


def compare_tree(actual, recorded):
    """Allow only round-off in real-valued diagnostics across Python platforms."""
    require(type(actual) is type(recorded), "Result type changed")
    if isinstance(actual, dict):
        expect(recorded, actual, "reproduction")
        for k in actual:
            compare_tree(actual[k], recorded[k])
    elif isinstance(actual, list):
        require(len(actual) == len(recorded), "Result length changed")
        for x, y in zip(actual, recorded):
            compare_tree(x, y)
    elif isinstance(actual, float):
        require(
            math.isclose(actual, recorded, rel_tol=1e-12, abs_tol=1e-12),
            "Diagnostic changed",
        )
    else:
        require(actual == recorded, "Result changed")


def checkpoint_bytes(progress, g, digest_):
    token(digest_)
    checkpoint = progress / (digest_ + ".checkpoint")
    require(
        checkpoint.is_file()
        and not checkpoint.is_symlink()
        and checkpoint.stat().st_size == 8 * (5 * g.size + g.nfaces),
        "Final checkpoint size",
    )
    raw = checkpoint.read_bytes()
    require(sha256(raw).hexdigest() == digest_, "Final state digest")
    return raw


def final_state(progress, g, probes, row, last, driver):
    import numpy as np

    raw = checkpoint_bytes(progress, g, row["budget"]["state_sha256"])
    state = np.frombuffer(raw, dtype="<f8")
    require(np.isfinite(state).all(), "Nonfinite checkpoint")
    compare_tree(driver.structure(g, probes, raw, last), row["endpoint"])
    u = state[: 3 * g.size].reshape(g.size, 3)
    for code, p in probes.items():
        local = p.weights @ u[p.ids]
        uv = complex(local[0], local[1]) / p.rot
        coordinates([uv.real, uv.imag], row["stations"][code]["end_en"])


def verify_native(a, ledgers, refs):
    # Source export alone uses the native grid and archived arrays, never a solver process.
    import evolve_cases as driver
    import flow

    g = driver.native(a.project, a.reference, a.study)
    require(g.size == CELLS, "Different grid")
    rate, drag = driver.relaxation(g)
    probes, ids, receptors_ = driver.sensors(g)
    prefix = sha256()
    for data in (ids, rate, drag):
        prefix.update(flow.binary(data))
    for key in KEYS:
        cache = a.later if key == "later" else a.regional
        book = {r["low"]["utc"]: r for r in refs["fields"][key]}
        manifest = driver.manifest(key, 20, (2, 1), book)
        for arm in ARMS:
            require(
                ledgers[key + "-" + arm]["setup"]
                == dict(manifest, arm=arm, receptors=receptors_),
                "Native geometry, weather or solver mismatch",
            )

        def load(t):
            fields = driver.read_parent(t, cache, book[ev.utc(t)])
            snap, low, env = driver.remap(g, fields)
            return snap, driver.wrf(g, probes, low), env

        stamps = dates(key)
        start, wind, env = load(stamps[0])
        for i, t in enumerate(stamps[1:]):
            end, wind1, env1 = load(t)
            raw = prefix.copy()
            for fields in (start, end):
                raw.update(flow.weather(fields, g.size))
            # validate() already requires identical forcing, WRF and background
            # in all three arms, including the paired refinements.
            row = ledgers[key + "-active"]["rows"][i]
            require(
                raw.hexdigest() == row["budget"]["forcing_sha256"],
                "Native forcing mismatch",
            )
            compare_tree(env, row["background_start"])
            compare_tree(env1, row["background_end"])
            compare_tree(driver.parent(probes, wind, wind1), row["parent"])
            start, wind, env = end, wind1, env1
        for arm in ARMS:
            name = key + "-" + arm
            final_state(
                a.progress / name, g, probes, ledgers[name]["rows"][-1], end, driver
            )
        print(key, "native inputs and final states verified", flush=True)


def save_release(ledgers, report):
    # Commit the evaluation last. Never replace a different run or result.
    folder = DATA / "runs"
    require(not folder.is_symlink(), "Linked release directory")
    folder.mkdir(exist_ok=True)
    require(
        {p.stem for p in folder.glob("*.json")} <= NAMES, "Unexpected release files"
    )
    targets = {
        folder / (name + ".json"): encode(item) for name, item in ledgers.items()
    }
    targets[DATA / "evaluation.json"] = encode(report)
    for path, blob in targets.items():
        require(
            not path.is_symlink() and (not path.exists() or path.read_bytes() == blob),
            "Conflicting release file",
        )
    for path, blob in targets.items():
        if not path.exists():
            with NamedTemporaryFile(dir=path.parent) as tmp:
                tmp.write(blob)
                tmp.flush()
                path.hardlink_to(tmp.name)
        require(path.read_bytes() == blob, "Release readback failed")


def export(a):
    import fcntl

    require(__debug__, "Run source checks with assertions enabled")
    with ExitStack() as locks:
        for name in sorted(NAMES):
            path = a.progress / name / "lock"
            require(path.is_file() and not path.is_symlink(), "Missing process lock")
            lock = locks.enter_context(path.open("rb"))
            fcntl.flock(lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
        ledgers = ledger_set(a.progress, source=True)
        refs = inputs()
        diagnostics = validate(ledgers, refs)
        verify_native(a, ledgers, refs)
        report = score(ledgers, refs, diagnostics)
        if a.write:
            save_release(ledgers, report)
            replay()
        else:
            encode(report)


def main():
    parser = ArgumentParser(description=__doc__)
    source = ("progress", "project", "reference", "study", "regional", "later")
    for name in source:
        parser.add_argument("--" + name, type=Path)
    parser.add_argument(
        "--write",
        action="store_true",
        help="Save an independently checked set of nine runs",
    )
    a = parser.parse_args()
    args = [getattr(a, k) for k in source]
    if any(args) or a.write:
        if not all(args):
            parser.error(
                "Provide all six source paths for export, or none for public replay."
            )
        export(a)
        print(
            "Source checks passed.",
            "Release created or matched and replayed."
            if a.write
            else "No files written.",
        )
    else:
        replay()
        print("Public JSON replay passed.")


if __name__ == "__main__":
    main()
