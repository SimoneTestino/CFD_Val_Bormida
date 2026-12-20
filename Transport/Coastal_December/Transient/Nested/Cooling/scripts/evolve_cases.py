"""Blind, restartable integrations on the 250 m grid with no observed winds."""

from __future__ import annotations

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import fcntl
import json
import shutil
import time

import numpy as np
from episodes import DATA, EPISODES, HERE, names, read, require, save, utc
from forcing import archived, read_parent, remap
from grid import native, receptor, relaxation
from flow import advance, ARMS


def digest(item):
    return sha256(
        json.dumps(item, allow_nan=False, sort_keys=True).encode()
    ).hexdigest()


def manifest(key, step, corrections, rows):
    files = sorted((HERE / "solver").glob("*.*")) + sorted(
        f for f in (HERE / "solver/Make").glob("*") if f.is_file()
    )
    files += [
        HERE / "scripts" / (f + ".py")
        for f in ("grid", "flow", "forcing", "episodes", "evolve_cases")
    ]
    return dict(
        episode=key,
        step_s=step,
        pressure_corrections=list(corrections),
        fields_sha256=digest([rows[utc(t)] for t in names(key)]),
        software={
            str(p.relative_to(HERE)): sha256(p.read_bytes()).hexdigest() for p in files
        },
    )


def sensors(g):
    # Only coordinates and names are used here. No observations enter this process.
    probes = {}
    locations = read(DATA / "locations.json")
    for code, station in sorted(locations.items()):
        q = receptor(g, station)
        i = len(probes) * 4
        q.pixels = slice(i, i + 4)
        q.location = station
        probes[code] = q
    address = np.concatenate([p.ids for p in probes.values()])
    meta = {
        k: dict(
            **v.location,
            grid_height_m=v.z,
            grid_ground_m=v.ground,
            native_cells=v.ids.tolist(),
            weights=v.weights.tolist(),
            rotation=[float(v.rot.real), float(v.rot.imag)],
        )
        for k, v in probes.items()
    }
    return probes, address, meta


def average(a):
    return (a[0] * 0.5 + a[1:-1].sum(axis=0) + a[-1] * 0.5) / (len(a) - 1)


def values(w, theta=None):
    def pair(z):
        return [float(z.real), float(z.imag)]

    out = dict(
        mean_speed=float(average(np.abs(w))),
        mean_en=pair(average(w)),
        start_en=pair(w[0]),
        end_en=pair(w[-1]),
    )
    if theta is not None:
        out["theta_K"] = float(average(theta) + 280)
    return out


def summarise(probes, trace):
    rows = {}
    for code, p in probes.items():
        local = np.einsum("i,tij->tj", p.weights, trace[:, p.pixels, :])
        uv = (local[:, 0] + 1j * local[:, 1]) / p.rot
        rows[code] = values(uv, local[:, 3])
    return rows


def wrf(g, probes, data):
    # U10,V10 here are already in east/north axes, unlike native mesh U.
    d = np.empty(g.size, dtype=complex)
    d[g.ids[..., 0]] = data[..., 0] + 1j * data[..., 1]
    return {k: complex(p.weights @ d[p.ids]) for k, p in probes.items()}


def parent(probes, a, b):
    # Continuous mean of a linearly varying horizontal vector. Use the same
    # one-second quadrature in all branches, including the half-step test.
    f = np.linspace(0, 1, 3601)
    return {k: values(a[k] + (b[k] - a[k]) * f) for k in probes}


def pressure_and_heat(budget):
    require(
        budget["initial_div_s"] <= 2e-8 and budget["peak_div_s"] <= 2e-8,
        "Continuity limit",
    )
    require(budget["relative_thermal_l1"] < 2e-5, "Thermal closure")
    require(
        210 < budget["theta_range_K"][0] <= budget["theta_range_K"][1] < 360,
        "Temperature outside diagnostic bounds",
    )
    require(budget["max_velocity_m_s"] < 65, "Extreme velocity")


def structure(g, probes, state, last):
    """Keep independent checks on the vertical structure and boundary artefacts."""
    data = np.frombuffer(state, dtype="<f8")
    u = data[: 3 * g.size].reshape(g.size, 3)
    theta = data[3 * g.size : 4 * g.size] + 280
    w = u[g.ids, 2]
    block = w[12:-12, 12:-12, :]
    peak = np.unravel_index(abs(w).argmax(), w.shape)
    # Construct only the 9,216 columns addressed by the probes.
    bottom = g.ids[..., 0]
    columns = {int(row[0]): row for row in g.ids.reshape(-1, 13)}
    diagnostics = {}
    for k, p in probes.items():
        ids = np.asarray([columns[int(addr)] for addr in p.ids])
        # Native cell order is independent of grid order.
        xy = [np.unravel_index(np.argmax(bottom == idx), bottom.shape) for idx in p.ids]
        agl = np.array([g.agl[j, i] for j, i in xy])
        require(np.array_equal(ids[:, 0], p.ids), "Incorrect sounding support")
        series = []
        for height in (10, 100, 300):

            def at(x):
                return float(
                    sum(
                        a * np.interp(height, h, x[r])
                        for a, h, r in zip(p.weights, agl, ids, strict=True)
                    )
                )

            uv = complex(at(u[:, 0]), at(u[:, 1])) / p.rot
            series.append(
                [float(uv.real), float(uv.imag), at(u[:, 2]), at(theta), at(last[3])]
            )
        diagnostics[k] = series
    return dict(
        max_abs_w_m_s=float(abs(w[peak])),
        cell_yxz=list(map(int, peak)),
        interior_max_abs_w_m_s=float(abs(block).max()),
        interior_p99_abs_w_m_s=float(np.percentile(abs(block), 99)),
        profile_10_100_300m=diagnostics,
    )


def atomic(folder, s, token):
    tmp = folder / "next.pending"
    path = folder / (token + ".checkpoint")
    tmp.write_bytes(s)
    require(sha256(tmp.read_bytes()).hexdigest() == token, "Checkpoint integrity")
    tmp.replace(path)


def run(a):
    key, arm = a.episode, a.arm
    corrections = (a.correctors, a.passes)
    steps = names(key)
    forcing = archived(key)
    cache = a.later if key == "later" else a.regional
    root = a.work / "progress" / f"{key}-{arm}"
    root.mkdir(exist_ok=True, parents=True)
    stream = (root / "lock").open("a")
    fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
    setup = manifest(key, a.step, corrections, forcing)
    assert a.step >= 2 and a.step % 2 == 0 and 3600 % a.step == 0
    g = native(a.project, a.reference, a.study)
    rate, drag = relaxation(g)
    probes, ids, meta = sensors(g)
    setup.update(arm=arm, receptors=meta)
    ledger = root / "summary.json"
    current = read(ledger) if ledger.exists() else dict(setup=setup, rows=[])
    require(current["setup"] == setup, "Different sources, probes or solver")
    rows = current["rows"]
    state = None
    if rows:
        last = rows[-1]["budget"]["state_sha256"]
        state = (root / (last + ".checkpoint")).read_bytes()
        require(sha256(state).hexdigest() == last, "Altered checkpoint")
    stop = min(a.stop or (len(steps) - 1), len(steps) - 1)
    if len(rows) >= stop:
        print("Already complete", key, arm, len(rows), flush=True)
        return

    def load(t):
        pack, u10, background = remap(g, read_parent(t, cache, forcing[utc(t)]))
        return pack, wrf(g, probes, u10), background

    x, ref, env = load(steps[len(rows)])
    for i in range(len(rows), stop):
        require(shutil.disk_usage(root).free >= a.reserve * 2**20, "Storage reserve")
        tic = time.monotonic()
        y, ref1, env1 = load(steps[i + 1])

        def solve(step):
            budget, trace, binary = advance(
                a.work,
                g.mesh,
                rate,
                drag,
                ids,
                g.nfaces,
                x,
                y,
                arm,
                step,
                3600,
                state,
                corrections,
            )
            pressure_and_heat(budget)
            station = summarise(probes, trace)
            return dict(
                budget=budget,
                stations=station,
                endpoint=structure(g, probes, binary, y),
            ), binary

        result, after = solve(a.step)
        if i in (6, 18):
            # One-hour paired refinements from identical outer fields.
            check, _ = solve(a.step // 2)
            result["half"] = check
        result.update(
            utc=utc(steps[i]),
            background_start=env,
            background_end=env1,
            parent=parent(probes, ref, ref1),
        )
        expected = rows[-1]["budget"]["state_sha256"] if rows else None
        require(
            result["budget"]["previous_sha256"] == expected, "State not carried over"
        )
        if rows:
            for k, station in result["stations"].items():
                np.testing.assert_allclose(
                    station["start_en"],
                    rows[-1]["stations"][k]["end_en"],
                    rtol=0,
                    atol=2e-10,
                )
        rows.append(result)
        token = result["budget"]["state_sha256"]
        atomic(root, after, token)
        save(ledger, current)
        require(current == read(ledger), "Checkpoint readback")
        if expected and expected != token:
            (root / (expected + ".checkpoint")).unlink()
        state = after
        x, ref, env = y, ref1, env1
        b = result["budget"]
        print(
            key,
            arm,
            i + 1,
            rows[-1]["utc"],
            "Co",
            round(b["max_courant"], 3),
            "maxU",
            round(b["max_velocity_m_s"], 2),
            "div",
            f"{b['peak_div_s']:.3g}",
            "heat",
            f"{b['relative_thermal_l1']:.3g}",
            "s",
            round(time.monotonic() - tic, 1),
            flush=True,
        )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for name in ("project", "reference", "study", "work", "regional", "later"):
        p.add_argument(name, type=Path)
    p.add_argument("--episode", choices=EPISODES, required=True)
    p.add_argument("--arm", choices=ARMS, required=True)
    p.add_argument("--step", type=int, required=True)
    p.add_argument("--correctors", type=int, required=True)
    p.add_argument("--passes", type=int, required=True)
    p.add_argument("--stop", type=int)
    p.add_argument(
        "--reserve",
        type=int,
        default=3800,
        help="Minimum free space before a new hour, MiB",
    )
    run(p.parse_args())
