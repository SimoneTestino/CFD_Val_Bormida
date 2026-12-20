"""Advected thermal front, manufactured bounds and an independent projection check."""

from argparse import ArgumentParser
from pathlib import Path
import numpy as np
from episodes import DATA, names, utc, require, save
from flow import advance
from grid import native, relaxation
from forcing import archived, read_parent, remap


def check(g, a):
    rate, drag = relaxation(g)
    picks = g.ids[::16, ::16, 0].ravel()
    t0, t1 = names("first")[:2]
    records = archived("first")
    start, nxt = [
        remap(g, read_parent(t, a.cache, records[utc(t)]))[0] for t in (t0, t1)
    ]
    dt, steps = 20, 6
    end = tuple(
        v + (w - v) * (dt * steps / 3600) for v, w in zip(start, nxt, strict=True)
    )

    def solve(x, y, arm, step, seconds, modes=True, corrections=(2, 1), state=None):
        return advance(
            a.work,
            g.mesh,
            rate,
            drag,
            picks,
            g.nfaces,
            x,
            y,
            arm,
            step,
            seconds,
            state,
            corrections,
            modes,
        )

    def state(s):
        return np.frombuffer(s, dtype="<f8")

    n = g.size
    out = {}
    lo, hi = 1.0, 7.0
    # Deliberately put a cold boundary target alongside a warmer interior.
    # Upwind transport without diffusion must preserve the initial bounds.
    front = np.full(g.ids.shape, lo)
    front[2:-2, 2:-2, :] = hi
    zero = np.zeros(n)
    snap = (start[0], g.pack(front), zero, zero, zero)
    ctrl = (start[0], np.full(n, lo), zero, zero, zero)
    for k, (b, c) in enumerate(((ctrl, ctrl), (snap, ctrl))):
        result, _, raw = solve(b, c, "passive", dt, 600)
        T = state(raw)[3 * n : 4 * n]
        out["front" if k else "uniform"] = dict(
            **result, min_K=float(T.min()), max_K=float(T.max())
        )
        require(
            lo - 1e-5 < T.min() <= T.max() < (hi if k else lo) + 1e-5,
            "Bounded transport",
        )
        require(result["peak_div_s"] < 2e-8, "Continuity")
        print("Front" if k else "Uniform", float(T.min()), float(T.max()), flush=True)
    ref, trace, binary = solve(start, end, "active", dt, dt * steps, False)
    alt, other, revised = solve(start, end, "active", dt, dt * steps)
    diff = np.abs(state(revised) - state(binary))
    du = float(np.max(diff[: 3 * n]))
    dT = float(np.max(diff[3 * n : 4 * n]))
    phi = float(np.max(diff[5 * n :]))
    dprobe = float(np.max(abs(trace - other)))
    # Ignore p itself because the two independent solvers use different additive constants.
    out["pressure"] = dict(
        max_U_m_s=du,
        max_theta_K=dT,
        max_flux_m3_s=phi,
        max_sensor_difference=dprobe,
        gamg=ref,
        preconditioned=alt,
    )
    print("GAMG vs projected", du, dT, phi, dprobe, flush=True)
    require(du < 2e-5 and dT < 1e-5 and phi < 0.2, "Inconsistent solvers")
    mid = tuple((v + w) / 2 for v, w in zip(start, end, strict=True))
    _, _, s = solve(start, mid, "active", dt, dt * steps // 2)
    _, _, r = solve(mid, end, "active", dt, dt * steps // 2, state=s)
    difference = float(np.max(np.abs(state(r)[: 4 * n] - state(revised)[: 4 * n])))
    print("Restart", difference, flush=True)
    require(difference < 1e-6, "Interrupted integration")
    out["restart"] = dict(max_difference=difference)
    return out


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for n in ("project", "reference", "study", "work", "cache"):
        p.add_argument(n, type=Path)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    output = check(native(a.project, a.reference, a.study), a)
    if a.write:
        save(DATA / "flow-controls.json", output)
