"""Exact manufactured controls on the identical 119808-cell terrain."""

import argparse
from pathlib import Path
import numpy as np
from episodes import DATA, require, save, read
from grid import native
from flow import advance


def test(g, work, arm, kind):
    dt = 20
    count = 3
    k = 0.1 if kind == "rest" else 0
    z = np.zeros(g.size)
    u = np.zeros((g.size, 3))
    rate = z + 1.0 / 400
    target = z + 1.75
    drag = z
    src = z.copy()
    floor = g.ids[..., 0].ravel()
    picks = g.ids[1:12, 1, 0]
    if kind == "uniform":
        src += 0.003
    elif kind != "rest":
        src[floor] = (-1 if kind == "loss" else 1) * 0.0007
    snap = (u, target, target, z + k, src)
    result, trace, end = advance(
        work, g.mesh, rate, drag, picks, g.nfaces, snap, snap, arm, dt, dt * count
    )
    actual = np.frombuffer(end, "<f8")
    n = g.size
    require(len(actual) == 5 * n + g.nfaces, "State")
    expected = target.copy()
    for i in range(count):
        expected = (
            expected + dt * (target * rate + (0 if arm == "insulated" else src))
        ) / (1 + dt * rate)
        np.testing.assert_allclose(
            trace[i + 1, :, 3], expected[picks], rtol=0, atol=1e-10
        )
    diff = float(abs(actual[3 * n : 4 * n] - expected).max())
    require(
        diff < 1e-10
        and result["max_velocity_m_s"] < 1e-11
        and result["peak_div_s"] < 1e-10,
        "Analytic heat or rest",
    )
    require(result["abs_thermal_residual_K_m3_s"] < 0.02, "Global energy residual")
    print(
        kind,
        arm,
        "error K",
        diff,
        "closure",
        result["abs_thermal_residual_K_m3_s"],
        flush=True,
    )
    return dict(max_abs_K=diff, **result)


def controls(a):
    g = native(a.project, a.reference, a.study)
    cases = [
        ("active", "rest"),
        ("passive", "uniform"),
        ("passive", "gain"),
        ("passive", "loss"),
        ("insulated", "loss"),
    ]
    return {f"{arm}-{kind}": test(g, a.work, arm, kind) for arm, kind in cases}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("project", "reference", "study", "work"):
        p.add_argument(n, type=Path)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    record = controls(a)
    out = DATA / "controls.json"
    if a.write:
        save(out, record)
    if out.exists():
        prev = read(out)
        require(set(prev) == set(record), "Missing control")
        for k, r in record.items():
            require(
                r["forcing_sha256"] == prev[k]["forcing_sha256"],
                "Different control inputs",
            )
