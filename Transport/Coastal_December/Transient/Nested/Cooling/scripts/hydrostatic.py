"""An air column with spatially uniform buoyancy admits a hydrostatic rest state."""

import argparse
from pathlib import Path
import numpy as np
from episodes import DATA, save
from grid import native
from flow import advance


def measure(a):
    g = native(a.project, a.reference, a.study)
    z = np.zeros(g.size)
    db = 2.0
    snap = (np.zeros((g.size, 3)), z + db, z, z, z)
    probes = g.ids[10, 12, :]
    budget, trace, binary = advance(
        a.work,
        g.mesh,
        z,
        z,
        probes,
        g.nfaces,
        snap,
        snap,
        "active",
        a.step,
        a.count * a.step,
        corrections=(2, a.passes),
    )
    fields = np.frombuffer(binary, dtype="<f8")
    n = g.size
    u = fields[: 3 * n].reshape(n, 3)
    p = fields[4 * n : 5 * n]
    exact = g.pack(g.z) * (9.80665 * db / 285.0)
    correction = np.mean(p - exact)
    w = u[g.ids, 2]
    error = np.abs(p - exact - correction)
    r = dict(
        db_K=db,
        step_s=a.step,
        pressure_passes=a.passes,
        budget=budget,
        max_speed_m_s=float(np.linalg.norm(u, axis=-1).max()),
        rms_speed_m_s=float(np.mean(np.sum(u * u, axis=1)) ** 0.5),
        peak_abs_w_m_s_by_layer=np.max(abs(w), axis=(0, 1)).tolist(),
        pressure_anomaly_relative_rms=float(
            np.linalg.norm(error) / np.linalg.norm(exact - np.mean(exact))
        ),
        max_theta_error_K=float(abs(fields[3 * n : 4 * n] - db).max()),
    )
    print(
        "peak, final, rms, p",
        budget["max_velocity_m_s"],
        r["max_speed_m_s"],
        r["rms_speed_m_s"],
        r["pressure_anomaly_relative_rms"],
        flush=True,
    )
    print("w", np.round(r["peak_abs_w_m_s_by_layer"], 6).tolist(), flush=True)
    if a.write:
        save(DATA / "balance.json", r)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("project", "reference", "study", "work"):
        p.add_argument(n, type=Path)
    p.add_argument("--step", type=int, default=20)
    p.add_argument("--count", type=int, default=20)
    p.add_argument("--passes", type=int, default=1)
    p.add_argument("--write", action="store_true")
    measure(p.parse_args())
