"""Stability and restart trial. Do not compare against an observed anemometer."""

from argparse import ArgumentParser
from pathlib import Path
import time
import numpy as np
from episodes import names, require, utc
from forcing import archived, read_parent, remap
from grid import native, relaxation
from flow import advance


def pilot(a):
    g = native(a.project, a.reference, a.study)
    rate, drag = relaxation(g)
    subgrid = g.ids[::16, ::16, 0].ravel()
    t0, t1 = names(a.episode)[:2]
    records = archived(a.episode)
    x, y = [remap(g, read_parent(t, a.cache, records[utc(t)]))[0] for t in (t0, t1)]

    def at(t):
        return tuple(v + (w - v) * (t / 3600.0) for v, w in zip(x, y, strict=True))

    def solve(start, stop, state=None):
        tm = time.monotonic()
        result, obs, s = advance(
            a.work,
            g.mesh,
            rate,
            drag,
            subgrid,
            g.nfaces,
            at(start),
            at(stop),
            a.arm,
            a.step,
            stop - start,
            state,
            (a.correctors, a.passes),
        )
        print("elapsed", round(time.monotonic() - tm, 2), "seconds", result, flush=True)
        return obs, s

    t = a.duration
    trace, end = solve(0, t)
    if a.restart:
        require(t % (2 * a.step) == 0, "even step count")
        first, checkpoint = solve(0, t // 2)
        second, again = solve(t // 2, t, checkpoint)
        for label, p, q in (
            ("sensors", trace, np.concatenate((first[:-1], second))),
            (
                "U",
                np.frombuffer(end, "<f8")[: 3 * g.size],
                np.frombuffer(again, "<f8")[: 3 * g.size],
            ),
        ):
            print(
                "Restart",
                label,
                "max",
                float(np.max(abs(p - q))),
                "rms",
                float(np.sqrt(np.mean((p - q) ** 2))),
                flush=True,
            )
            np.testing.assert_allclose(p, q, atol=1e-6, rtol=1e-6)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for k in ("project", "reference", "study", "work", "cache"):
        p.add_argument(k, type=Path)
    p.add_argument("--arm", default="active")
    p.add_argument("--episode", default="first")
    p.add_argument("--duration", type=int, default=120)
    p.add_argument("--step", type=int, default=20)
    p.add_argument("--correctors", type=int, default=2)
    p.add_argument("--passes", type=int, default=2)
    p.add_argument("--restart", action="store_true")
    pilot(p.parse_args())
