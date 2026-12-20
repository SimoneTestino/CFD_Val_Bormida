"""Bind native cell order to the previously checked 250 m terrain and station coordinates."""

from types import SimpleNamespace
import numpy as np
from episodes import NEST, install, read, require


def native(project, reference, study):
    install(project)
    from local_flow import tt, WINDOW, w

    _, registry, condition, _ = w.setup(project, reference)
    from diagnostics import field

    case = study / "C/mesh-250"
    report = read(NEST / "data/wind-C.json")["mesh"]
    check = read(case / "data/mesh-check.json")
    with tt.grid(registry, 250, WINDOW):
        g = condition.Geometry(case, case)
        volume = field((case / "wind-5/0/V").read_text(), "internalField", registry.N)
    nc = 96 * 96 * 13
    check["bottom_centroid_agl_range_m"] = [
        float(g.agl[..., 0].min()),
        float(g.agl[..., 0].max()),
    ]
    require(
        check == report and check["bounds_m"] == WINDOW, "Different terrain or domain"
    )
    require(
        g.ids.shape == (96, 96, 13)
        and len(volume) == nc
        and np.all(volume > 0)
        and np.array_equal(np.sort(g.ids.ravel()), np.arange(nc)),
        "Cell addresses",
    )
    actual = volume[g.ids]
    ground = g.ground
    np.testing.assert_allclose(
        actual.sum(axis=-1) / 250**2, 4000 - ground, rtol=0.0, atol=0.05
    )
    require(
        np.min(g.agl) > 0 and (np.diff(g.agl, axis=2) > 0).all(),
        "Vertical interpolation support",
    )
    g.z = g.agl + ground[..., None]
    g.size = nc
    g.volume = actual
    g.mesh = case / "wind-5/constant/polyMesh"
    g.nfaces = check["counts"]["faces"]
    g.pack = lambda vals: ordered(g, vals)
    g.bounds = WINDOW
    g.rotation = condition.rotation
    return g


def ordered(g, values):
    x = np.asarray(values, dtype=float)
    require(
        x.shape[:3] == g.ids.shape and np.isfinite(x).all(),
        "Expected a complete volume",
    )
    a = np.empty((g.size,) + x.shape[3:], float)
    a[g.ids] = x
    return a


def relaxation(g, z0=0.1):
    x, y = g.xy.real, g.xy.imag
    left, bottom, right, top = g.bounds
    edge = np.minimum.reduce((x - left, y - bottom, right - x, top - y))
    side = np.maximum(0, 1 - edge / 3000) ** 2
    roof = np.clip((g.agl - 1000) / 1000, 0, 1) ** 2
    rate = 1 / 10800 + np.maximum(side[..., None], roof) * (1 / 600 - 1 / 10800)
    drag = np.zeros_like(rate)
    drag[..., 0] = (0.4 / np.log1p(g.agl[..., 0] / z0)) ** 2 * 250**2 / g.volume[..., 0]
    return g.pack(rate), g.pack(drag)


def receptor(g, station):
    x, y = station["x_m"], station["y_m"]
    left, bottom, right, top = g.bounds
    require(
        min(x - left, y - bottom, right - x, top - y) > 3000,
        "Probe in edge forcing zone",
    )
    j, i = np.searchsorted(g.y, y), np.searchsorted(g.x, x)
    yi, xi = np.mgrid[j - 1 : j + 1, i - 1 : i + 1]
    weight = (1 - abs(g.x[xi] - x) / 250) * (1 - abs(g.y[yi] - y) / 250)
    require(
        min(weight.ravel()) >= 0 and abs(weight.sum() - 1) < 1e-12, "Lateral sampling"
    )
    np.testing.assert_allclose(
        [np.sum(weight * g.x[xi]), np.sum(weight * g.y[yi])], [x, y], atol=1e-7, rtol=0
    )
    return SimpleNamespace(
        ids=g.ids[yi, xi, 0].ravel(),
        weights=weight.ravel(),
        ground=float(np.sum(weight * g.ground[yi, xi])),
        z=float(np.sum(weight * g.agl[yi, xi, 0])),
        rot=g.rotation(station["longitude"], station["latitude"]),
    )
