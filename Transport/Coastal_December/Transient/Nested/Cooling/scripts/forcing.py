"""Convert the archived WRF crop to the 250 m mesh without any observed mast inputs."""

from __future__ import annotations

import numpy as np
from scipy.spatial import Delaunay
from episodes import DATA, CONT, read, require, utc, file
from window import fingerprint


def archived(key):
    path = (
        (DATA / "forcing.json") if key == "later" else (CONT / "data/atmosphere.json")
    )
    rows = read(path)["episodes"][key] if key == "later" else read(path)["hours"]
    return {f["low"]["utc"]: f for f in rows}


def read_parent(t, cache, pair):
    import aloft
    from boundary_layer import calculate

    low = cache / "wrf-profiles" / file(t)
    upper = cache / "wrf-aloft" / file(t)
    require(
        pair["low"]["utc"] == utc(t)
        and aloft.verify(pair["low"], upper) == pair["upper"],
        "Changed time or upper levels",
    )
    with np.load(low) as x, np.load(upper) as y:
        require(
            fingerprint(x) == pair["low"]["arrays_sha256"]
            and str(x["utc"]) == utc(t)
            and str(x["etag"]) == pair["low"]["etag"],
            "Changed lower levels",
        )
        fields = {k: x[k] for k in x.files}
        fields.update({k: y[k] for k in y.files})
        n = len(x["z"])
        np.testing.assert_allclose(x["z"], y["z"][:n], atol=1.0e-8, rtol=0.0)
        for k in ("z_face", "w_face", "u", "v"):
            fields[k] = np.concatenate((x[k], y[k + "_upper"]))
    fields["diffusivity"] = calculate(fields)
    tv = fields["T2"] * (1 + 0.61 * fields["q2"])
    rho = fields["PSFC"] / (287.05 * tv)
    pi = (fields["PSFC"] / 1e5) ** (287.05 / 1005)
    fields["surface_flux"] = fields["HFX"] / (rho * 1005 * pi)
    require(
        np.min(fields["z"][0]) > 10
        and np.max(fields["z"][0]) < 80
        and np.all(np.diff(fields["z"], axis=0) > 0)
        and np.min(fields["diffusivity"]) > 0,
        "Unsupported wind or heat profile",
    )
    return fields


def weights(g, d):
    src = np.column_stack([d[k].ravel() for k in ("x_m", "y_m")])
    tri = Delaunay(src)
    dst = np.column_stack([g.xy.real.ravel(), g.xy.imag.ravel()])
    parents = tri.find_simplex(dst)
    require(min(parents) >= 0, "Outside the WRF terrain")
    T = tri.transform[parents]
    a = np.einsum("ijk,ik->ij", T[:, :2, :], dst - T[:, 2, :])
    w = np.column_stack((a, 1.0 - a.sum(axis=1)))
    cells = tri.simplices[parents]
    require(w.min() >= -1.0e-9 and w.max() <= 1.000000001, "Non-convex interpolation")
    np.testing.assert_allclose(
        np.einsum("ijk,ij->ik", src[cells], w), dst, atol=1e-7, rtol=0
    )
    return cells, w


def remap(g, d):
    nodes, weight = weights(g, d)
    n, m = g.xy.size, g.agl.shape[-1]
    nz = d["z"].shape[0]
    h = g.agl.reshape(n, m)
    out = np.zeros((n, m, 5))
    actual = np.zeros((n, 3))
    # Common absolute reference on a one-metre support. Contributions come
    # only from native columns intersecting the horizontal interpolation.
    heights = np.arange(4001)
    reference = np.zeros_like(heights, dtype=float)
    columns = np.unique(nodes)
    for k in columns:
        j, i = np.unravel_index(k, d["x_m"].shape)
        indx, entry = np.nonzero(nodes == k)
        w = weight[indx, entry]
        z = d["z"][:, j, i]
        zface = d["z_face"][:, j, i]
        theta = d["theta"][:, j, i] - 280
        target = h[indx]
        require(z[-1] > target.max() and len(zface) == nz + 1, "Receiver height")
        reference += np.interp(heights, z + d["hgt"][j, i], theta) / len(columns)
        for q, (wind, surf) in enumerate((("u", "u10"), ("v", "v10"))):
            values = np.r_[d[surf][j, i], d[wind][:, j, i]]
            out[indx, :, q] += w[:, None] * np.interp(target, np.r_[10.0, z], values)
            actual[indx, q] += w * values[0]
        out[indx, :, 2] += w[:, None] * np.interp(target, zface, d["w_face"][:, j, i])
        out[indx, :, 3] += w[:, None] * np.interp(target, z, theta)
        out[indx, :, 4] += w[:, None] * np.interp(target, z, d["diffusivity"][:, j, i])
        actual[indx, 2] += w * d["surface_flux"][j, i]
    # The first-level centroids are near 10 m. Include the difference from
    # the exact U10 field in the receipts and return the latter as a comparator.
    delta = float(np.max(abs(actual[:, :2] - out[:, 0, :2])))
    out = out.reshape(g.ids.shape + (5,))
    velocity = out[..., :3].copy()
    uv = (velocity[..., 0] + 1j * velocity[..., 1]) * g.grid_rotation[..., None]
    velocity[..., 0] = uv.real
    velocity[..., 1] = uv.imag
    np.testing.assert_allclose(
        np.abs(uv), np.hypot(out[..., 0], out[..., 1]), rtol=1e-12, atol=1e-12
    )
    base = np.interp(g.z, heights, reference)
    heat = np.zeros_like(g.agl)
    heat[..., 0] = actual[:, 2].reshape(g.xy.shape) * 250**2 / g.volume[..., 0]
    np.testing.assert_allclose(
        (heat * g.volume).sum(), 250**2 * actual[:, 2].sum(), atol=1e-6, rtol=1e-12
    )
    meta = dict(
        columns=len(columns),
        bottom_u10_max_difference_m_s=delta,
        mean_kinematic_heat_K_m_s=float(actual[:, 2].mean()),
        lowest_theta_K=float(out[..., 0, 3].mean() + 280),
        lowest_diffusion_m2_s=float(out[..., 0, 4].mean()),
    )
    snap = tuple(g.pack(a) for a in (velocity, out[..., 3], base, out[..., 4], heat))
    return snap, actual[:, :2].reshape((*g.xy.shape, 2)), meta
