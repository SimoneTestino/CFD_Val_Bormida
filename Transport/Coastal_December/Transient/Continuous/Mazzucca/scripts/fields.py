"""Reproduce the local geometry and extract the original nine first-layer vectors."""

from hashlib import sha256
import math
import numpy as np
from pyproj import Proj, Geod, Transformer

from observations import OUT, TIMES, load

METHODS = ("regional", "L")


def registration(project):
    coastal = project / "Transport/Coastal_December"
    tr = coastal / "Transient"
    site = load(coastal / "WRF/Network/data/context.json")["stations"]["1043"]
    ref = load(OUT / "station.json")
    report = load(project / "Observations/Cairo_Stations/annual-inputs.json")["arpal25.pdf"]
    assert report["sha256"] == ref["report_sha256"]
    assert ref["height_year"] == 2025 and ref["nominal_m_agl"] == 10
    listed = load(project / "data/processed_data/stations.json")
    row = next(item for item in listed if item[3] == "1043")
    lon, lat = site["longitude"], site["latitude"]
    assert (lon, lat) == tuple(row[1:3]) == tuple(ref["lon_lat"])
    p = Proj("EPSG:32632")
    x, y = p(lon, lat)
    mx, my = site["x_m"], site["y_m"]
    gx, gy = Transformer.from_crs(3003, 32632, always_xy=True).transform(*ref["gauss_boaga"])
    assert math.hypot(x-mx, y-my) < 0.001 and math.hypot(x-gx, y-gy) < 2
    # Compare against a metre along geodetic north, independently of grid factors.
    xx, yy = p(*Geod(ellps="WGS84").fwd(lon, lat, 0, 1)[:2])
    gamma = math.degrees(math.atan2(-(xx-x), yy-y))
    assert abs(gamma-site["grid_convergence_deg"]) < 1e-6
    m = coastal / "data/mesh.npz"
    digest = sha256(m.read_bytes()).hexdigest()
    assert digest == load(coastal / "data/mesh-check.json")["ordered_mesh_npz_sha256"]
    with np.load(m) as a:
        X, Y, Z = a["x_m"], a["y_m"], a["z_msl_m"][:, :, 0].astype(float)
        z = a["ground_m"].astype(float)
    g = (z[1:,1:]+z[1:,:-1]+z[:-1,1:]+z[:-1,:-1])/4
    i, j = np.searchsorted(X, mx)-1, np.searchsorted(Y, my)-1
    dx, dy = (mx-X[i])/(X[i+1]-X[i]), (my-Y[j])/(Y[j+1]-Y[j])
    weights = np.outer([1-dy, dy], [1-dx, dx]).ravel()
    assert weights.min() >= 0 and abs(weights.sum()-1) < 1e-14
    cells = ([j,j,j+1,j+1], [i,i+1,i,i+1])
    ci, cj = np.argmin(abs(X-mx)), np.argmin(abs(Y-my))
    r9 = np.s_[cj-1:cj+2, ci-1:ci+2]
    ids = np.array([(v-cj+1)*3+(u-ci+1) for v,u in zip(*cells)])
    np.testing.assert_array_equal(g[r9].ravel()[ids], g[cells])
    exposure = load(tr / "Assimilation/Exposure/data/terrain.json")
    terrain = exposure["sites"]["1043"]
    assert digest == exposure["mesh_sha256"]
    assert abs(terrain["flow_station_m"]-g[cells]@weights) < 1e-7
    points = load(tr / "Continuous/data/wind-check.json")["locations"]
    nearby = {k: math.hypot(v["x"]-mx, v["y"]-my)/1000 for k,v in points.items()}
    east, north = np.meshgrid(X[r9[1]], Y[r9[0]])
    local = p.get_factors(*p(east.ravel(), north.ravel(), inverse=True))
    span = float(np.max(np.abs(local.meridian_convergence-gamma)))
    meta = dict(
        max_local_rotation_delta_deg=span,
        utm32_m=[x,y], alternative_crs_offset_m=math.hypot(gx-x,gy-y),
        convergence_deg=gamma, registered_m=ref["elevation_m"],
        nearest_pixel_m=terrain["centre_m"], terrain_m=g[cells]@weights,
        layer_m=Z[cells]@weights, agl_m=(Z-g)[cells]@weights,
        cells_utm32_m=[[X[u],Y[v]] for v,u in zip(*cells)],
        weights=weights.tolist(), terrain_four_m=g[cells].tolist(),
        mesh_sha256=digest, nearby_km={k:v for k,v in nearby.items() if 0 < v < 10}
    )
    return meta, ids, r9, weights, gamma


def extract(project, work, geo):
    _, _, r9, _, _ = geo
    con = project / "Transport/Coastal_December/Transient/Continuous/data"
    files = load(con / "projections.json")["hours"]
    output = dict(first_utc=TIMES[0].isoformat()+"Z", step_h=1,
                  shape=[144,9,2], components=["grid_east_m_s","grid_north_m_s"],
                  order="row major, south to north then west to east within a row",
                  fields={m: [] for m in METHODS})
    for t, record in zip(TIMES, files, strict=True):
        assert record["utc"] == t.isoformat()+"Z"
        for method in METHODS:
            path = work / method / (t.strftime("%d-%H") + ".npz")
            assert record["cases"][method]["met"] == sha256(path.read_bytes()).hexdigest()
            with np.load(path) as a:
                raw = a["surface"]
                assert raw.shape == (130,121,1,2) and raw.dtype == np.float32
                cut = raw[r9][:,:,0,:].reshape(9,2)
            assert np.isfinite(cut).all()
            output["fields"][method].append(cut.tolist())
    return output
