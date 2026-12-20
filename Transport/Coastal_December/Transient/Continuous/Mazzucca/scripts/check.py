"""Check both wind fields from the published nine-cell extract, offline."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import numpy as np
from shapely import MultiPoint, Point

from fields import METHODS, extract, registration
from observations import H, HERE, LOW, OUT, TIMES, compress, load, read_prior, records


def lower_bound(w):
    """Minimum speed over all nonnegative weights summing to one."""
    # The origin lies in the polygon when no angular gap exceeds pi.
    # Otherwise the closest point lies on one of the line segments.
    xy = np.column_stack((w.real, w.imag))
    a = np.sort(np.angle(w))
    if np.max(np.diff(np.r_[a, a[0]+2*np.pi])) <= np.pi+1e-14:
        distance = 0.0
    else:
        ii, jj = np.triu_indices(len(w), 1)
        u = w[ii]
        e = w[jj]-u
        den = (e*e.conj()).real
        step = np.divide((e*u.conj()).real, den, out=np.zeros_like(den), where=den > 0)
        k = np.clip(-step, 0, 1)
        distance = float(np.min(abs(u+k*e)))
    independent = MultiPoint(xy).convex_hull.distance(Point(0, 0))
    assert abs(distance-independent) < 1e-8
    return distance


def hull_stats(cases, observed):
    out = {}
    for key, (vectors, masked) in cases.items():
        minima = np.array([lower_bound(row) for row in vectors])
        assert np.all(minima <= np.min(abs(vectors), axis=1)+1e-8)
        calm = observed[masked] < LOW
        nearest_scalar = np.min(abs(vectors[calm]), axis=1)
        minimum = minima[calm]
        out[key] = dict(
            n=len(minima), calms=int(calm.sum()),
            scalar_unreachable=int((nearest_scalar >= LOW).sum()),
            vector_unreachable=int((minimum >= LOW).sum()),
            beyond_rounding=int((minimum >= observed[masked][calm]+0.05).sum()),
            median_minimum_calm_m_s=float(np.median(minimum)),
            smallest_margin_to_cutoff_m_s=float(min(abs(minimum-LOW))),
        )
    return out


def compare(method, seq, geo, surface, ref):
    _, ids, _, weights, gamma = geo
    nine_xy = np.asarray(surface["fields"][method], dtype=float)
    assert nine_xy.shape == (144, 9, 2) and np.isfinite(nine_xy).all()
    nine = nine_xy[:, :, 0] + 1j*nine_xy[:, :, 1]
    four = nine[:, ids]
    # The native velocities share UTM axes. Rotate the site probe to true north.
    rot = np.exp(-1j*np.deg2rad(gamma))
    probe = four @ weights * rot
    obs, direction = np.array([seq[t] for t in TIMES]).T
    pred = abs(probe)
    calm = obs < LOW
    actual = ref["blocks"]["all"]["scores"][method]
    assert abs(np.sum(abs(pred-obs))/obs.sum()-actual["nmae"]) < 1e-10
    assert ((pred < LOW) & calm).sum() == actual["hits"]
    assert ((pred < LOW) & ~calm).sum() == actual["false"]
    usable = (pred >= LOW) & (~calm) & (direction > 0)

    def angular(w):
        bearing = np.rad2deg(np.arctan2(-w.real, -w.imag)) % 360
        return float(np.mean(abs((bearing[usable]-direction[usable]+180) % 360-180)))

    assert abs(angular(probe)-actual["direction_deg"]) < 1e-6
    shared = slice(1, -1)
    cases = {
        "bilinear4": (four, slice(None)),
        "square9": (nine, slice(None)),
        "probe_three_hours": (np.column_stack([probe[:-2], probe[1:-1], probe[2:]]), shared),
        "square9_three_hours": (np.hstack([nine[:-2], nine[1:-1], nine[2:]]), shared),
    }

    def scores(mask):
        return dict(
            n=int(mask.sum()), mean_obs=float(obs[mask].mean()),
            mean_pred=float(pred[mask].mean()), bias=float((pred-obs)[mask].mean()),
            mae=float(abs(pred-obs)[mask].mean()), above=int((pred[mask] > obs[mask]).sum()),
            below=int((pred[mask] < obs[mask]).sum()),
            share_absolute_error=float(abs(pred-obs)[mask].sum()/abs(pred-obs).sum()),
        )

    offsets = {}
    for shift in (-1, 0, 1):
        s = np.array([seq[t+shift*H][0] for t in TIMES])
        test = ref["offset_hours"][str(shift)]["scores"][method]
        nmae = float(sum(abs(s-pred))/sum(s))
        assert abs(nmae-test["nmae"]) < 1e-9
        assert sum((s < LOW) & (pred < LOW)) == test["hits"]
        assert sum(s < LOW) == test["calm"]
        offsets[str(shift)] = dict(nmae=nmae, hits=test["hits"], calms=test["calm"])
    bound = hull_stats(cases, obs)
    # Rotating all vectors into a common true-north frame preserves lengths.
    # Per-cell meridian corrections move a convex combination by at most epsilon.
    span = np.deg2rad(geo[0]["max_local_rotation_delta_deg"])
    epsilon = float(abs(nine).max()*2*np.sin(span/2))
    assert epsilon < min(v["smallest_margin_to_cutoff_m_s"] for v in bound.values())
    return dict(
        max_local_rotation_impact_m_s=epsilon,
        bound=bound, calms=scores(calm), other=scores(~calm),
        offsets=offsets, nw=scores(usable & (direction >= 270)),
        se=scores(usable & (direction >= 90) & (direction < 180)),
        direction_error_deg=dict(
            n=int(usable.sum()), true=angular(probe), reverse=angular(-probe),
            no_rotation=angular(probe/rot), swapped=angular(1j*probe.conj()),
        ),
    )


def self_test():
    for x, expected in (
        ([1, 1], 1),
        ([-2j, 1j], 0),
        ([1j, 1], 2**-0.5),
        ([1, -1+1j, -1-1j], 0),
        ([1.5j, 0.5j, 2j], 0.5),
        ([0, 0.5], 0),
    ):
        for rotation in (1, np.exp(0.7j)):
            assert abs(lower_bound(np.array(x, dtype=complex)*rotation)-expected) < 1e-10


def audit(project, native=None, capture=None):
    self_test()
    con = project / "Transport/Coastal_December/Transient/Continuous/data"
    seq = read_prior(project)
    obs = load(OUT / "observations.json")
    if capture is not None:
        assert compress(capture, seq) == obs
    metadata = records(seq, obs)
    geo = registration(project)
    surface = load(OUT / "surface.json")
    assert surface["first_utc"] == TIMES[0].isoformat()+"Z"
    assert surface["step_h"] == 1 and surface["shape"] == [144,9,2]
    assert surface["components"] == ["grid_east_m_s","grid_north_m_s"]
    if native is not None:
        assert extract(project, native, geo) == surface
    ref = load(con / "wind-check.json")["mazzucca"]
    scores = {m: compare(m, seq, geo, surface, ref) for m in METHODS}
    prior = load(con / "spatial-support.json")["1043"]["all"]
    for m in METHODS:
        assert scores[m]["bound"]["square9"]["scalar_unreachable"] == prior[m]["all_nine_noncalm"]
    result = dict(geometry=geo[0], records=metadata, models=scores)
    return result


def compare_outputs(new, old):
    if isinstance(new, dict):
        assert new.keys() == old.keys()
        for key in new:
            compare_outputs(new[key], old[key])
    elif isinstance(new, list):
        for v, w in zip(new,old,strict=True):
            compare_outputs(v,w)
    elif isinstance(new, float):
        np.testing.assert_allclose(new, old, rtol=0, atol=1e-6)
    else:
        assert new == old


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--project", type=Path, default=HERE.parents[4])
    cli.add_argument("--native", type=Path, help="continuous working directory with regional and L")
    cli.add_argument("--capture", type=Path, help="original ten wind extracts and sources.json")
    a = cli.parse_args()
    for name, fingerprint in load(OUT / "checksums.json").items():
        assert sha256((OUT / name).read_bytes()).hexdigest() == fingerprint, name
    got = audit(a.project, a.native, a.capture)
    compare_outputs(got, load(OUT / "results.json"))
    thermal = load(OUT / "thermal.json")
    assert thermal["complete"] == thermal["available"] == 1079
    for s in thermal["comparisons"].values():
        for group in s["thermal"].values():
            for k in ("calms", "n"):
                assert group["yes"][k] + group["no"][k] == s["all"][k]
    assert sum(s["all"]["calms"] for s in thermal["comparisons"].values()) == 209
    assert thermal["comparisons"]["six_days"]["all"]["calms"] == got["records"]["six_days"]["calms"]
    for m, result in got["models"].items():
        a = result["bound"]["square9_three_hours"]
        print(m, "unreachable calms in 3x3 cells over three hours",
              a["vector_unreachable"], "/", a["calms"])
    print("All checks passed.")


if __name__ == "__main__":
    main()
