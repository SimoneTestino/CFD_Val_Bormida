"""Paired wind evaluation for Cooling. See EVALUATION.md for the frozen masks."""

from datetime import datetime, timedelta
from math import atan2, cos, degrees, fsum, hypot, isfinite, radians, sin, sqrt
from numbers import Real
from typing import NamedTuple

HOUR = timedelta(hours=1)
CALM = 0.5
LIMIT = 0.2
CORE = ("active", "passive", "insulated", "parent")
# Start day, UTC start hour, number of hours including spin-up.
WINDOWS = {"first": (4, 12, 30), "second": (7, 12, 30), "later": (15, 17, 78)}
# Start labels of the original twelve-hour checks, from Nested/data/wind-C.json.
NESTED = {"first": (5, 2), "second": (8, 5)}


class Wind(NamedTuple):
    speed: float
    en: complex | None


def utc(t):
    return t.isoformat() + "Z"


def calendar(episode, key):
    day, hour, n = WINDOWS[key]
    start = datetime(2026, 12, day, hour)
    run = [start + i * HOUR for i in range(n)]
    if (episode["start_utc"], episode["evaluation_start_utc"], episode["stop_utc"]) != (
        utc(start),
        utc(run[6]),
        utc(start + n * HOUR),
    ) or episode.get("spinup_hours", 6) != 6:
        raise ValueError("Check UTC episode, spin-up and exclusive stop")
    times = run[6:]
    groups = {"all": times, "day": [], "night": []}
    nights = {}
    for t in times:
        if 6 <= t.hour < 18:
            groups["day"].append(t)
        else:
            groups["night"].append(t)
            opening = (t - 18 * HOUR).replace(hour=18)
            name = "night_" + opening.date().isoformat()
            groups.setdefault(name, []).append(t)
            nights[name] = opening
    if key in NESTED:
        a = datetime(2026, 12, *NESTED[key])
        groups["nested"] = [t for t in times if a <= t < a + 12 * HOUR]
        if len(groups["nested"]) != 12:
            raise ValueError("Original diagnostic interval changed")
    windows = {}
    for name, labels in groups.items():
        w = dict(slots=len(labels))
        if name in nights or name in ("all", "nested"):
            w.update(start_utc=utc(labels[0]), stop_utc=utc(labels[-1] + HOUR))
        if name in nights:
            w.update(
                nominal_start_utc=utc(nights[name]),
                nominal_stop_utc=utc(nights[name] + 12 * HOUR),
                partial=len(labels) != 12,
            )
        windows[name] = w
    return run, groups, windows


def index(runs, run):
    if not set(CORE).issubset(runs) or "persistence" in runs:
        raise ValueError("Supply the four required arms. Persistence is internal.")
    expected = {utc(t): t for t in run}
    out = {}
    for name, hours in runs.items():
        if not isinstance(name, str) or not name:
            raise ValueError("Invalid arm name")
        frames = {}
        for hour in hours:
            label = hour.get("utc")
            if label not in expected or expected[label] in frames:
                raise ValueError("Unknown or duplicate UTC timestamp for " + name)
            stations = hour.get("stations")
            if hour.get("complete") is False or stations is None:
                frame = {}
            else:
                if not isinstance(stations, dict):
                    raise ValueError("Expected a mapping of stations")
                frame = stations
            # Keep even explicitly incomplete timestamps to detect duplicates.
            frames[expected[label]] = frame
        out[name] = frames
    return out


def number(x):
    if x is None:
        return None
    if isinstance(x, bool) or not isinstance(x, Real):
        raise ValueError("Expected numeric data in m/s or degrees")
    return float(x) if isfinite(x) else None


def measured(site, t):
    label = utc(t)
    record = site["hours"].get(label)
    if record is None:
        return None
    if "speed_m_s" not in record:
        raise ValueError("Missing speed_m_s field")
    s = number(record["speed_m_s"])
    if s is None:
        return None
    if s < 0:
        raise ValueError("Negative measured speed")
    q = site.get("quality", {}).get(label, {})
    if ("flag" in q and q["flag"] != "OPERATORE_PRIMO_LIVELLO") or (
        "speed_flag" in q and q["speed_flag"] not in ("Sì", "OK/0")
    ):
        raise ValueError("Unscreened observation in primary hours")
    d = number(record.get("from_deg"))
    if d is None or s < CALM:
        return Wind(s, None)
    if not 0 < d <= 360 or (
        "direction_flag" in q and q["direction_flag"] not in ("Sì", "OK/0")
    ):
        raise ValueError("Check observed meteorological bearing or flag")
    # Geographic wind from north travels south. Store east as the real part.
    angle = radians(d % 360)
    return Wind(s, complex(-s * sin(angle), -s * cos(angle)))


def simulated(row, point):
    if row is None or row.get("complete") is False:
        return None
    components = row.get("start_en" if point else "mean_en")
    if components is None:
        return None
    if len(components) != 2:
        raise ValueError("Expected two horizontal components in east, north order")
    e, north = map(number, components)
    if e is None or north is None:
        return None
    resultant = hypot(e, north)
    if not isfinite(resultant):
        return None
    s = resultant if point else number(row.get("mean_speed"))
    if s is None:
        return None
    if s < 0 or resultant > s + 1e-6 * max(1, s):
        raise ValueError("Incompatible scalar speed and mean horizontal vector")
    return Wind(s, complex(e, north))


def mean(values):
    return fsum(values) / len(values) if values else None


def confusion(actual, estimated):
    return dict(
        observed=len(actual),
        predicted=len(estimated),
        hits=len(actual & estimated),
        miss=len(actual - estimated),
        false=len(estimated - actual),
    )


def scalar(observed, estimated):
    errors = [p - s for p, s in zip(estimated, observed, strict=True)]
    absolute = [abs(e) for e in errors]
    positive = sum(s > 0 for s in observed)
    within = sum(
        s > 0 and err <= LIMIT * s + 1e-12
        for err, s in zip(absolute, observed, strict=True)
    )
    denom = fsum(observed)
    nmae = fsum(absolute) / denom if denom else None
    return dict(
        n=len(observed),
        obs=mean(observed),
        calc=mean(estimated),
        mae=mean(absolute),
        nmae=nmae,
        bias=mean(errors),
        rmse=sqrt(fsum(e * e for e in errors) / len(errors)) if errors else None,
        nonzero=positive,
        within20=within,
        outside20=positive - within,
        within20_fraction=within / positive if positive else None,
        aggregate_within20=nmae <= LIMIT + 1e-12 if nmae is not None else None,
    )


def fragments(calm):
    """Inclusive endpoints. A data gap or a clock-band boundary splits the run."""
    spans = []
    for t in sorted(calm):
        if spans and t == spans[-1][1] + HOUR:
            spans[-1] = (spans[-1][0], t)
        else:
            spans.append((t, t))
    return spans


def episode_counts(actual, estimated, selected):
    a, b = fragments(actual), fragments(estimated)

    def complete(spans):
        return {
            (u, v) for u, v in spans if u - HOUR in selected and v + HOUR in selected
        }

    def overlap(spans, other):
        return sum(any(u <= t <= v for t in other) for u, v in spans)

    hits = overlap(a, estimated)
    ca, cb = complete(a), complete(b)
    return dict(
        observed=len(a),
        predicted=len(b),
        hits=hits,
        miss=len(a) - hits,
        false=len(b) - overlap(b, actual),
        observed_complete=len(ca),
        predicted_complete=len(cb),
        exact_complete=len(ca & cb),
        left_censored=sum(u - HOUR not in selected for u, v in a),
        right_censored=sum(v + HOUR not in selected for u, v in a),
    )


def transition_counts(obs, pred, pairs, entering):
    def events(values):
        return {
            t
            for t in pairs
            if (t in values) == entering and (t - HOUR in values) != entering
        }

    return confusion(events(obs), events(pred))


def angle(u, v):
    # atan2 of the absolute cross product and dot product gives the shorter arc.
    z = u * v.conjugate()
    return degrees(atan2(abs(z.imag), z.real))


def norm(en):
    return hypot(en.real, en.imag)


def score(obs, pred, speed, vector, circle, pairs, selected, point, persistence):
    actual = [obs[t].speed for t in speed]
    row = scalar(actual, [pred[t].speed for t in speed])
    # Whole post-spin-up series supplies adjacent states across clock bands.
    observed = {t for t, w in obs.items() if w is not None and w.speed < CALM}
    forecast = {t for t, w in pred.items() if w is not None and w.speed < CALM}
    a, b = selected & observed, selected & forecast
    counts = confusion(a, b)
    row.update(
        calm=counts["observed"],
        predicted_calm=counts["predicted"],
        hits=counts["hits"],
        miss=counts["miss"],
        false=counts["false"],
        onsets=transition_counts(observed, forecast, pairs, True),
        recoveries=transition_counts(observed, forecast, pairs, False),
        episodes=episode_counts(a, b, selected),
        vector_mae=mean([abs(pred[t].en - obs[t].en) for t in vector]),
        common_vector=mean([abs(pred[t].en - obs[t].en) for t in circle]),
        direction_deg=mean([angle(pred[t].en, obs[t].en) for t in circle]),
    )
    if not point and not persistence:
        # Alternative magnitude of the time-mean vector, never the main scalar.
        row["resultant_speed"] = scalar(actual, [norm(pred[t].en) for t in speed])
    return row


def difference(left, right):
    keys = (
        "bias",
        "mae",
        "nmae",
        "within20",
        "within20_fraction",
        "hits",
        "miss",
        "false",
        "vector_mae",
        "common_vector",
        "direction_deg",
    )
    return {
        k: left[k] - right[k] if left[k] is not None and right[k] is not None else None
        for k in keys
    }


def compare(groups, obs, predictions, point, clocks=None):
    """Use one common mask for every arm in this comparison and every clock."""
    times = groups["all"]
    clocks = clocks or [obs]
    seen = {t for t in times if all(clock[t] is not None for clock in clocks)}
    shared = {
        t for t in seen if all(arm[t] is not None for arm in predictions.values())
    }
    consecutive = {t for t in shared if t - HOUR in shared}
    # Keep vector error when a model predicts a calm. Reject unresolved angles.
    vectors = {
        t
        for t in shared
        if all(c[t].en is not None for c in clocks)
        and all(arm[t].en is not None for arm in predictions.values())
    }
    resolved = {
        t
        for t in vectors
        if all(
            # Persistence retains the measured speed. At exactly 0.5 m/s a
            # second norm after sine and cosine can round the reading down.
            arm[t].speed >= CALM and (name == "persistence" or norm(arm[t].en) >= CALM)
            for name, arm in predictions.items()
        )
    }
    output = {}
    for name, labels in groups.items():
        speed = [t for t in labels if t in shared]
        selected = set(speed)
        vector = [t for t in speed if t in vectors]
        circle = [t for t in vector if t in resolved]
        pairs = selected & consecutive
        scores = {
            arm: score(
                obs,
                pred,
                speed,
                vector,
                circle,
                pairs,
                selected,
                point,
                arm == "persistence",
            )
            for arm, pred in predictions.items()
        }
        output[name] = dict(
            slots=len(labels),
            with_speed=len(speed),
            with_vector=len(vector),
            common_direction=len(circle),
            transition_pairs=len(pairs),
            excluded=len(labels) - len(speed),
            missing_observation=sum(t not in seen for t in labels),
            missing_by_arm={
                key: sum(v[t] is None for t in labels) for key, v in predictions.items()
            },
            scores=scores,
            active_minus_passive=difference(scores["active"], scores["passive"]),
            active_minus_insulated=difference(scores["active"], scores["insulated"]),
        )
    return output


def station(groups, site, code, runs, point):
    times = groups["all"]
    obs = {t: measured(site, t) for t in times}
    series = {
        arm: {t: simulated(frames.get(t, {}).get(code), point) for t in times}
        for arm, frames in runs.items()
    }
    core = {name: series[name] for name in CORE}
    blocks = compare(groups, obs, core, point)
    # Persistence has an extra observation, and therefore its own matched sample.
    previous = {t: measured(site, t - HOUR) for t in times}
    persistence = compare(groups, obs, {**core, "persistence": previous}, point)
    for name, block in blocks.items():
        block["persistence"] = persistence[name]
    for arm, values in series.items():
        if arm in CORE:
            continue
        extra = compare(groups, obs, {**core, arm: values}, point)
        for name, block in blocks.items():
            block.setdefault("optional", {})[arm] = extra[name]
    offsets = None
    if code == "1043" and not point:
        shifted = {
            str(i): {t: measured(site, t + i * HOUR) for t in times} for i in (-1, 0, 1)
        }
        offsets = {
            i: compare(groups, row, core, False, list(shifted.values()))
            for i, row in shifted.items()
        }
    return blocks, offsets


def evaluate(masts, key, runs):
    """Return a JSON-ready comparison without reading files or changing inputs.

    Use UTC hour starts and true-east, true-north components in m/s.
    Extra arms and persistence have independent matched reference scores.
    """
    if key not in WINDOWS:
        raise ValueError("Expected first, second or later")
    episode = masts["episodes"][key]
    run, groups, windows = calendar(episode, key)
    indexed = index(runs, run)
    out = dict(
        key=key,
        start_utc=utc(run[0]),
        stop_utc=utc(run[-1] + HOUR),
        evaluation_start_utc=utc(run[6]),
        spinup_hours=6,
        evaluation_hours=len(run) - 6,
        windows=windows,
        run_hours={k: len(v) for k, v in indexed.items()},
        stations={},
        point_stations={},
    )
    if set(masts["stations"]) & set(masts.get("point_stations", {})):
        raise ValueError("A station cannot have two time supports")
    for section in ("stations", "point_stations"):
        for code, site in masts.get(section, {}).items():
            blocks, offsets = station(
                groups, site, code, indexed, section == "point_stations"
            )
            out[section][code] = blocks
            if offsets is not None:
                out["mazzucca_offsets"] = offsets
    return out
