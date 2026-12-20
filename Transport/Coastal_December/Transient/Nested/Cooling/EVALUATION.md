# Wind verification for the cooling experiment

20 December 2026. These rules accompany the [study design](DESIGN.md) and [numerical specification](NUMERICS.md). The evaluation code was checked on synthetic inputs before examining new simulated station traces. It performs no calibration, station relocation or clock selection.

## Sampling and matched comparisons

Call `evaluate(masts, key, runs)` in [evaluation.py](scripts/evaluation.py). The first argument is the decoded [station extract](data/masts.json). Each arm maps to a list of UTC hour starts, including six hours of spin-up. A synthetic example of one hour at one site follows.

```json
{"utc":"2026-12-04T12:00:00Z","stations":{"1043":{"mean_speed":1.0,"mean_en":[0.0,-0.8],"start_en":[0.0,-1.2]}}}
```

All velocities are in m/s in true east, north order. For hourly observations use the time mean of horizontal speed and the two time-mean velocity components at the registered site. The secondary `resultant_speed` scores the magnitude of the time-mean vector. For the Bergalli point series use only the vector at the UTC hour mark, `start_en`. The OMIRL prevailing direction and the OPAS bearing supply the orientation of a vector reconstructed from the measured scalar speed. This proxy can differ from a directly averaged vector. OPAS times assume a CET starting label. The integration convention remains unconfirmed.

The primary result is `stations["1043"]["all"]["active_minus_passive"]` for `later`. The same block contains `scores` for `active`, `passive`, `insulated` and `parent` and the separate contrast `active_minus_insulated`. Differences subtract the named reference from active. The same layout applies to each site and to `point_stations["PIE-004201900"]`. No summary pools hours from different sites.

| Key | Retained interval in UTC, stop excluded | Earlier Nested interval in UTC |
| --- | --- | --- |
| `first` | 4 December 18 to 5 December 18 | 5 December 02 to 14 |
| `second` | 7 December 18 to 8 December 18 | 8 December 05 to 17 |
| `later` | 15 December 23 to 18 December 23 | None |

The [original timestamps](../data/wind-C.json) define `nested`. Day covers 06–18 UTC and night covers 18–06 UTC. Each `night_YYYY-MM-DD` uses the date of the opening 18 UTC mark. The two outer nights of the later interval have 7 and 5 scheduled hours. The interval boundaries and partial-night flags appear in `windows`. The inner nights each have 12 scheduled hours. Nightly outcomes are dependent within a night.

## Support and errors

- `slots` counts scheduled labels. `with_speed` admits a measured speed and complete fields for all arms in the comparison. Missing labels, nulls, non-finite required fields and rows marked `complete: false` exclude that hour. No gap is interpolated. `excluded` is the union count. Missing counts by arm and observation can overlap. Duplicate or unexpected labels, invalid units or geometry and inadmissible flags on published speeds raise errors.
- Speed error is predicted minus measured. MAE, RMSE and signed bias have units of m/s. Relative nMAE divides total absolute error by summed observations, including measured zeros in the errors. The aggregate target is at most 0.20. The individual ±20% test uses strictly positive observations. Counts inside and outside the band and the fraction inside use `nonzero` as denominator. Empty averages and undefined ratios are null.
- `with_vector` requires observed speed at least 0.5 m/s and a resolved bearing. A bearing θ clockwise from true north gives east and north components −s sin θ and −s cos θ. `vector_mae` is the mean Euclidean error in m/s, including calm model vectors. `common_direction` additionally requires resolved speed and a resultant of at least 0.5 m/s for every arm. On these identical hours `direction_deg` gives the mean shorter angular separation in [0°, 180°] and `common_vector` gives the mean vector error.
- `persistence` compares the last observation exactly one hour earlier against the four arms on matched times. Its first prediction may use the last measurement of spin-up. Missing previous bearings prevent vector comparisons in this benchmark only. Each additional history gets a separate `optional[arm]` comparison against the same four arms using its own coverage. A historical reference with fewer hours never reduces the primary sample.
- `mazzucca_offsets["-1" | "0" | "1"]` evaluates the four core arms at fixed model labels t against the accepted observations at t plus the offset. All three use intersected speed, vector and direction supports across clocks. The unshifted main comparison retains all its own eligible hours. Provisional OPAS readings in the padding are excluded.

## Calm transitions and episodes

A calm has scalar speed strictly below 0.5 m/s. Hourly hits, misses and false alarms compare that state at the same hour. Onsets and recoveries require an exact state change on two consecutive matched, post-spin-up hours. The transition belongs to the arrival hour, including at a change of time band. A gap breaks the pair. Report `transition_pairs` alongside event counts.

An episode in a block is a contiguous run of calm hours on its shared support. Gaps and block boundaries split runs. Observed runs with missing left or right neighbours are censored on those sides. Complete runs have adjacent non-calm hours on both sides within the block. Each observed episode with any overlapping predicted calm is a hit. Uncovered observed episodes are misses and predicted episodes with no overlap are false alarms. Overlap allows several fragments on either side. `exact_complete` requires both boundaries of a complete episode to match. Use the all-hours block for whole-episode counts.

Run `python3 -B -m unittest discover -s scripts -p 'test_evaluation.py'` from this folder. The [tests](scripts/test_evaluation.py) use the Python standard library and synthetic records only.
