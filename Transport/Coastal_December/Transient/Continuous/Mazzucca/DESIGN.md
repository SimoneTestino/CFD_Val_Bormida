# Checking the Mazzucca wind comparison

20 December 2026. This is a retrospective diagnostic. The [published six-day audit](../WIND_AUDIT.md), [spatial checks](../data/spatial-support.json) and [thermometer study](../../Assimilation/Local_History/Stratification/) were known before this calculation. No thresholds, station coordinates, projection weights or simulation inputs were fitted.

## Observation support

1. Read the [paired Cairo records](../../../../../Observations/Cairo_Stations/Wind_Pairing/data/pairs.json) and the [later 48 labels](../../Assimilation/Local_History/data/new-hours.json). The latter replace only 24 missing pairs and supply a further 24 labels. The resulting 1,080 hours run from 1 November 00 CET through 15 December 23 CET. Speeds are m/s and direction is the clockwise bearing from geographic north of the wind's origin.
2. Assign label A to [A − 1 hour, A) in UTC during this standard-time period. The primary model window starts at 00 UTC on 3 December and ends at 00 UTC on 9 December, exclusive. It uses labels 3 December 01 through 9 December 00 CET. In the shift tests the model stays fixed and the observation is taken from the preceding or following row. Both flanks exist. Missing or calm directions never remove a valid speed.
3. Keep zero speeds and use a strict cutoff below 0.5 m/s. For direction require a measured bearing in (0°, 360°] and both speeds at least 0.5 m/s. Compare the shortest circular separation. The NW and SE checks use [270°, 360°] and [90°, 180°), respectively. Normalised absolute speed error is the sum of absolute differences divided by the sum of measured speeds. The signed bias uses model minus observation.
4. The OPAS capture on 20 December uses only the [documented feeds](https://opas.isprambiente.it/ws/). The ten receipts record full-response and reduced-row SHA-256 digests, exact UTC capture times, flags, row counts and ordered columns. Store only new pairs, contiguous runs of flags and the receipts. Reassemble 7,205 wind rows, including missing pairs, and compare the ten reduced-row hashes. The 696 common Mazzucca pairs have first-level flags on both channels. The final 25 NRT pairs carry the instrumental flag. The two calendar interpretations of 19 December overlap for 23 hours and must not be added together.

## Model support and independent checks

The [geometry code](scripts/fields.py) converts EPSG:4326 and EPSG:3003 to EPSG:32632 and tests the projection against a one-metre displacement towards true north. The geographic lookup uses the project coordinates to the millimetre. At Mazzucca the convergence is about −0.501°. The [registered mesh](../../../data/mesh.npz) supplies the cell centres and terrain corners. Average the four ground corners at each centre and interpolate to the station. The 5 m pixel comes from the earlier [exposure survey](../../Assimilation/Exposure/data/terrain.json).

The [surface extract](data/surface.json) contains two groups of 144 arrays of nine pairs. Each pair is the signed grid-east and grid-north velocity in m/s from the saved lowest layer. The nearest centre is (442500, 4914500) m. Read west to east in each row, from the southern row to the northern row, with 1 km spacing. The bilinear stencil uses zero-based indices 4, 5, 7 and 8. No extra vertical correction, temporal smoothing or scalar conversion is applied. Rotating the interpolated velocity into geographic axes reproduces the [original angular errors](../data/wind-check.json) within 0.000001°.

For any nonnegative weights summing to one, a scalar average of speeds cannot fall below their minimum. A vector average lies in the convex hull of the available velocity pairs. The [first implementation](scripts/check.py) tests whether the origin is enclosed using angular gaps. Otherwise it projects the origin onto all pairwise segments and takes the shortest distance. An independent Shapely construction measures the distance to the convex hull directly. The methods agree within 0.00000001 m/s for every case. Six synthetic examples, repeated after rotation, cover coincident points, cancellation, an interior origin, a zero, an exact threshold and a minimum between vertices.

For the three-hour comparison use 142 interior hours. A single observed calm is at an endpoint. Including the following hour is an optimistic diagnostic, unsuitable for forecasting. All vectors are expressed on the common UTM grid. Correcting each cell for its own meridian convergence moves any weighted average by at most 0.0013 m/s. This is smaller than the nearest distance of a calm-case minimum from the threshold. In the [results](data/results.json), `beyond_rounding` counts calms where even the minimum is at least 0.05 m/s above the reading. Half the last reported decimal is a sensitivity assumption. Instrument accuracy was unavailable.

## Optional source checks

Use the [parent replay](../README.md#reproduce-the-reductions) through `scripts/atmosphere_flow.py` to obtain the hourly fields. Set `work` to the continuous output containing `regional` and `L`. The first command below verifies all 288 file digests against [the projection ledger](../data/projections.json) and compares all 5,184 extracted components exactly. The second requires the original dated wind capture. Both options can be combined.

```sh
python3 -B scripts/check.py --native "$work"
python3 -B scripts/check.py --capture "$original_capture"
```

To collect a later snapshot in a new directory outside the checkout, use `python3 -B scripts/capture.py "$new_directory"` with curl installed. This is a rolling service. A later snapshot will differ from the dated capture. The archived full-response hashes are provenance records. The offline test verifies only the wind extracts reconstructed from the compact data.

The [thermal check](scripts/thermal.py) uses the [ICON winter station procedure](../../../WRF/Verification/ICON/README.md#replication) through `scripts/panels.py` and the [thermometer procedure](../../Assimilation/Valley_Weather/README.md#reproduce) through `scripts/thermometers.py`. Use the 2026 CSVs from those procedures. Set `temperatures` to the thermometer directory and `icon_cache` to the winter station cache.

```sh
python3 -B scripts/thermal.py "$temperatures" "$icon_cache/2026"
```

The script parses valid UTC hourly intervals in [Regione Liguria and ARPAL's SIRA archive](https://ambientepub.regione.liguria.it/SiraQualMeteo/script/PubAccessoDatiMeteo.asp). Direct decimal m/s and prevailing bearings must reproduce the published Dego and Cadibona [panel hashes](../../../WRF/Verification/ICON/data/panels.json) for all 1,080 slots each. Thermometer codes are ME00325 for Ferrania, ME00077 for Cairo and ME00075 for Montenotte Inferiore. The last common OPAS hour is 15 December 22 UTC in the original comparison. The first label of November in CET belongs to October in UTC. This leaves 1,079 paired hours. Compare the upper site strictly warmer than both lower sites, both lower sites strictly cooler than three hours earlier and both conditions together. Night is [20, 06) UTC. Results are descriptive, with no interpolation or fit. If a provider has revised a source, investigate the changed inputs before comparing scores.

The [package digests](data/checksums.json) cover five compact files. Run Python with assertions enabled. Use `--project` to specify the project root if the scripts are kept outside the published tree. The offline reduction, native extract and CSV checks were run with Python 3.13.5, NumPy 2.5.5, pyproj 3.8.0 and Shapely 2.2.0.
