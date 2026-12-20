# Which reference wind is being compared?

This secondary check links [the wind carried into the tracer runs](../../Continuous/) to [the cooling experiment](DESIGN.md). The primary test at Mazzucca remains active buoyancy versus passive transport on the later block, on the masks defined in [the scoring protocol](EVALUATION.md). The coastal simulation ends on 9 December at 00 UTC. Its hours do not overlap that later test.

## Same place and clock

Compare three sites and both earlier intervals. After six hours of initialisation these run from 4 December 18 UTC to 5 December 18 UTC and from 7 December 18 UTC to 8 December 18 UTC. Stops are exclusive. Each site has 24 matched observations on each interval. Report the full interval first. Use day (06–18 UTC), night (18–06 UTC) and the original 12-hour tracer intervals to inspect mechanisms. Those subsets overlap and must never be added as independent evidence. These are operating hours chosen before this comparison. They cannot establish an annual frequency.

* At Mazzucca, use the same projected coordinates as the cooling study. Form bilinear weights at the actual location from the surrounding 1 km cell centres. Reconstruct the two signed grid components from the [nine-cell observations of the calculation](../../Continuous/Mazzucca/data/surface.json). Rotate the resulting vector back to true east and north **before** comparing bearings. Wind at this station was withheld from the coastal reconstructions. The clock ambiguity of the station feed is addressed separately in [the primary evaluation](EVALUATION.md).
* At Dego Girini and Cadibona, use the true east and north vectors from the [coastal projection record](../../Continuous/data/projections.json). The two series share the same coordinates and current-hour holdouts. One method uses earlier observations from these sites. Those sites test temporal reconstruction, while Mazzucca also tests transfer to a location outside that conditioning network.
* The fourth observation series at Saliceto–Bergalli consists of instantaneous samples and has no valid records for the two early intervals. Its later check remains separate.

## Quantities and limitations

Compare the three thermal integrations, their WRF parent and two coastal reconstructions. The coastal calculation assigns a single horizontal vector per hour. Use its magnitude for scalar error. The evolving flows use the time average of speed. Their mean vectors serve the vector and angle checks. These definitions can differ when a wind turns within an hour. All six series use one common set of hours for each metric. Bearing comparisons may consequently use fewer hours here than in the primary four-series analysis. Counts must accompany direction errors. Missing or calm directions never become a northerly wind.

The coastal methods also differ in forcing, spatial support, pressure projection and prior sensor history. A difference from either coastal method cannot be attributed to cooling alone. The comparison that isolates thermal feedback uses the active and passive arms on their shared grid. The insulated arm changes the ground flux.

## Reproduction

Run with Python 3.11 or later in this directory. The first command checks all 144 time labels and the two earlier tracer intervals against 12 published site-by-method comparisons. The tests inject faulty locations, contamination by a withheld site, shifted records, missing speeds and altered vectors. The last command requires the complete nine-run export and checks the matched results without network access.

```sh
python3 -B -S scripts/coastal_controls.py --references-only
python3 -B -S scripts/test_coastal_controls.py
python3 -B -S scripts/coastal_controls.py
```
