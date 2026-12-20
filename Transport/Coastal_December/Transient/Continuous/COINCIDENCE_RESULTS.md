# Wind at Cadibona during calm hours at Mazzucca

**At 22:00 UTC on 6 December 2026 a stretch of eleven hours began with wind at or above 5 m/s at the pass and below 0.5 m/s on the valley floor.** The two records measure different places. Even Dego, another inland site, stayed between 0.5 inclusive and 2 m/s exclusive in every one of the 35 calm hours at Mazzucca.

For the comparison we paired the original hourly speeds on 5–8 December after 48 hours of transport conditioning. All intervals are UTC, left endpoint included and right endpoint excluded. The first interval is clipped to the start of this window. These are counts of hours in spells, not independent trials.

| December 2026 | Calm at Mazzucca | At least 5 m/s at Cadibona | Same hour |
|---|---:|---:|---:|
| 5 | 8 | 24 | 8 |
| 6 | 2 | 24 | 2 |
| 7 | 14 | 24 | 14 |
| 8 | 11 | 12 | 7 |
| **Four days** | **35** | **84** | **31** |

The 31 hours fell in three runs, 5 December 00:00–08:00, 6 December 22:00 to 7 December 09:00, and 7 December 19:00 to 8 December 07:00. In these hours the pass exceeded the valley speed by 6.3–9.9 m/s, with a median difference of 8.4 m/s. No hour was calm at both sites. On 8 December Mazzucca remained calm for four more hours after the pass dropped below 5 m/s.

## What reached the simulated valley floor

We extracted speed at Mazzucca from the two wind fields actually used for the [continuous transport calculation](README.md). Mazzucca had been held out of both. The values below are means of the 31 paired hourly speeds, in m/s.

| Quantity | Mean speed | Calm hours |
|---|---:|---:|
| Observed at Mazzucca | 0.165 | 31 |
| Observed at Cadibona | 8.487 | 0 |
| ICON with local observations, sampled at Mazzucca | 1.208 | 0 |
| Regional WRF, sampled at Mazzucca | 2.575 | 0 |

Neither reconstruction identified a single calm hour in these three runs. This matters when using the reconstructed wind to interpret plume transport. The comparison does not give the sign or size of the concentration error. A smaller mean speed error alone would leave this question open.

## How much does the overlap tell us?

Given the two counts, at least 23 hours and at most 35 had to coincide. Independent random pairing with those fixed totals would have an expected overlap of 35 × 84 / 96 = 30.625 hours. The observed 31 describe the conditions under which the model failed. They cannot establish an association or prove an inversion. The [annual comparison](CALENDAR_RESULTS.md) shows that the pass reached 5 m/s much more often in this short window than in the reference year.

The [Mazzucca station](https://opas.isprambiente.it/str_dataview_station/1043) provides first-level data. We interpret its timestamp as the start of the CET hour and compare it with UTC times at the Ligurian masts. Reading the OPAS observation one hour earlier, on time and one hour later gives 31/36, 31/35 and 31/34 overlapping hours among calms. The matching times change. Across all six days the corresponding counts are 63/69, 64/68 and 63/67. The 5 m/s cut is a descriptive class boundary.

## Reproduction

[Comparison plan](COINCIDENCE.md) · [Paired counts and speed summaries](data/coincidence.json) · [Source checksums and row coverage](data/calendar-receipts.json) · [Continuous wind audit](WIND_AUDIT.md)

From this directory, the first command verifies the margins and missing hours for each of the 19 masts and replays the overlap and both model samples from the published Mazzucca record, pass intervals and archived vectors. The last command also requires the original 19 mast files under `$ICON_CACHE/2026/ME*.csv`. It authenticates the files and recomputes every paired table and speed difference.

```sh
python3 -B -S scripts/coincidence.py
python3 -B -S scripts/test_coincidence.py
python3 -B -S scripts/coincidence.py --capture "$ICON_CACHE"
```
