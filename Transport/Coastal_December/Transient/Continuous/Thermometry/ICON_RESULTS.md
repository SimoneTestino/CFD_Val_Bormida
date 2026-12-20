# Two weather inputs and the same four thermometers

**The smallest signed error can hide a timing failure.** Over a separate 72 hours in December, the ICON-2I mean error in a local temperature contrast is only **+0.02 °C**. The mean *absolute* error is **1.55 °C**. All ten hours with a measured positive contrast are missed. Twenty other hours are incorrectly classified as positive.

For each hour take the temperature at Montenotte Inferiore and subtract the warmer of Ferrania and Cairo. The readings are from different sites. A positive contrast alone does not demonstrate a vertical inversion or a calm at Mazzucca. Consecutive hours may be part of the same event.

| December 2026 UTC | Driver | Positive hours observed | Recognised | Missed | Additional positives | Bias °C | MAE °C |
|---|---|---:|---:|---:|---:|---:|---:|
| 3–8, 144 h | WRF | 17 | 0 | 17 | 0 | +0.19 | 1.33 |
| 3–8, 144 h | ICON-2I | 17 | 16 | 1 | 43 | +2.10 | 2.20 |
| 5–8, 96 h | WRF | 13 | 0 | 13 | 0 | +0.21 | 1.16 |
| 5–8, 96 h | ICON-2I | 13 | 12 | 1 | 14 | +1.66 | 1.82 |
| 15 at 23:00 to 18 at 23:00, 72 h | WRF | 10 | 7 | 3 | 20 | +0.72 | 1.29 |
| Same 72 h | ICON-2I | 10 | 0 | 10 | 20 | +0.02 | 1.55 |

The 96 hours form the tail of the 144, included to match the transport comparison. The last 72 are separate. At the nearest ICON coordinates, 16 of 17 hours are still recognised in the six days but additional positives rise to 53. In the later block, ICON still misses all ten measured positives when sampling either the beginning or end of the hour or the nearest grid coordinate. WRF has lower mean absolute error in the contrast in both periods, yet it misses every positive hour in the first.

## Temperatures when the pass was windy and Mazzucca calm

These are mean signed errors for the [same 31 hours](../COINCIDENCE_RESULTS.md) at the coordinates of the thermometers. Interpolation retains each model's native terrain. Heights in metres refer to the interpolated ground, not the height of the sensor.

| Site | Listed height | WRF ground | ICON ground | WRF error °C | ICON error °C |
|---|---:|---:|---:|---:|---:|
| Ferrania | 358 | 471.5 | 435.1 | +4.48 | +3.75 |
| Cairo Montenotte | 388 | 434.5 | 375.8 | +6.59 | +4.31 |
| Montenotte Inferiore | 564 | 576.1 | 658.9 | +5.14 | +6.31 |
| Monte Settepani | 1,375 | 832.5 | 1,056.0 | −0.86 | −0.09 |

Both regional weather products were too warm at each of the three lower sites on average during those hours. At Cairo, ICON ground is within 13 m of the listed elevation but the temperature error still exceeds four degrees. Vertical mismatch of the ground is only one part of the problem. The original plume experiment uses WRF for atmospheric mixing in both wind histories. The ICON temperature comparison tests another possible input. It does not change the transport calculation.

## Verification

[Analysis plan](ICON_PLAN.md) · [Paired weather and station checks](README.md) · [Model samples, digests and complete counts](data/icon.json) · [Earlier four-tile receipts](../../../WRF/Verification/ICON/data/thermal-inputs.json)

Use the [Open-Meteo archive](https://open-meteo.com/en/docs) for ItaliaMeteo ARPAE ICON-2I, field `temperature_2m` in degrees Celsius at the indicated hour. For each of 224 endpoints use the four enclosing grid coordinates, bilinear weights and the nearest coordinate separately. Average adjacent endpoints as in the WRF calculation. All required cells are over land with complete input. No lapse-rate adjustment or fit is applied. Chunk boundaries do not identify forecast cycles. We therefore omit the WRF-specific cycle comparison for ICON.

From this directory, the first two commands use only the published files. The third uses the same archives as [the WRF replay](README.md), Python dependencies from [the ICON study](../../../WRF/Verification/ICON/) and the five chunks 5197 to 5201. Add `--fetch` to obtain the extra chunk 5201 in a separate cache. Verify its digest before reusing a later download.

```sh
python3 -B -S scripts/check_screen.py
python3 -B -S scripts/test_other.py
python3 scripts/other_field.py --project "$PROJECT" --prior "$PRIOR" --cache "$CACHE" --regional "$REGIONAL"
```
