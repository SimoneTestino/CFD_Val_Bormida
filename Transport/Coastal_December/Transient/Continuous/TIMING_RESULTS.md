# One day can change the four-day comparison

[Study design](TIMING.md) · [Calculation](scripts/timing.py) · [Machine-readable results](data/timing.json) · [Main six-day experiment](README.md)

During 5–7 December, the Cengio release gives the larger daily mean at Bragno and Mazzucca under both wind reconstructions. On 8 December, Ferrania gives the larger mean at both. At Bragno that one day changes which source has the larger four-day contribution. At Mazzucca the size of the change depends on the wind reconstruction. This is a reason to include a range of weather patterns in a site comparison.

## The same four days, in order

Each entry is the Ferrania minus Cengio difference for a continuous supply of 1 g/s of passive tracer, in µg/m³. A positive entry means a higher concentration from Ferrania in the simulation. Each daily column averages 24 hours, UTC. The final column uses all 96 hours, following 48 hours of initialisation with the source on. The first reconstruction (R) is based on WRF and regional observations. The second (L) uses ICON-2I with previous readings at three other sites. Neither uses the local Mazzucca reading.

| Station cell | Wind | 5 Dec | 6 Dec | 7 Dec | 8 Dec | Four days |
| --- | :---: | ---: | ---: | ---: | ---: | ---: |
| Bragno | R | −0.0437 | −0.0476 | −0.0407 | +0.1925 | +0.0151 |
| Bragno | L | −0.0137 | −0.0086 | −0.0102 | +0.3034 | +0.0677 |
| Mazzucca | R | −0.0525 | −0.0537 | −0.0511 | +0.1213 | −0.0090 |
| Mazzucca | L | −0.0264 | −0.0186 | −0.0147 | +0.1379 | +0.0196 |
| Villa Sanguinetti | R | −0.0004 | −0.0005 | −0.0005 | +0.1021 | +0.0252 |
| Villa Sanguinetti | L | −0.0001 | −0.00004 | −0.00004 | +0.1321 | +0.0330 |

At Villa Sanguinetti, all six means per source during 5–7 December in each reconstruction are below the study's 0.001 µg/m³ reporting floor for ratios. The small negative signs describe the arithmetic only. The much larger 8 December response dominates the mean. At Bragno, L gives 0.3072 from Ferrania and 0.0039 from Cengio on 8 December. At Mazzucca, the 8 December differences are quite similar between the two reconstructions. The preceding three days contribute much more from Cengio under R. The [controlled exchanges](CROSS.md) test why the difference accumulates differently.

## How much weight does a single interval carry?

For each of 73 possible start hours, recalculate the mean after leaving out 24 successive hours of sampling. At Mazzucca 50 of these removals reverse the sign under R and 6 under L. The same check using the surrounding nine cells gives 49 and 8. At Bragno the corresponding counts are 12 and 2 in the central cell, 10 and zero in the nine cells. The time windows overlap. These are counts of sensitivity tests, with no frequency or confidence interpretation.

Half of the **sum of absolute hourly contrasts** at Bragno accumulates in 14 hours under R and 8 hours under L. At Mazzucca the counts are 17 and 10. Large contributions of opposite sign can cancel. The six largest hours, their dates, all four daily components, and the 6, 12 and 24 hour checks are in [the complete tables](data/timing.json). Removing a sample leaves the flow and previous emissions unchanged.

## Was the instrument calm when the contrast arrived?

Mazzucca recorded 35 calm hours in the last 96, part of the [68 recorded in the full 144](Mazzucca/). Of the 35, R misses all and L misses 34. Splitting the original mean by local wind gives the following signed contributions. Each sum uses 96 as denominator, including the hours outside that group as zero for the sum only.

| Wind | Measured calm | Measured non-calm | All hours |
| --- | ---: | ---: | ---: |
| R | −0.01247 | +0.00347 | −0.00901 |
| L | −0.00400 | +0.02356 | +0.01956 |

Rounding is applied after summation. The two reconstructions agree on the sign within each group. The balance between groups differs. The calm contribution remains negative under both one-hour shifts of the observed clock, and for the nine-cell average. The clocks, their two shifts and the additional speed-error split are retained together. The clock shifts leave the four-day mean unchanged.

Only Mazzucca supplies a paired wind record here. The station samples wind at one location, while the model averages tracer over a 1 km cell and a 20 m layer. The wind seen at arrival cannot tell us whether the plume followed the correct path. The experiment provides conditional contrasts for four days, with no observed release, chemical conversion, health estimate or annual ranking.

## Reproduction

From this directory, using Python 3.11 or newer, run the two commands below.

```sh
python3 -B -S scripts/test_timing.py
python3 -B -S scripts/timing.py
```

The check rebuilds the wind probe using the stored station coordinates at millimetre precision. It checks them against the independent geographic transformation, reproduces the six-day wind scores, pairs the four releases by time, carrier flux and mixing, and checks all 24 means and 12 differences. The [input series](../../../../Observations/Cairo_Stations/Wind_Pairing/data/pairs.json) comes from ARPAL via ISPRA OPAS at the first level of validation. The [station audit](Mazzucca/DESIGN.md) explains the clock convention.
