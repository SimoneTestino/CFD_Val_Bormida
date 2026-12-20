# Can interpolation recover the calm hours at Mazzucca?

[Six-day transport experiment](../) · [Method and checks](DESIGN.md) · [Results](data/results.json)

During 3–8 December 2026, the Mazzucca station reported **68 hours below 0.5 m/s**. The ICON-2I reconstruction with local history (L) identified one. In **63 of the 68 hours**, even the slowest possible weighted average of the four surrounding model vectors was too fast. This puts a limit on what a change of interpolation can achieve.

## Where the error occurs

Both fields leave out Mazzucca. L uses earlier readings at three other sites. The table gives horizontal speed in m/s. Bias is the model mean minus the observed mean.

| Observed state | Hours | Measured | L | L bias | Regional WRF |
| --- | ---: | ---: | ---: | ---: | ---: |
| Below 0.5 m/s | 68 | 0.143 | 1.150 | +1.007 | 2.633 |
| At least 0.5 m/s | 76 | 2.324 | 2.299 | −0.025 | 3.477 |

L overestimated all 68 low readings, including its one correct calm classification. They account for 70.6% of its total absolute speed error. In the other 76 hours L was high 38 times and low 38 times, with a mean absolute error of 0.375 m/s. A uniform reduction of wind speed would make the mean bias in those hours more negative.

The calm hours form five stretches of 10, 16, 15, 11 and 16 hours within the window. The first was already under way at the start. Only four of the 68 values are 0.4 m/s. There are seven zeros, 39 readings of 0.1, twelve of 0.2 and six of 0.3 m/s. The two values of exactly 0.5 m/s are outside the calm class. The hours in a stretch are correlated.

## Could averaging cancel the wind?

Two opposing winds can have a zero vector average even when both speeds are high. We let every available vector take any nonnegative weight, with weights summing to one. The distance from the origin to their convex hull is the smallest attainable speed. This deliberately gives interpolation more freedom than a real station sampler has. The counts below are **observed calm hours that remain unreachable**. The denominator is the number of observed calms with full support.

| Vectors allowed | L | Regional WRF |
| --- | ---: | ---: |
| Four surrounding cell centres, same hour | 63/68 | 68/68 |
| Nine nearby cell centres, same hour | 62/68 | 68/68 |
| Station interpolation at the previous, current and next hour | 64/67 | 65/67 |
| All nine cells over those three hours | 59/67 | 65/67 |

The three-hour comparison drops both end hours, including one observed calm. The point estimate for L also detects only one calm under either one-hour shift of the measurements. The bound applies to the saved first-layer vectors. It cannot rule out rapid fluctuations, vertical shear, local obstacles or wind patterns absent from the model. The six-day fields and plume remain unchanged.

## What was measured?

The [ISPRA station record](https://opas.isprambiente.it/str_dataview_station/1043) gives 44.38325° N, 8.28381° E and 343 m above sea level. The [OPAS network coordinates](https://opas.isprambiente.it/ws/rete_monitoraggio.json) agree within 0.6 m after projection. The [ARPAL report, table 1, PDF page 4](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-QA-2025-valbormida.pdf#page=4) places the 2025 speed and direction instruments at a nominal **10 m** at both Mazzucca and Bragno. The closest 5 m terrain pixel at Mazzucca is 338 m. The coastal grid gives 370.96 m for the ground and 380.96 m for its first layer at the same coordinates. A nominal 10 m above the listed station elevation would be 353 m, below that model ground. No vertical extrapolation through the terrain has been applied.

The [ARPAL hourly wind roses, figures B3 and B4, PDF pages 43–44](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-QA-2025-valbormida.pdf#page=43) show about 44.7% calm in 2023, 26.6% in 2024, 26.4% in 2025 and 24.4% in January–May 2026. Read the dates printed inside each panel. The first speed band starts at 0.5 m/s. Those summaries support the units and historical context. They supply neither the underlying hourly values nor a sensor starting threshold. [ARPAL's 2024 presentation, page 6](https://pm2024.iasaerosol.it/wp-content/uploads/2024/06/BiancaVallarino_29_5_24_PM2024.pdf#page=6) lists an additional sonic instrument for wind-selective aerosol sampling. Its relationship to the routine wind channel is unconfirmed.

The December 2026 instrument model, actual installation height, averaging algorithm, time window and low-speed response still need confirmation. The working convention assigns a CET label to the start of an hour. At the same station the [NO₂ comparison with EEA intervals](../../../../../Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/data/mazzucca-clock.json) supports the shared row label. The wind integration period may differ. The [station record and sources](data/station.json) keep the distinctions explicit.

## Is calm local to the valley floor?

During Mazzucca's 68 calm hours, Dego–Girini averaged 0.894 m/s and was calm once. Colle di Cadibona averaged 7.828 m/s and was never calm. These sites are 8.80 and 9.67 km away. At Bergalli, 8.50 km away, the [original comparison](../data/wind-check.json) has only three valid point observations, all on the evening of 8 December.

During the six days Mazzucca was calm in all 17 hours when Montenotte Inferiore was warmer than **both** Ferrania and Cairo. This condition missed 51 other calms. Its frequency of calm was 13/26 in November and 13/32 on the remaining observed December hours through 15 December 22 UTC. [Paired temperature and wind results](data/thermal.json) include cooling over three hours and a separate night subset. The sites are horizontally separated. The contrasts cannot establish a vertical inversion above Mazzucca.

A useful physical test would pair the existing 10 m record with a calibrated low-speed reference at the same exposure, a second wind level and a temperature profile. Archive sub-hourly components and speeds. Compare the hourly mean speed with the magnitude of the hourly mean vector. Withhold complete calm episodes and their recoveries when testing a model with resolved surface heat exchange and stable mixing. Check both weak and ventilated hours at the original sites before changing transport inputs.

## Data and reproduction

The [ARPAL feeds on ISPRA OPAS](https://opas.isprambiente.it/ws/) share 696 identical hourly speed and bearing pairs for 1043. Both feeds label those rows as first-level records. They describe the same instrument. Both lack wind for Bragno, Villa Sanguinetti, Carcare and Cengio–Rio Parasacco in this capture. This describes feed coverage only.

The [dated extract](data/observations.json) adds 72 first-level hours through 18 December 23 CET to the existing 1,080 hours. The complete series has 218 calms in 1,152 hours. A separate 25 provisional rows cover all of 19 December in either CET or UTC, with eight calms in each 24-hour window. No extension changes the six-day comparison. Data from ARPAL via ISPRA OPAS are used under [IODL 2.0](https://www.dati.gov.it/content/italian-open-data-license-v20). This is an independent analysis.

Run from this directory in the project using Python 3.11 or later with NumPy, pyproj and Shapely. The offline check uses the [nine-cell model extract](data/surface.json), the released station data and mesh. It does not need a solver, a network connection or original weather archives.

```sh
python3 -B scripts/check.py
```

[Detailed reproduction](DESIGN.md) covers the original fields, OPAS and SIRA checks. The simulations use ICON-2I from ItaliaMeteo and ARPAE via Open-Meteo, regional WRF from the University of Naples Parthenope and Ligurian network observations. See the [provider credits and terms](../../../../../DATA-LICENCES.md). The SIRA files, source PDFs and full atmospheric fields are excluded from this extract.
