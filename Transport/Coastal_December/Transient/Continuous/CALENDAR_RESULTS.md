# Which winds are represented on 5–8 December?

At the Colle di Cadibona pass the measured wind reached **5 m/s or more in 84 of the 96 hours** (87.5%). In the preceding December–November year that happened in **3,978 of 8,760 hours** (45.4%). In this four-day sample, 77 hours had both a wind of at least 5 m/s and a northwesterly origin. The pass tells us more about a windy spell than about the full distribution over a year.

At **Dego–Girini**, all 96 speeds are available and none is below 0.5 m/s. At the separate [Mazzucca station](TIMING_RESULTS.md) there were 35 reported calms on the same UTC grid under the working timestamp convention. Using a valley-floor instrument to describe another site can still miss a large part of the picture.

## Speed can look typical while direction does not

At Dego there were 45 hours with wind from the east at speeds of at least 0.5 but below 2 m/s, out of 89 classifiable hours. The corresponding annual count was 1,451 of 8,076. Seven speeds in the four-day block lacked a resolved direction. Even if none of these was easterly and every annual hour that could qualify did, the share over the block would be at least **46.87%** against at most **24.02%** over the year. For the upper bound we allow for 652 indeterminate bearings within that speed class and one missing speed, giving at most 2,104 hours out of 8,760.

The percentages below measure the **difference in the frequency of observed winds** between two periods. For example, 5.2% of the frequency at Dego would have to move between speed bands to match the annual distribution. When keeping the direction of origin as well, the minimum movement rises to 43.3%. These values say nothing by themselves about error in a simulated wind speed.

| Anemometer | Classified hours, block / year | Speed bands only | Speed and origin | Bounds including unclassified hours | Annual blocks closer than 5–8 Dec |
| --- | ---: | ---: | ---: | ---: | ---: |
| Dego–Girini | 89 / 8,076 | 5.2% | 43.3% | 32.6–47.7% | 229 / 264 |
| Colle di Cadibona | 96 / 8,628 | 42.1% | 46.2% | 45.3–46.8% | 285 / 362 |
| Savona–Istituto Nautico | 96 / 8,660 | 8.7% | 23.9% | 23.5–24.6% | 85 / 362 |

The classified hours and bounds refer to the joint classes. Speed uses all valid values, including those without a resolved direction. The bounds allow unresolved cases to take any class. The narrower calculation above refers specifically to easterlies in one speed band.

For the last column each earlier four-day block is compared with the rest of the same year, removing that block from the reference. If it is retained, the three counts become 231, 287 and 89. These are counts of overlapping blocks. Neither calculation gives a probability of a plume reaching a station.

## What changes in winter?

Against December 2025 through February 2026, the combined frequency difference is **24.8% at Cadibona** and **16.9% at Savona**. Both are below the median for four-day winter blocks in the respective records (28.4% and 28.5%). At Dego the difference is **48.5%**, above its winter median of 29.9%. One period can therefore be typical of winter on the coast yet unusual at the inland instrument.

The six-day version includes the two days used to initialise transport. The annual differences become 38.0% at Dego, 44.9% at Cadibona and 23.4% at Savona. Across the 19 masts, 12 have at least 90% joint coverage in both the four-day block and the reference year. Eight of those twelve have a larger difference than their own median four-day block. The [tables](data/calendar.json) retain the seven coverage failures with the exact denominators. No pooled rank or extrapolation to a typical annual plant contribution is justified. The [site contrasts](README.md) remain conditional on the weather simulated.

## Reproduction

[Protocol](CALENDAR.md) · [Observational input checks](data/calendar-receipts.json) · [Daily counts](data/calendar-days.json) · [All results](data/calendar.json) · [ARPAL data service](https://www.arpal.liguria.it/tematiche/meteo/servizi-agli-utenti.html) · [Regione Liguria archive](https://ambientepub.regione.liguria.it/SiraQualMeteo/script/PubAccessoDatiMeteo.asp)

The two observation panels have exactly matching speed, bearing and missing-value fields in 216 common UTC hours at each of 19 stations. The annual reference contains the 365 days starting 1 December 2025. The calculation uses UTC interval starts. Calm means less than 0.5 m/s in the [ARPAL glossary](https://www.arpal.liguria.it/component/flexicontent/56/2887.html). The source also contains codes 0 and −1 at speeds of 0.5 m/s or greater. Following the [wind archive rules](../../../../Climatology/), the bearing is unresolved for these records and a measured speed is retained. A bearing of 360° is treated as due north. No hardware diagnosis follows from a code alone.

Run these commands from this directory with Python 3.11 or later. No solver, network access or optional package is needed.

```sh
python3 -B -S scripts/weather_calendar.py
python3 -B -S scripts/test_weather_calendar.py
python3 -B -S scripts/test_calendar_csv.py
```

The first 365 rows per site in the daily file cover the year. The last six are 3–8 December 2026. Each row has 24 counts in total. The first two columns are missing speed and calm. Next are three speed bands without a bearing. The last 24 are eight origin sectors clockwise from north for each of the same three bands. The result file gives the labels, reference counts and accepted coverage for every sampling frame. The bounds are conservative under arbitrary missing values. They are not confidence intervals.

To verify directly from provider files, point the following command at a local archive with subdirectories `2025` (November–December 2025), `additional` (January–October 2026), and `2026` (1 November–15 December 2026). Each holds a CSV named for each station code, for example `ME00338.csv`. The [regional fetch procedure](../../WRF/Verification/ICON/) requests mean speed and prevailing bearing at hourly frequency. A new export may differ from the recorded hashes if the provider revises its series. The raw series remain with their provider.

```sh
python3 -B -S scripts/check_calendar_csv.py "$ICON_CACHE"
```

The independent reader checked 333,749 raw measurement rows across 57 original files, including dates outside the comparison used to check file boundaries. All 7,049 station-day histograms match. With NumPy and the [annual](../../WRF/Verification/ICON/data/annual-inputs.json) and [transport](../Assimilation/data/prior.json) arrays, an additional path checks the two prior data signatures and reconstructs the counts directly.

```sh
python3 -B scripts/daily_winds.py "$ICON_CACHE/additional/annual.npz" "$STAGE/panel.npz"
```
