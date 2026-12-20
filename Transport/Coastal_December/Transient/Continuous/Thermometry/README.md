# Temperature in the weather field used for transport

The WRF weather input already contains a large temperature error in three spells when Mazzucca was calm and the Colle di Cadibona pass was windy. At Cairo Montenotte the measured mean during these hours was **−3.66 °C**. Sampling WRF at the thermometer gives **+2.93 °C**. Changing the grid sample or the way we average the hour leaves a warm error of **6.55 to 6.89 °C**. In the later 72 hours the signed error at Cairo is **−1.14 °C**. A fixed cooling correction would move this second result further from the observations.

These are temperature checks on the weather driving the calculation. The thermometer at Cairo is separate from the Mazzucca anemometer. The local solver transports potential temperature and responds to heat exchange. Its lowest grid layer and WRF's diagnostic two-metre temperature are different quantities.

The [independent ICON-2I temperature comparison](ICON_RESULTS.md) uses the same hours and sites. It recovers 16 of the first 17 warm upland hours but misses all ten in a later window, where the mean signed contrast error is just +0.02 °C.

## The same 31 hours

Use the [three observed periods](../COINCIDENCE_RESULTS.md) on 5–8 December 2026 UTC, irrespective of how either model performed. The columns in degrees Celsius are paired means and mean signed model error. Heights are metres above sea level.

| Thermometer | Site height | WRF ground | Observed °C | WRF °C | Error °C |
|---|---:|---:|---:|---:|---:|
| [Ferrania](https://ambientepub.regione.liguria.it/SiraQualMeteo/script_annali/StazioneCMIRL.asp?stazione=ME00325) | 358 | 471.5 | −2.98 | 1.49 | +4.48 |
| [Cairo Montenotte](https://ambientepub.regione.liguria.it/SiraQualMeteo/script_annali/StazioneCMIRL.asp?stazione=ME00077) | 388 | 434.5 | −3.66 | 2.93 | +6.59 |
| [Montenotte Inferiore](https://ambientepub.regione.liguria.it/SiraQualMeteo/script_annali/StazioneCMIRL.asp?stazione=ME00075) | 564 | 576.1 | −3.88 | 1.25 | +5.14 |
| [Monte Settepani](https://ambientepub.regione.liguria.it/SiraQualMeteo/script_annali/StazioneCMIRL.asp?stazione=ME00214) | 1,375 | 832.5 | 2.82 | 1.95 | −0.86 |

The three lower stations were colder than WRF, while the upland site showed a different sign on average. WRF represents Monte Settepani more than 500 m below its listed elevation. A close temperature match there could hide compensating errors. These sites are horizontally separated. They cannot establish a vertical temperature profile over Mazzucca. In particular, finer display or transport topography cannot repair the parent weather field by itself. Each column is rounded independently.

## When was Montenotte Inferiore warmer than both lower sites?

For each hour take Montenotte Inferiore minus the warmer of Ferrania and Cairo. Compare its sign with the same contrast sampled from WRF. A difference of zero belongs to the nonpositive group. The last column counts measured calm at Mazzucca among **all** hours, independently of WRF.

| Window | Hours | Both positive | Measured only | WRF only | Neither | Observed calm |
|---|---:|---:|---:|---:|---:|---:|
| 3–8 December | 144 | 0 | 17 | 0 | 127 | 68 |
| 5–8 December | 96 | 0 | 13 | 0 | 83 | 35 |
| 4 Dec 18 UTC, next 24 h | 24 | 0 | 6 | 0 | 18 | 14 |
| 7 Dec 18 UTC, next 24 h | 24 | 0 | 7 | 0 | 17 | 16 |
| 15 Dec 23 UTC, next 72 h | 72 | 7 | 3 | 20 | 42 | 8 |

The middle three rows are subsets of the six days. They must not be added together. The later comparison ends at 23 UTC on 18 December and contains different weather.

- **First six days.** Mazzucca recorded calm in all 17 measured positive-contrast hours. WRF missed all 17 contrasts, even though its mean error in the contrast was only +0.19 °C. Taking the nearest grid centre still misses 17. Taking the endpoint at the end of the hour recovers one. All 17 measured cases remain after omitting the six intervals crossing a weather-model cycle.
- **Later three days.** None of the ten measured positive-contrast hours coincided with the eight calm hours. Shifting the OPAS timestamp either way by one hour still gives zero coincidences. The later end of the shifted series loses one wind reading. At the nearest grid centres WRF recognises four of the ten contrasts and indicates thirteen more.
- **The 31 hours with a windy pass.** Nine hours have a positive measured contrast. The eleven-hour run beginning on 6 December at 22 UTC contains none. Even perfect knowledge of this contrast would leave most calm hours unexplained.
- **Changing the thermometer pair changes the test.** Using only Ferrania as the lower site in the six days, WRF captures 11 of 20 positive contrasts and introduces 12 more. The [earlier two-site diagnostic](../../Assimilation/Local_History/Stratification/) uses this other definition.

A small average difference can obscure completely missed events. The temperature discrepancy motivates an independent check of buoyancy and surface heat exchange. The change between periods also rules out using this one measured contrast as a general switch for calm wind.

## Inputs and verification

[Plan](PLAN.md) · [Thermometer receipts](data/receipts.json) · [WRF samples and interpolation weights](data/model.json) · [All comparisons](data/contrast.json)

The [regional service](https://ambientepub.regione.liguria.it/SiraQualMeteo/script/PubAccessoDatiMeteo13.asp) reports UTC. The SIRA files contain 1,536 accepted hourly temperatures from 3 to 18 December. All 1,248 readings through 15 December match the earlier archive. We retain the first source for the overlap. For OPAS, the working convention is the start of the CET hour with the same sensitivity checks as in the paired wind analysis.

Project station coordinates into EPSG:32632. Interpolate WRF T2 with the triangle containing each station and average the two hourly endpoints. Retain the native terrain, with no station fitting. The 145 original and 79 later snapshots are authenticated against the transport and thermal weather receipts. The time series of signs and calm classes reproduce the count tables offline. Absolute errors require the original SIRA files.

```sh
python3 -B -S scripts/check_screen.py
python3 -B -S scripts/test_screen.py
```

For full verification set PROJECT to the repository root, PRIOR to the [archived SIRA directory](../../Assimilation/Valley_Weather/), CACHE to the four new station cards and hourly CSVs, REGIONAL to the [six-day weather archive](../README.md), and LATER to the [later thermal archive](../../Nested/Cooling/). Use the same Python environment as for the coastal calculations. With a new CACHE, adding `--fetch` requests missing location cards and temperature files. A revised source needs review if the original receipts differ.

```sh
python3 scripts/capture_screen.py --project "$PROJECT" --prior "$PRIOR" --cache "$CACHE"
python3 scripts/screen_fields.py --regional "$REGIONAL" --later "$LATER"
python3 scripts/screen_test.py --project "$PROJECT" --prior "$PRIOR" --cache "$CACHE"
```
