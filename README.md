# Atmospheric dispersion in Val Bormida

How much can the choice of site change which monitoring station a plume reaches? We reconstruct the wind over the valley and the Ligurian coast, then release the same passive tracer at Ferrania and Cengio in separate OpenFOAM calculations. Both sites and the stack are study assumptions.

[Explore the air quality study](https://colivingliguria.pages.dev/library/environment/incinerator/quality?lang=en) · [Read the technical notebook](https://colivingliguria.pages.dev/library/environment/incinerator/handbook?lang=en) · [Quaderno in italiano](https://colivingliguria.pages.dev/library/environment/incinerator/handbook?lang=it) · [Open the Blender example](Publications/Ferrania_Crosswind_Figure/)

## What changes with the wind

Bragno is closer to Ferrania. Yet in the [two twelve-hour experiments](Transport/Coastal_December/Transient/), the larger contribution at Bragno comes from Cengio on 5 December 2026 and Ferrania on 8 December. The [continuous run](Transport/Coastal_December/Transient/Continuous/) allows earlier emissions to stay in the valley. Over the same final 96 hours, the two wind reconstructions agree on which site contributes more at Bragno and disagree at Mazzucca.

**One day can change the comparison.** At Bragno the Cengio release gives the larger daily mean on 5, 6 and 7 December under both reconstructions. The Ferrania release on 8 December contributes enough to reverse the four-day mean. The [hourly comparison](Transport/Coastal_December/Transient/Continuous/TIMING_RESULTS.md) shows how the result changes when the observation window moves.

**How typical were those winds?** The wind at Cadibona reached at least 5 m/s during 84 of 96 hours, compared with about 45% of the preceding December–November year. [Compare the wind distributions at 19 masts](Transport/Coastal_December/Transient/Continuous/CALENDAR_RESULTS.md).

Wind speed matters most here when ventilation is weak. Across six days, the reconstruction using earlier local observations detects just [**one of 68 calm hours at Mazzucca**](Transport/Coastal_December/Transient/Continuous/Mazzucca/), where readings were withheld. Its absolute speed error sums to **52%** of the observed speed sum. The experiment can test transport sensitivity. Estimating future annual concentrations or health effects would require additional evidence.

**What can we conclude?** In [31 of the calm hours on 5–8 December](Transport/Coastal_December/Transient/Continuous/COINCIDENCE_RESULTS.md) a windy pass and a sheltered valley floor coexisted. Neither reconstruction recognised those 31 calms. The [four-thermometer comparison](Transport/Coastal_December/Transient/Continuous/Thermometry/ICON_RESULTS.md) also finds that a small mean temperature error can hide missed events. The simulations show how the order of the sites can change with the weather and the period being averaged. They cannot establish a year-round ranking, a future concentration at a station or a health effect.

## Reproduce the comparisons

Run these two commands from the repository root with Python 3.10 or later. They need only the standard library and work offline.

```sh
python3 -B -S scripts/verify_findings.py
python3 -B -S -m unittest discover -s scripts/tests
```

The [audit](scripts/verify_findings.py) reconstructs the six-day wind comparison at Mazzucca, checks the hourly tracer balance and isolates the effect of changing the release separately from changing the valley wind. It also recomputes the [vehicle mass comparison](Observations/Stack_Scenarios/Traffic/) and [annual air indicators](Observations/Cairo_Stations/Annual_Context/). Add `--json` for the fifteen receptor contrasts, both sampling areas and a digest of every input.

The [neutral baseline](scripts/) has a separate check of the frozen inputs and 1,350 model vectors. Each study below lists its own inputs, assumptions, commands and checks. The [six-day station comparison](Transport/Coastal_December/Transient/Continuous/MATCHED.md) explains how the simulated tracer and the observed nitrogen oxides are put on the same mass and time basis.

| To investigate | Start here |
| --- | --- |
| Can a station be reproduced without its current reading? | [576 hours at three stations](Transport/Coastal_December/Transient/Assimilation/) · [288 further hours](Transport/Coastal_December/Transient/Assimilation/Post_Projection/) · [43 terrain surveys](Transport/Coastal_December/Transient/Assimilation/Exposure/) |
| Where does a hot jet travel in weak winds? | [Profiles 150 m from the stack](Transport/Coastal_December/Transient/Weak_Crosswind/) · [Numerical checks](Transport/Coastal_December/Transient/Weak_Crosswind/DESIGN.md) |
| Does the nearer site always give the higher response? | [Changing winds over twelve hours](Transport/Coastal_December/Transient/) · [Cell size and sampling](Transport/Coastal_December/Transient/TERRAIN_TEST.md) |
| How sensitive are the results to the grid? | [Terrain and transport at 1,000, 250 and 125 metres](Transport/Coastal_December/Transient/Nested/) |
| Can we compare the coke works and an incinerator? | [Three annual inventories for Cairo and a reference in Modena](Observations/Cairo_Stations/Cairo_Works/) |
| What does 1.27% mean at Bragno? | [Measured NOₓ and simulated tracer](Transport/Coastal_December/Transient/Nitrogen/) |
| Can this approach find a real plume? | [Bolzano, two measured releases](Observations/Bolzano_Transport/) · [Effect of extending the terrain](Observations/Bolzano_Transport/BOUNDARY.md) |
| When were local benzene concentrations higher? | [Paired hours at Cairo](Observations/Cairo_Stations/Wind_Pairing/) · [Annual background and health guidance](Observations/Cairo_Stations/Annual_Context/) |
| How many car journeys would emit the same mass? | [Published annual stacks, vehicle factors and conversion](Observations/Stack_Scenarios/Traffic/) |
| Regional terrain, river geometry and elevation sources | [Geography](Geography/) |
| Where did recorded calm hours become less frequent? | [Five matched calendars and three summers of hourly maxima](Transport/Coastal_December/Transient/Assimilation/Instrument_History/) |
| Does an annual average hide wind errors? | [Twelve months, nineteen instruments](Transport/Coastal_December/WRF/Verification/ICON/) · [Five later days and a cross-border comparison](Transport/Coastal_December/WRF/Verification/) |
| How accurate are the winds used for the regional tracer calculations? | [Network observations](Transport/Coastal_December/WRF/Network/) · [Four-day comparison](Transport/Coastal_December/WRF/) · [3-D tests and tracer fields](Transport/Coastal_December/Conditioning/) |
| Wind regimes, inlet conditions and comparison with anemometers | [Climatology](Climatology/) |
| Air-quality measurements and independent tracer experiments | [Observations](Observations/) |
| Heated releases and the reference industrial stack | [Thermal cases](Thermal/) |
| Crosswind dispersion and the two siting scenarios | [Transport](Transport/) |
| The numerical inputs behind a published figure | [Publications](Publications/) |
| Frozen station records, terrain inputs and the SQLite schema | [Data catalogue](data/) |
| Run the offline check or reproduce the baseline solves | [Baseline commands](scripts/) |

Simone Testino defined the research questions and reviewed the terrain geometry. The work was undertaken independently, with AI assistance. The [code licence](LICENCE-CODE) and [data licences and attribution](DATA-LICENCES.md) cover different parts of the repository.

For maintainers, read the [working guide](.system/ai/AI_GUIDE.md) and the [Cicerone workspace map](.system/ai/CICERONE.md).
