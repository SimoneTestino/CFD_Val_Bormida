# Is cooling missing from the reconstructed valley wind?

20 December 2026. A diagnostic follow-up to the matched six-day and nested-grid experiments. This plan is recorded before the new runs. We already know that the original series missed almost every calm at Mazzucca. Its speed bias there on non-calm hours was small despite individual errors. We will not fit a global speed factor. A local change of sampling position or time cannot explain most of the missed calms.

## Questions

1. Can an evolving three-dimensional local flow driven by the archived weather reproduce the transition to weak winds at the valley floor? Do differences from a matched flow without buoyancy actually improve measured speed, direction and detection of low ventilation?
2. How much does applying sensible heat exchange at the ground change this comparison, holding the temperature and wind supplied at the edges constant?
3. Is any benefit stable on a later period, without giving the model the wind at any of the test sites? The second period was chosen for the availability of the next contiguous first-level release. The number of calm hours there was known from a coverage inquiry. No individual late-period errors or meteorological fields were used to design the solver.

## Fixed sample

Use grid C from the terrain study, 24 by 24 km, 250 m spacing, 13 layers. Keep the 100 m terrain smoothing and the 4 km a.s.l. lid. Use WRF weather only for forcing, sampled from the 30 by 32 crop. Exclude real-time local anemometers entirely from this experiment. No update to the 121 by 130 km transport fields follows automatically.

- Diagnostic pairs ending on 5 and 8 December 2026. Start at 12 UTC on the preceding day and run 30 hours. Discard the first six hours, then retain all 24. Compare the original 12-hour subperiods separately as context. Include the night from 18 to 06 UTC, the subsequent day from 06 to 18 UTC and all transitions. These two examples were already selected for the earlier study, so they cannot constitute a blind validation.
- Later block. Start on 15 December 2026 at 17 UTC. Exclude six hours as above. Evaluate from 15 December at 23 UTC up to 18 December at 23 UTC exclusive, 72 hours under the working CET starting-label assumption for OPAS. Preserve any gaps, quality flags and clock alternatives. Withhold all individual outcomes from the calculation. Check the original timestamps at the download stage.
- Primary low-wind site Mazzucca. Additional tests at Dego–Girini and Colle di Cadibona. Use the same coordinates, rotations and heights as the earlier study. Retain all available extra sites in the box more than one edge zone from its boundary, with their own coverage. Compare the exact hours shared between arms. Inspect at least ±1 h shifts separately at Mazzucca. Keep the nominal 10 m wind and the sampled height distinct.
- Reference estimates from the unmodified WRF wind, pressure-constrained histories where available and simple persistence of the previous station observation. Persistence uses extra information and serves as a separate benchmark. Report the two main six-day chains only where already observed. Their input networks differ.

## Matched interventions

A dry incompressible Boussinesq experiment on the existing OpenFOAM mesh. Advect potential temperature and velocity, impose the archived hourly evolution at the lateral boundaries, relax the upper flow and a lateral fringe towards the parent model, include ground drag, heat flux and an independently diagnosed diffusivity. Use a single pressure projection and consistent operators in every arm. Document relaxation, turbulence, boundary, timestep and initialisation choices in the numerical specification before comparing the station scores. Check the same time averages in every case.

- Passive. Advect temperature with the same ground flux and suppress only buoyancy in the momentum equation.
- Active. Couple buoyancy and the same ground heat flux.
- Insulated. Couple buoyancy but suppress only the ground heat flux. Temperature at inflow and mixing can still contain the parent model's surface influence. This test isolates an imposed flux within the nest, without removing regional effects of cooling.

Use the same initial conditions, pressure boundary treatment and prescribed mixing across the three. Preserve the forcing digests. Check isothermal rest, an analytical uniform relaxation and the sign and integral of a prescribed surface heating or cooling. Measure mass continuity after pressure correction, sensible heat balance, extrema, Courant number and numerical stability. Repeat representative steps at half the selected time step before interpreting an improvement. Failed runs, sensitivity and any deviations from this plan must remain visible.

## Criteria

The primary comparison is active minus passive on the later 72 hours at Mazzucca. Report speed nMAE (sum of absolute errors divided by the sum of observations), MAE in m/s, signed bias, vector error and shortest angular separation in degrees on a shared subset with resolved direction. Report the fraction of strictly positive measured hours within ±20% individually. Keep zeros in absolute and aggregate errors. For winds under 0.5 m/s report hits, missed hours, false alarms, onsets and recoveries with complete preceding pairs. Retain scores by site, day and night. Hourly values in the same night are dependent. Report episode counts alongside hour counts.

Do not infer predictive reliability from a pooled gain. A useful candidate must improve calm detection without increasing false alarms, improve speed, keep resolved direction and vector errors from worsening and show a gain beyond a single night. Assess each station against the project's 20% aggregate speed objective, with misses stated individually. Additional local and seasonal confirmation and a separate tracer test remain necessary before using a change in a concentration scenario.

## Physical context

[Rauchöcker et al. (2024)](https://doi.org/10.1002/qj.4644) motivate observing temperature and wind together during the formation of a cold pool. [Goger et al. (2024)](https://doi.org/10.1002/qj.4799) examine the importance of surface exchange and turbulence choices even on fine grids. Their valleys are different from Val Bormida. [WRF output definitions](https://www2.mmm.ucar.edu/wrf/site/documentation/users_guide/output_variables.html) and the [parent weather receipts](../../Continuous/data/atmosphere.json) define the forcing. WRF heat exchange is a model output. It does not establish that an inversion was measured locally.
