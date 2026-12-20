# Can the regional driver reproduce a measured cross-valley temperature contrast?

20 December 2026. Supplement to the continuous transport and three thermal experiments. The overlap of measured calms at Mazzucca with high speeds at the pass, and the previous temperature associations through 15 December, are already known. This follow-up compares the model's temperature field to the **thermometers**, before interpreting the momentum response. Do not select or recalibrate a wind field from these tests.

## Windows and measurements

Use four fixed SIRA thermometers, Ferrania (ME00325), Cairo Montenotte (ME00077), Montenotte Inferiore (ME00075) and Monte Settepani (ME00214). Read their SIRA location cards, preserving coordinates and elevation. Use accepted TEMPTRMWC0 hourly temperatures in °C, no gap filling. Retain the original 2026 capture through 15 December UTC. Request 3–18 December inclusive and compare every overlapping timestamp before joining. Report changes and missing data separately. Match Mazzucca winds from the same clock used for continuous transport. Repeat with the OPAS observation one hour earlier and one hour later. OPAS data are preliminary.

1. Reconstruct the 144 hourly pairs from 3 December 00 UTC through 9 December 00 UTC and, separately, the final 96.
2. Keep the two 24-hour assessment windows after spin-up that begin on 4 and 7 December at 18 UTC. These windows lie in the same early block.
3. Test the later 72 hours beginning on 15 December at 23 UTC. This is a separate period. The last 71 thermometer hours are outside the earlier archive. Report small counts without treating consecutive hours as replicates.

## Weather model

Use the actual WRF lower crops supplying temperature, wind and heat flux to the transport work. Check all 145 early and 79 later endpoint digests against the committed receipts. Project station coordinates to EPSG:32632. Interpolate the archived T2 field linearly inside a containing triangle. Average the two endpoint samples for each hour. Also report the start endpoint, the end endpoint, the average of endpoints sampled at the nearest grid centre and the occurrence of model cycle changes. Report the nearest-centre distance and WRF terrain minus station elevation. Retain the model's own elevations. No fitted lapse rate, height correction, displacement, temporal shift of weather or parameter search. The 2 m model diagnostic is a screen-level proxy, not the simulated potential temperature in the local mesh.

## Comparisons

- At each thermometer give paired count, means, bias, mean absolute error and root mean square error. Temperature differences use degrees Celsius. No relative error on temperatures in Celsius.
- Primary contrast follows the valley study. Subtract the warmer of Ferrania and Cairo from Montenotte Inferiore. A positive value means the latter is warmer than both. Report the sign table, errors in the contrast, the effect of using the Montenotte–Ferrania pair alone, the three sampling sensitivities and the results with no cycle change. The fourth site is a separate check on high terrain.
- For each sign pair count calms (speed below 0.5 m/s at Mazzucca), available readings and timing sensitivity. Keep modelled and measured signs separate. For the 96-hour sample describe separately the three already identified runs of calm with at least 5 m/s at Cadibona. Use the same observed runs at the nominal clock. Do not use temperature to infer the wind state when a measurement is missing.
- Temperatures at different places do not establish a vertical inversion above any one instrument. A missed contrast would limit the interpretation of a wind calculation driven by this analysis. Correct temperature alone would not demonstrate correct mixing or transport. These data are diagnostic and do not provide pollutant concentrations.
