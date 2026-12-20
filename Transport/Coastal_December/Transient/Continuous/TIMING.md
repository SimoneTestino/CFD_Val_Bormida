# Which hours decide a comparison between sites?

Protocol, 20 December 2026. A retrospective diagnostic. The [four-day station means](README.md), [field exchange](CROSS.md), [calm-hour results at Mazzucca](Mazzucca/) and individual event examples are known. The following temporal attribution was specified before computing these tables. No tracer solution or wind field changes.

## Endpoints

Use the four original, continuously emitting histories. Retain every one-hour mean from 5 December 00 UTC to 9 December 00 UTC exclusive, after 48 hours of conditioning. Address all three ARPAL sites, the lowest 20 m of the 1 km cell and a fixed 3 by 3 horizontal patch. Each calculation represents one passive tracer supplied at 1 g/s at either Ferrania or Cengio. Compare the two sites under each carrier separately. Keep the signs of the original samples and verify the corresponding means against the released assessment.

For each of those 12 contrasts report both means, the signed difference Ferrania minus Cengio, the absolute hourly differences and the signed contributions from each of the four dates. Report the smallest number of hours needed to account for half the **absolute** difference, and the share attributable to the six largest individual absolute contrasts. Order ties by UTC. This concentration of the contrast in time is not a health threshold. Report the sum of absolute contributions alongside the net to show cancellation.

Check whether the sign survives removal of any single calendar day, or any contiguous window of 6, 12 or 24 hours within the retained period, including those across midnight. Do not wrap the clock or repeat the solve. For every duration show both extremes, associated start times, number of reversals and number of possible windows. Preserve all 96 hours as the main result. A deletion only recomputes a descriptive mean. It leaves prior and later tracer histories intact, so it cannot mimic an outage. The overlapping windows are not independent trials or probabilities.

## Wind observations

Only Mazzucca has the paired wind channel in the three-site extract. Use all 96 hours there. Do not substitute temperatures or nearby anemometers for another receptor. Reproduce the primary wind speed convention and 144-hour control before attributing a single value. Compute, separately for both carriers, an exhaustive split of the 96 hours into:

* measured calm (speed strictly below 0.5 m/s), subdivided into detected and missed,
* measured non-calm with speed error at most 20%,
* measured non-calm with speed error above 20%.

Use the observed speed as denominator only in the two non-calm groups. A false calm belongs in the appropriate non-calm group. Within each group show measured and modelled speed, the number of hours, mean responses, signed contribution divided by all 96 hours and share of the total absolute contrast. Retain zero counts. Report the two main calm groups together for easy comparison. Recompute the split with observations one hour earlier and one hour later using measured endpoints, without moving any transport samples. Verify counts, exact partition and the arithmetic reconstruction of the unfiltered estimates. Report the split by known speed under a shared clock even if disagreeing with the run.

This concerns wind quality at the receptor during arrival. Wind at release or along the path can differ. The association cannot prove that a wind error caused a tracer error, determine its sign, measure the real increment from a future plant or make a validated subset out of coincident hours.
