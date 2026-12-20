# Which winds do four days cover?

20 December 2026. This is a retrospective check on the choice of weather in the [continuous transport comparison](README.md). We already know that the ranking of the two sources can depend on one day. The method below is set before calculating these frequency differences. No new transport result, weather correction or emission weight will be inferred from them.

## Two time spans

Take the 96 hours of 5–8 December 2026 UTC as the primary sample. Repeat for 3–8 December inclusive, which also includes the two days used to initialise the tracer field. The independent calendar for the wind counts runs from 1 December 2025 at 00 UTC to 1 December 2026 at 00 UTC, end excluded. Compare separately with its first 90 days (December, January, February). The calendar is also used in existing wind studies, including model development. This check compares **measured winds with measured winds**. It is not a new independent test of model accuracy.

Keep all 19 first-party Ligurian network sites from the original wind study, including the three sites checked throughout, Dego–Girini, Colle di Cadibona and Savona–Istituto Nautico. Use the same validated start times, native speed and prevailing direction from the two input panels. Check the overlapping dates for agreement and report any differences before proceeding. No 365-day panel on this basis is available here for the separate Mazzucca or Piedmont feeds. Do not fill their absence using a substitute station.

## A difference in frequencies

Use one bin below 0.5 m/s, including measured zero. For faster hours, use the three speed bands [0.5, 2), [2, 5) and [5, ∞) m/s and the eight 45° meteorological directions of origin centred on N, NE, E, SE, S, SW, W and NW. The lower edge belongs to each sector, including the sector that straddles north. A missing speed has no bin. A missing bearing outside a calm is unclassified for joint and directional counts and keeps its known speed for speed-only comparisons. Repeat for speed alone and for direction including the calm bin. Classes summarise the readings and imply no atmospheric stability class.

Compare the two histograms using half the sum of absolute differences in their proportions (total variation). This is the minimum fraction to reassign to reproduce the other frequency distribution. It does not measure a percentage error in predicted speed. Report the most overrepresented and underrepresented bins, the reference mass absent in the sample and class counts. Recompute conservative bounds allowing unclassified hours to take any bin. If the known counts divided by **all** hours are a and b, the completed distance is at least max(0, sum(max(a,b)) − 1) and at most 1 − sum(min(a,b)). These bounds concern only missing readings.

Compare a station only when both periods have at least 90% usable hours, with coverage stated for every station. For context count the same-length uninterrupted blocks starting at every 00 UTC entirely in the reference calendar. Compare each block with its own calendar **excluding** the block, applying the identical coverage rule. Report how many distances are strictly smaller, tied or larger, and the median. Repeat with the whole calendar as a sensitivity check on the small overlap. No stations are pooled. Successive windows overlap, so the counts are descriptive and have no interpretation as probabilities or independent replications.

The comparison cannot recover unobserved vertical profiles, sequences of weather, dispersion or exposure. Nor does an annual histogram by itself say which of the scenarios would give the larger annual contribution at a receptor.
