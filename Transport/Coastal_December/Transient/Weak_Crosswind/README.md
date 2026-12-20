# Hot jet in weak crosswinds at 150 metres downwind

At a fixed section **150 m downwind of a hypothetical stack**, the flow at 1.5 m/s carries the tracer about 12 m higher in the second averaging window. The two profiles differ enough to reject a single steady handoff at that speed. This matters whenever the valley flow weakens. Using a smooth extension of a strong-wind curve would obscure the range of release heights in those periods.

[Study plan](DESIGN.md) · [Industrial geometry](../../../../Thermal/Industrial_Crosswind/) · [Valley transport](../Continuous/)

## What crosses the section

The height in the table is a signed flux-weighted mean over the 57 bands of the vertical plane. It is measured from the level floor beneath the stack. A taller value tells us where the hot jet crosses this particular plane. Ground exposure farther along the valley requires a separate transport calculation.

| External wind | First window | Second window | Change in mean | Sum of absolute profile differences | Two-window screen |
| --- | ---: | ---: | ---: | ---: | --- |
| [1.5 m/s](data/1.5ms.json) | 152.82 m | 164.48 m | +11.67 m | 0.345 | Fail |
| [2 m/s](data/2ms.json) | 136.63 m | 135.91 m | −0.72 m | 0.027 | Pass |
| [2 m/s, shorter steps](data/2ms-short.json) | 136.45 m | 135.71 m | −0.74 m | 0.028 | Pass |
| [3 m/s](data/3ms.json) | 96.58 m | 96.61 m | +0.04 m | 0.002 | Pass |

Differences are calculated before rounding. Both disjoint windows must satisfy tracer conservation, throughput, lid, backflow and scalar bounds. Profile agreement requires at most 5 m difference in mean height and a sum of absolute differences in the normalised mass shares below 0.10. The extra 2 m/s test reduces both the maximum time step and the maximum Courant number by half. Numerical repeatability applies to the tested grid and assumptions only.

## Sensitivity to time resolution

The two 2 m/s runs cover the same 300 seconds after adjustment. Halving the time controls changes the pooled height from 136.27 to 136.08 m. The sums of absolute differences in layer share are 0.00681 and 0.00768 in the two windows. At 3 m/s the transient mean differs from the steady calculation by 0.076 m and the layer profiles differ by 0.00355 on the same scale. The [paired controls](data/comparison.json) give the unrounded differences.

These comparisons support testing a distributed source between 2 and 3 m/s on this mesh. At 1.5 m/s the jet still changes between windows. The experiment leaves open whether a longer run would settle and how strongly the distribution depends on resolution and atmospheric stratification. The comparison with a station also needs a verified wind field between the source and that station.

## Geometry, time and mass

The two halls, 60 m stack and 800 m lid are the same as in the coarse steady control. The assumed stack conditions are 100,000 Nm³/h, 140 °C and 7.9 m/s. The air is at 10 °C. These are engineering scenarios. No surveyed facility geometry or emission rate for a proposed local installation is implied.

1. Generate the 96,360-cell mesh and reproduce the fields at steady iteration 800. Initialise the gas tag at zero in the domain and hold it at unity at the mouth.
2. Run the compressible, buoyant OpenFOAM v2512 solver with a passive mass fraction transported by the final PIMPLE mass flux. At each step the effective kinematic diffusivity is 1.5 × 10⁻⁵ m²/s plus the turbulent kinematic viscosity divided by 0.7. The tag is a marker of exhaust mass. It has no reactions, chemistry or toxicological response.
3. Define a nominal transit by 150 m divided by the imposed speed. Discard three transits for adjustment, then compare the following two pairs of transits. The wind at 2 m/s gives windows of 225–375 s and 375–525 s. These times belong to the numerical experiment. The release is continuous.
4. Integrate over actual time steps and keep signed tracer fluxes. Check the change of inventory plus the time-integrated net external flux, both over the full domain and from inlet to section. Inspect the sum of absolute step residuals so that errors of opposite sign cannot cancel. The net air flux is reported separately. The compressible air inventory can change during the run.

## Reproduction

The first two commands use only the standard library in Python 3.11 or later. They read the archived integrals, compare them across windows and test the decision logic on deliberately altered summaries. The third uses NumPy and tests integration on manufactured records.

```sh
python3 -B -S scripts/verify_windows.py
python3 -B -S scripts/test_verify_windows.py
python3 -B scripts/test_integrals.py
```

For a native rerun, source the OpenFOAM v2512 environment and run the following from this directory. The local installation must have the verified `buoyantPimpleFoam` source, wmake and the usual serial mesh utilities. Use a separate, empty scratch directory with over 5,000 MiB free. Keep access to the matching compiler, numerical libraries and reference cases for byte-level comparison.

```sh
project=$(git rev-parse --show-toplevel)
work=$(mktemp -d)
python3 -B scripts/build_solver.py "$work"
python3 -B scripts/trial.py "$project" "$work" --speed 2
python3 -B scripts/trial.py "$project" "$work" --speed 3
python3 -B scripts/trial.py "$project" "$work" --speed 1.5
python3 -B scripts/trial.py "$project" "$work" --speed 2 --half
python3 -B scripts/profile.py "$work"
```

[The compiler helper](scripts/build_solver.py) checks the source identity and inserts [the field setup](solver/createTag.H) and [the passive transport equation](solver/advanceTag.H) into a private build directory. It leaves the installed source unchanged. The solver is built under the OpenFOAM GPL-3.0-or-later terms. The repository supplies the hooks and diagnostics. The original OpenFOAM distribution provides the upstream implementation.

For a reviewed interruption only, [the restart helper](scripts/resume.py) retains the previous records and resumes from a specific written time. A fresh uninterrupted run can differ at roundoff level or have different file hashes. Preserve the archive. Review differences in the original inputs, section budgets and integrated profiles before accepting a new run.
