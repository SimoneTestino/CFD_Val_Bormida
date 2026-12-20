# A limited-area thermal test

20 December 2026. These choices precede inspection of the new simulated station traces. This is a mechanistic sensitivity study on the [registered terrain](../DESIGN.md), with one-way WRF forcing. No measured station wind, later observation, chemical concentration or correction factor enters the flow calculation.

## Prognostic quantities

OpenFOAM v2512 advances a velocity vector, a face-volume flux, kinematic perturbation pressure and dry potential temperature in three dimensions. Incompressibility is a local approximation. The four-kilometre lid and forcing aloft buffer the valley. The approximation is most relevant in the lowest few hundred metres.

Let q = θ − 280 K, W and q* be the time-interpolated WRF targets, and K the positive [parent mixing diagnostic](../../scripts/boundary_layer.py), applied as an effective isotropic diffusivity for both momentum and heat. The equality of diffusivities is a turbulent Prandtl number of one. No turbulence is resolved explicitly at the surface.

- ∇·U = 0.
- ∂U/∂t + ∇·(U U) = −∇p + ∇·(K ∇U) + λ(W − U) − D U + b e_z.
- ∂q/∂t + ∇·(U q) = ∇·(K ∇q) + λ(q* − q) + S.

In the active and insulated arms b = 9.80665 (q − q̄(z,t)) / 285 in m/s². The horizontally uniform vertical variation in the reference potential temperature belongs to the reference hydrostatic pressure. The reference comes from averaging the parent columns at each absolute height, without reading the observations. Set b = 0 in the passive arm. The equation uses perturbation buoyancy and neglects humidity feedback, phase change, radiation inside the fluid, and Coriolis turning. This short-range model lacks a separately imposed synoptic pressure gradient.

The surface energy source is S = HFX A/(ρ cₚ Π V) in the bottom cells only. A is the horizontal area, V is actual cell volume, Π = (pₛ / 100000 Pa)^(287.05/1005), ρ = pₛ/[287.05 T₂ (1 + 0.61 q₂)] and cₚ = 1005 J/(kg K). WRF [HFX is positive upwards](https://github.com/wrf-model/WRF/blob/v4.3/Registry/Registry.EM_COMMON). Negative values cool the lowest layer. Set S = 0 in the insulated arm. WRF mixing is fixed in each matched experiment and can already reflect stratification. The intervention isolates feedback at the scale of the nest.

D is a bulk drag in the bottom cell, linearised at the previous horizontal speed and applied to the three velocity components. Its magnitude is |Uₕ| [0.4/ln(1+z/0.1 m)]² A/V for centroid height z above model ground. This neutral roughness assumption does not resolve buildings, trees or local surface changes.

## Forcing and boundaries

Use both endpoints of every analysed hour. Time-interpolate the target velocities, thermal state, diffusivity and heat flux between archived endpoints. This includes any parent model-cycle changes. Horizontal interpolation uses barycentric weights on WRF mass points. Interpolate the destaggered components in each donor column first. Use U10 and V10 at ten metres, then mass levels aloft. Use the actual staggered WRF heights for vertical velocity. Sample potential temperature and K by height above local ground, clamping below the first parent mass level. WRF [T + 300 gives potential temperature](https://www2.mmm.ucar.edu/wrf/site/documentation/users_guide/output.html). Rotate earth-east and north to the metric mesh axes.

The background relaxation time is three hours. A quadratic taper within three kilometres of each side and a second taper from 1,000 to 2,000 m above ground increase the relaxation rate. The strongest of these tapers sets an edge time of ten minutes. Lateral velocity and temperature use the adjacent WRF values. Subtract the same area-weighted average outward speed along all lateral normals to balance inflow and outflow. Log its magnitude. Ground and lid are impermeable, with slip apart from the ground drag term. Temperature has zero normal derivative on both. Pressure has zero normal derivative, with a single pressure reference. A projection removes initial mass imbalance.

## Checks and reporting

Implicit Euler and conservative first-order upwind fluxes favour stability. The terrain study already shows substantial sensitivity to the transport scheme. Use pressure corrections and non-orthogonality corrections. A nominal 20 s step and a 10 s check on representative hours are starting choices for stability tests. Adjust step, solver tolerances or correction count on numerical evidence before evaluation. Record final choices and failures.

For each hour retain the mean speed and vector, instantaneous endpoint, heat budget, continuity error and field extrema. Interpolate the component fields to each registered position before taking the magnitude. Compare the time average of magnitudes as primary, and the magnitude of the time average separately. Use the latter vector for direction. Keep first-level OPAS, OMIRL and point observations distinct. Keep spin-up, diagnostic and later periods separate. Use the [fixed comparison criteria](DESIGN.md). A good fit at one station cannot establish that the wind away from it or any plume trajectory is correct.
