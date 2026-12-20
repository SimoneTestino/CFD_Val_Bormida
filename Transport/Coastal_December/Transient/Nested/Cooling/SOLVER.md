# Numerical checks before the station comparison

The [initial specification](NUMERICS.md) describes the physics. This note records the final discretisation and the stability tests used to select it. No comparison against the withheld wind observations entered these choices. None of the early numerical trials was used to drive a public plume scenario.

## The lateral boundary

The normal flux on each vertical face follows the time-dependent WRF forcing, with one correction for the net imbalance over the four sides. Ground and lid have zero mass flux. For both velocity and potential temperature the code prescribes inflow values and extrapolates outflow values with zero normal gradient. The switch uses the sign of the preceding, already projected face flux used for advection. The new face fluxes are imposed before the pressure correction.

In the initial version, prescribing values on *all* lateral faces made the transported value at an outflow potentially different from the one inside its donor cell. At the start of the first diagnostic episode the passive calculation crossed its thermal bound in 32 steps of 20 s. With active buoyancy the largest vertical velocity at 1,200 s was about 24.7 m/s at the south-east corner. Using the inflow/outflow rule stopped this behaviour in the paired trial. The latter test still produced excessive motion at the upper boundary, motivating a separate balance test. Both changes apply to all arms.

The [advection tests](scripts/test_flow.py) use the actual terrain and a moving flow. With zero diffusion, no heat input and a field uniformly 1 K above the reference origin, the solution should remain constant. With a warm interior at 7 K and cold inflow at 1 K, all scalar values should remain within these bounds to the stated tolerance. [Results and flux checks](data/flow-controls.json).

## Hydrostatic support

Consider a resting fluid, spatially uniform potential temperature 2 K above the reference and no mixing, exchange or drag. Its pressure can balance the uniform upward acceleration. This is a manufactured equilibrium, not the weather in the valley. The correct wind is zero.

Applying the body force at cell centres separately from the pressure gradient created a spurious maximum speed of 6.69 m/s after 400 s, predominantly near the lid and ground. A small continuity error did not diagnose this defect. The final formulation uses the same face-normal difference for the height potential and the kinematic pressure. It reconstructs a **single residual force** in the cells after pressure correction. The discrete pressure of a hydrostatic rest state can then cancel the discrete buoyancy face by face, including on the prescribed-flux boundary.

With this change, the remaining maximum speed after 400 s was 0.179 m/s on a cold start. Resolving the non-orthogonal terms on the first pressure correction before accepting the initial velocity removed this artefact. The peak over the same trial then fell below 0.000003 m/s. The [rest test](scripts/hydrostatic.py) checks pressure relative to the exact solution after removal of its arbitrary constant. The [balance record](data/balance.json) includes the vertical residual by layer. This checks a special equilibrium. It says nothing about the fit to real observations.

## Pressure solver

OpenFOAM v2512 assembles the equations, the pressure matrix, explicit non-orthogonal terms, velocity corrections, boundary conditions and face fluxes. The pressure projection uses a preconditioned conjugate-gradient solve of the symmetric Neumann problem on the zero-mean subspace. The additive constant differs from the original single-cell reference. The pressure gradient is invariant to that choice.

The preconditioner averages face conductances within each layer, applies an orthonormal cosine transform in the two horizontal dimensions, solves the resulting tridiagonal vertical systems and transforms back. The iteration still applies the full spatially variable finite-volume matrix. It checks the mesh addresses, face adjacencies, positive coefficients, compatibility of the right-hand side and convergence. The target for the final correction is a maximum cell residual divided by cell volume of 10⁻⁹ s⁻¹. There is also a separate direct recomputation of continuity on the corrected face fluxes.

On six steps with the first real forcing, replacing the fast solve with OpenFOAM GAMG and a fixed pressure reference changed no velocity component by more than 0.00000009 m/s. Restarting midway and carrying U, potential temperature, pressure and every internal and boundary face flux changed the final velocity and temperature by less than 2 × 10⁻¹³ in their respective units. These checks complement the [five analytic controls](data/controls.json).

## Production choices

All arms use a 20 s implicit step, two velocity corrections and one pressure solve per correction, with the non-orthogonal term evaluated using the preceding pressure. A fresh start uses eight iterations to project the initial wind and ten on the first thermal correction. No reinitialisation occurs at hour boundaries. In each episode the seventh and nineteenth hours are repeated at 10 s from the same initial fields. The finer result does not feed back into the primary run.

The [integration driver](scripts/evolve_cases.py) reads only the weather archive and [station coordinates](data/locations.json). It samples each of the four neighbouring cells at every step. After bilinear interpolation it rotates vectors to true east and north, calculates the speed, then integrates using the trapezoidal rule. The parent comparison uses the unadjusted WRF 10 m vectors on the same lateral support. For its linearly interpolated wind we use a one-second trapezoidal rule independent of the CFD step. The three end-of-hour sounding levels are 10, 100 and 300 m above model terrain, clamped to the first centroid where necessary. Each row gives east, north, vertical velocity in m/s, potential temperature in K and diffusivity in m²/s. They are model diagnostics.

Storage checks and continuity controls precede acceptance of each hourly checkpoint. A maximum divergence above 2 × 10⁻⁸ s⁻¹, thermal residual above 2 × 10⁻⁵ relative to the sum of absolute budget terms, speed reaching 65 m/s, or potential temperature outside 210–360 K halts integration. The limits are broad numerical safeguards, not pass marks for wind validation. The separate [evaluation rules](EVALUATION.md) determine the latter.
