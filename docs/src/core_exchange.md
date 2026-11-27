# Core leaf gas exchange

`LeafModel` holds three concrete components under `AbstractPhotosynthesis`,
`AbstractStomatalModel`, and `AbstractOxygenExchange`. State belongs to the caller.
Arrays, device selection, time integration, canopy transport, and soils are external.
See [the runnable example](https://github.com/RSFraLab/LeafPhotosynthesis.jl/blob/main/examples/core_exchange.jl) and its
[explicit settings](https://github.com/RSFraLab/LeafPhotosynthesis.jl/blob/main/examples/parameters/core_exchange.toml).

The short equilibrium script calls the production solver, oxygen budget, and
sensitivities. TOML parsing and parameter construction live in `examples/setup/`.
For time evolution, run [stomatal_response.jl](https://github.com/RSFraLab/LeafPhotosynthesis.jl/blob/main/examples/stomatal_response.jl).

## Worked light-to-dark example

```@raw html
<div class="leaf-app" data-leaf-app="figures" data-figures="conductance gas-exchange"></div>
<LeafCharts />
```

These plots use the illustrative TOML settings: 1800 s in light followed
by 1800 s of darkness, opening/closing timescales of 600/300 s, and a 1 s Euler step.
Dashed equilibrium curves are fully coupled solves for each forcing interval;
they are distinct from the instantaneous target driving the prognostic tendency.
The state is continuous at the light switch; fluxes may change immediately.
Net O₂ and CO₂ overlap for the chosen core stoichiometry and respiratory quotient
of one, not as a general constraint on all leaves. Leaf temperature and humidity
are held fixed. This is not an observed time-course fit or a Bonan 12.1 reproduction.

Each plot offers FP32/FP64 selection, data inspection and downloads; the
[example gallery](@ref gallery) shows all examples together. [Regeneration instructions](@ref gallery-reproduce).

## Stomatal targets and evolution

`BallBerry` and `Medlyn` implement `AbstractStomatalTarget`. Their inputs are net
assimilation, leaf-surface CO₂, pressure, and prescribed surface humidity (Ball–Berry) or
VPD (Medlyn); each law checks only the humidity driver it reads, and the other may be `NaN`.
Conductance is mol H₂O m⁻² leaf s⁻¹. The Medlyn slope uses Pa^½, not kPa^½. The Medlyn
H₂O/CO₂ ratio is not a parameter of `Medlyn`: `target_conductance(target, drivers, diffusion)`
reads it from the leaf's `SeriesDiffusion`, so the stomatal law and the diffusion path cannot
disagree. `ScaledStomatalTarget(target, scale)` wraps any linear target law
(`AbstractLinearStomatalTarget`: `BallBerry`, `Medlyn`, or another `ScaledStomatalTarget`)
to scale its assimilation-coupled `gain` [Pa mol H₂O (μmol CO₂)⁻¹] by the dimensionless
factor `scale = β ∈ [0, 1]` (representing, for example, a hydraulic water-stress factor):
`g = g₀ + β · gain · max(A_n, 0) / C_s`, where `gain` includes the unit factor `u⁻¹` and
pressure `P` converting `χ_s = C_s / P` to `C_s`. Its domain requires that the unscaled
`gain` times the assimilation rate `max(A_n, 0)` (the product the law forms, in the law's
units) be finite: inside that domain, `β` multiplies `gain` in one shared expression used by
both `target_conductance` and `equilibrium_gas_exchange`, a plain floating-point `β = 1` is
bitwise identical to `target` at both entry points (a `β` carried as a `Dual`, even with
zero tangent, takes the package's dual-number solve path, whose primal may differ in the
last bits), `β = 0` returns `g₀`, and derivatives with respect to `β` (including at a seeded
zero) follow the linear law. Outside that domain, derivatives are unspecified, an exact zero
primal `β` still returns `g₀` at both entry points (for valid drivers and diffusion), and a
non-finite scaled `gain` yields `NaN` in `target_conductance` / `stomatal_tendency` /
`leaf_tendencies` and `EquilibriumInvalidInput` in `equilibrium_gas_exchange`, so the direct
target and the solver never disagree. Humidity and diffusivity-ratio validation delegate to
`target`. Invalid `BallBerry` or `Medlyn` parameters throw an `ArgumentError` when
constructed (they are fixed parameters, set once on the host). Because `scale` (hydraulic
`β`) varies per leaf and per step, `ScaledStomatalTarget` stores any continuous scalar
without throwing; invalid scales outside `[0, 1]`, like invalid drivers, yield `NaN` (or
`EquilibriumInvalidInput` in the equilibrium solver).
Each law has an explicit minimum conductance; negative assimilation contributes
zero to its light-dependent opening term without clipping the carbon flux itself.

`SteadyStateStomata(target)` evaluates an instantaneous target. It does not by itself
solve the coupled equilibrium of assimilation, diffusion, and stomatal conductance.
Call `equilibrium_gas_exchange` for that closure, with an explicit `EquilibriumSolver`.
It uses safeguarded Newton or reference bisection and reports convergence, iterations,
and pressure/flux residuals. It supports minimum or quadratic limitation and signed
or clipped assimilation. See [equations and sensitivities](equilibrium_and_sensitivities.md).

`PrognosticStomata` exposes `(target - conductance) / timescale`. Opening and closing
timescales are independent parameters in seconds. This follows the first-order
framework in [Liu et al. (2024), Eq. 3](https://bg.copernicus.org/articles/21/1501/2024/).
The tendency does not advance or mutate `StomatalState`. The caller's integrator
must resolve the dynamics and target feedback; the example's Euler loop is illustrative.

`NoStomatalDynamics` skips target-law evaluation and returns zero tendency, retaining
the caller's prescribed conductance. It does not remove stomatal resistance.

## Analytical diffusion at known conductance

`SeriesDiffusion` specifies boundary-layer/mesophyll CO₂ conductances and the
H₂O/CO₂ stomatal diffusivity ratio, the package's only copy of that ratio. `gas_exchange` combines these resistances,
then solves the Rubisco and electron-limited supply–demand quadratics analytically.
Its supported biochemical choice is `MinimumLimitation` with `SignedAssimilation`.
Smooth co-limitation is supported in the iterative equilibrium solver, not silently
approximated by this analytical prescribed-conductance closure.

The reported CO₂ sites are distinct: leaf surface, intercellular space, and biochemical
site. Finite mesophyll resistance makes Ci different from Cc. The returned diffusion
residual compares supply and demand; tests also compare the analytic root with an
independent high-precision bracketed solution. Sub-compensation conditions retain
signed fluxes. Closed stomata (`gs = 0`) are supported where a steady state exists: in
light the sealed leaf reaches the CO₂ compensation point of the model (net assimilation
zero, respiration included), returned analytically. Only a leaf that respires on balance
(darkness, or light below the light compensation point) would need CO₂ storage; there no
steady state exists and every field is `NaN`.

`leaf_tendencies` assembles gas exchange, the current stomatal target/tendency, and
optional oxygen diagnostics. It implements the prescribed-conductance path needed
for prognostic stomata without an A–Ci fixed-point iteration. Humidity, VPD, leaf
temperature, and boundary-layer conductance are prescribed in this first core;
there is no humidity or energy-balance solve hidden inside it.

## Oxygen budget and explicit disabling

`CoreOxygenExchange` separates PSII gross production, photorespiratory uptake,
respiratory uptake, and net release. Its low-level input (`OxygenFluxInputs`) is realized
Rubisco carboxylation, Rubisco oxygenation, and respiratory CO₂ release, the same fluxes
the coupled method takes from the photosynthesis model, so both give the same budget for
the same fluxes. All fluxes are per leaf area;
net O₂ release is positive, whereas net CO₂ uptake is positive in photosynthesis.
The respiratory quotient is CO₂ released per O₂ consumed. Stoichiometric values
are explicit parameters; see [Gauthier et al. (2018)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5933133/).

Both methods compute the budget from carboxylation and oxygenation:
gross O₂ evolution is `vc + (o_po − c_po) vo` (`vc + vo` for the canonical 1.5 and 0.5,
two NADPH per carboxylation and per oxygenation), independent of the electron
stoichiometry of the photosynthesis model. Electrons beyond that NADPH demand (an
ATP-limited FvCB stoichiometry such as `e_c = 4.5`) are taken to return to O₂ without net
O₂ exchange. It derives realized turnover from the limiting biochemical capacity, not
from potential electron transport. This retains nonzero gross fluxes at the compensation
point without dividing by a vanishing net assimilation rate. With RQ = 1, net O₂ release
equals net CO₂ uptake for every valid electron stoichiometry; the tests check this
identity and the separate gross terms. Changing RQ changes that relation.

The adapter requires signed assimilation. A clipped sub-compensation curve cannot
provide the same carbon/oxygen budget. Gamma-star must match the prescribed O₂
level; a temperature response alone does not provide its oxygen dependence.
Alternative electron sinks, cyclic flow, oxygen-limited respiration, and internal O₂
transport/storage are outside this initial core.

`NoOxygenExchange` returns `nothing`, indicating an uncomputed diagnostic rather
than a physically zero flux. Dispatch omits the oxygen calculation entirely.
It is the default oxygen component; the user enables the budget explicitly.
