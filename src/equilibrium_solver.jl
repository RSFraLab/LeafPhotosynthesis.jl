"""
    AbstractEquilibriumMethod

Supertype for numerical root-finding methods used by [`EquilibriumSolver`](@ref),
kept independent of stomatal target physics.
"""
abstract type AbstractEquilibriumMethod <: AbstractLeafScalar end

"""
    Bisection()

Select bracketed bisection for independent reference equilibrium solves.
"""
struct Bisection <: AbstractEquilibriumMethod end

"""
    SafeguardedNewton(; bisection_interval)
    SafeguardedNewton(bisection_interval)

Select analytic Newton iteration safeguarded within a physical CO₂ bracket,
forcing a bisection step every `bisection_interval` (an integer `> 0`) iterations and
whenever a Newton trial step leaves the bracket.
"""
struct SafeguardedNewton <: AbstractEquilibriumMethod
    bisection_interval::Int
    function SafeguardedNewton(bisection_interval::Integer)
        bisection_interval > 0 || throw(ArgumentError("bisection_interval must be positive"))
        return new(bisection_interval)
    end
end
SafeguardedNewton(; bisection_interval::Integer) = SafeguardedNewton(bisection_interval)

"""
    EquilibriumSolver(; method, co2_atol, co2_rtol, flux_atol, flux_rtol, max_iterations)
    EquilibriumSolver(method, co2_atol, co2_rtol, flux_atol, flux_rtol, max_iterations)

Configure numerical tolerances and iteration limits for [`equilibrium_gas_exchange`](@ref).

`co2_atol` [Pa], `co2_rtol` [-], `flux_atol` [μmol CO₂ m⁻² leaf s⁻¹], and
`flux_rtol` [-] must be finite and nonnegative with at least one positive
CO₂ tolerance and one positive flux tolerance; `max_iterations` must be a positive integer.
"""
Base.@kwdef struct EquilibriumSolver{FT<:Real,M<:AbstractEquilibriumMethod} <: AbstractLeafScalar
    method::M
    co2_atol::FT
    co2_rtol::FT
    flux_atol::FT
    flux_rtol::FT
    max_iterations::Int
    function EquilibriumSolver{FT,M}(
        fields::Vararg{Any,6},
    ) where {FT<:Real,M<:AbstractEquilibriumMethod}
        s = new{FT,M}(continuous_fields(FT, EquilibriumSolver{FT,M}, fields)...)
        all(is_nonnegative, (s.co2_atol, s.co2_rtol, s.flux_atol, s.flux_rtol)) ||
            throw(ArgumentError("tolerances must be nonnegative and finite"))
        (is_positive(s.co2_atol) || is_positive(s.co2_rtol)) &&
            (is_positive(s.flux_atol) || is_positive(s.flux_rtol)) ||
            throw(ArgumentError("each residual needs a positive tolerance"))
        s.max_iterations > 0 || throw(ArgumentError("max_iterations must be positive"))
        return s
    end
end
EquilibriumSolver(
    method::AbstractEquilibriumMethod,
    co2_atol::Real,
    co2_rtol::Real,
    flux_atol::Real,
    flux_rtol::Real,
    max_iterations::Integer,
) = EquilibriumSolver{
    scalar_type(EquilibriumSolver, co2_atol, co2_rtol, flux_atol, flux_rtol),typeof(method),
}(method, co2_atol, co2_rtol, flux_atol, flux_rtol, max_iterations)

"""
    EquilibriumStatus

Enumerate non-throwing outcome codes returned by [`equilibrium_gas_exchange`](@ref):
- [`EquilibriumConverged`](@ref): both pressure and flux residuals satisfy `EquilibriumSolver` tolerances.
- [`EquilibriumIterationLimit`](@ref): `max_iterations` reached before meeting tolerances.
- [`EquilibriumPrecisionLimit`](@ref): floating-point bracket width exhausted before meeting tolerances.
- [`EquilibriumInvalidInput`](@ref): non-finite or out-of-domain parameters or environment inputs.
- [`EquilibriumInvalidBracket`](@ref): physical CO₂ bracket failed to straddle a finite root,
  or no steady state exists (net respiration with zero minimum conductance).
- [`EquilibriumStomataClosed`](@ref): zero minimum conductance and no open-stomata root; the
  solution is the closed-stomata limit at the CO₂ compensation point.
"""
@enum EquilibriumStatus::UInt8 begin
    EquilibriumConverged
    EquilibriumIterationLimit
    EquilibriumPrecisionLimit
    EquilibriumInvalidInput
    EquilibriumInvalidBracket
    EquilibriumStomataClosed
end

@doc """
    EquilibriumConverged

`EquilibriumStatus` value indicating that both CO₂ pressure and flux residuals
converged within solver tolerances.
""" EquilibriumConverged

@doc """
    EquilibriumIterationLimit

`EquilibriumStatus` value indicating that `max_iterations` was exhausted prior
to meeting solver tolerances.
""" EquilibriumIterationLimit

@doc """
    EquilibriumPrecisionLimit

`EquilibriumStatus` value indicating that floating-point roundoff prevented
further bracket contraction before tolerances were satisfied.
""" EquilibriumPrecisionLimit

@doc """
    EquilibriumInvalidInput

`EquilibriumStatus` value indicating invalid parameters, conductances, or
environmental forcing inputs.
""" EquilibriumInvalidInput

@doc """
    EquilibriumInvalidBracket

`EquilibriumStatus` value indicating that the physical CO₂ bracket did not
straddle a valid sign change, or that no steady state exists: with zero minimum
conductance, net respiration (darkness, or light below the light compensation point)
leaves no CO₂ at which assimilation balances a closed leaf.
""" EquilibriumInvalidBracket

@doc """
    EquilibriumStomataClosed

`EquilibriumStatus` value of a converged closed-stomata limit: the minimum conductance is
zero and no root with open stomata exists, so stomatal conductance is zero, net
assimilation is zero (to the flux tolerance) and `biochemical_co2` is the CO₂ compensation
point of the model, respiration included. [`is_valid`](@ref) is `true`.
""" EquilibriumStomataClosed

"""
    EquilibriumSolution{FT,X}
    EquilibriumSolution(exchange, stomatal_conductance, co2_residual, bracket_width,
        iterations, status)

Store the result of [`equilibrium_gas_exchange`](@ref) without allocation.

- `exchange::X`: the gas exchange at the solution, a NamedTuple with the fields of a
  [`gas_exchange`](@ref) result (carbon fluxes, `electron_transport` and the model's extra
  electron diagnostics, `surface_co2`, `intercellular_co2`, `biochemical_co2` [Pa], total CO₂
  `conductance` [mol CO₂ m⁻² leaf s⁻¹] and `diffusion_residual` [μmol CO₂ m⁻² leaf s⁻¹]).
- `stomatal_conductance`: the solved stomatal H₂O conductance [mol H₂O m⁻² leaf s⁻¹].
- `co2_residual` [Pa]: the pressure residual of the CO₂ balance; for the closed-stomata limit,
  the Newton estimate of the distance to the exact compensation point.
- `bracket_width` [Pa], `iterations` and `status` ([`EquilibriumStatus`](@ref)).

[`is_valid`](@ref) is `true` for `EquilibriumConverged` and `EquilibriumStomataClosed`; for
any other status every scalar of `exchange` is `NaN` (`EquilibriumInvalidInput`,
`EquilibriumInvalidBracket`) or the result is the best point found (`EquilibriumIterationLimit`,
`EquilibriumPrecisionLimit`).
"""
Base.@kwdef struct EquilibriumSolution{FT<:Real,X<:NamedTuple} <: AbstractLeafScalar
    exchange::X
    stomatal_conductance::FT
    co2_residual::FT
    bracket_width::FT
    iterations::Int
    status::EquilibriumStatus
    EquilibriumSolution{FT,X}(fields::Vararg{Any,6}) where {FT<:Real,X<:NamedTuple} =
        new{FT,X}(continuous_fields(FT, EquilibriumSolution{FT,X}, fields)...)
end
EquilibriumSolution(
    exchange::NamedTuple,
    stomatal_conductance::FT,
    co2_residual::FT,
    bracket_width::FT,
    iterations::Int,
    status::EquilibriumStatus,
) where {FT<:Real} = EquilibriumSolution{FT,typeof(exchange)}(
    exchange, stomatal_conductance, co2_residual, bracket_width, iterations, status,
)

@inline is_valid(s::EquilibriumSolution) =
    s.status == EquilibriumConverged || s.status == EquilibriumStomataClosed

# Domain of the water-vapour boundary rule and solver inputs.
@inline valid_water_boundary(::PrescribedLeafHumidity) = true
@inline valid_water_boundary(w::WaterVaporDiffusion) = is_positive_or_inf(w.boundary_water)

@inline closure_coefficients(target, env, d, ::PrescribedLeafHumidity) =
    stomatal_target_coefficients(target, env, d)
@inline closure_coefficients(target, env, d, ::WaterVaporDiffusion) =
    stomatal_uptake_coefficients(target, env, d)

# Domain of the solver inputs; `g0` is the target's minimum conductance. The humidity
# driver is checked per law (`valid_humidity`): the one the target does not read may be NaN.
@inline valid_equilibrium_inputs(env, d, water, target, g0) =
    valid_site(env) && is_nonnegative(env.absorbed_par) && is_positive(env.pressure) &&
    valid_stomatal_target(target) && valid_humidity(target, env.relative_humidity, env.vpd) &&
    valid_diffusion(d) && valid_water_boundary(water) && is_nonnegative(g0)

# The invalid solution has the shape of a valid one: the model's electron diagnostics are
# evaluated (at any CO₂) only for their names and types.
@inline function invalid_equilibrium(::Type{OutFT}, status, p, r, supply) where {OutFT}
    n = OutFT(NaN)
    _, transport, extras = electron_state(p, r, supply, n)
    exchange = invalid_result(OutFT, exchange_result(invalid_carbon(OutFT), transport, extras, n, n, n, n, n))
    return EquilibriumSolution{OutFT,typeof(exchange)}(exchange, n, n, n, 0, status)
end

# Closed-form stomatal H₂O conductance `g_sw` and its derivative `∂g_sw/∂C_c` at fixed
# biochemical-site CO₂ `C_c`, net assimilation `A_n`, `∂A_n/∂C_c`, and surface CO₂ `C_s`.
# All branches select on primal values and preserve exact ForwardDiff tangents.
@inline function solve_stomatal_conductance(
    ::Type{S}, ::AbstractLinearStomatalTarget, ::PrescribedLeafHumidity,
    env, g0, gain, assimilation, slope, surface,
) where {S}
    if exceeds(assimilation, zero(assimilation)) && !exact_zero_scalar(gain)
        gs = g0 + gain * assimilation / surface
        dgs = gain * slope * env.ambient_co2 / surface^2
        return S(gs), S(dgs)
    end
    return S(g0), zero(S)
end

@inline function solve_stomatal_conductance(
    ::Type{S}, ::BallBerry, water::WaterVaporDiffusion,
    env, g0, alpha, assimilation, slope, surface,
) where {S}
    if !(exceeds(assimilation, zero(assimilation)) && !exact_zero_scalar(alpha))
        return S(g0), zero(S)
    end
    k = alpha * assimilation / surface
    dk = alpha * slope * env.ambient_co2 / surface^2
    gb = water.boundary_water
    ha = env.relative_humidity
    if isinf(primal_scalar(gb))
        return S(g0 + k * ha), S(dk * ha)
    end
    isinf(primal_scalar(k)) && return S(k), zero(S)
    # Quadratic for x = g_sw - g0 >= 0: x^2 + (g0 + g_bw - k) x - k (g0 + g_bw h_a) = 0.
    # The primal scale s = max(g0, g_bw, k) cancels identically in x and dg_sw/dk,
    # keeping intermediates bounded while preserving exact ForwardDiff derivatives.
    two = one(S) + one(S)
    s = primal_scalar(primal_max(primal_max(g0, gb), k))
    inv_s = inv(s)
    a_s = g0 * inv_s + gb * inv_s
    k_s = k * inv_s
    h_num = g0 * inv_s + (gb * inv_s) * ha
    b_s = (a_s - k_s) / two
    c_s = k_s * h_num
    disc = b_s * b_s + c_s
    r_s = exceeds(disc, zero(disc)) ? sqrt(disc) : zero(disc)
    x = if exceeds(zero(b_s), b_s)
        s * (r_s - b_s)
    elseif is_zero(b_s) && is_zero(c_s)
        zero(S)
    else
        k * h_num / (b_s + r_s)
    end
    dgs_dk = is_zero(r_s) ? zero(S) : (x * inv_s + h_num) / (two * r_s)
    return S(g0 + x), S(dgs_dk * dk)
end

@inline function solve_stomatal_conductance(
    ::Type{S}, p::Medlyn, water::WaterVaporDiffusion,
    env, g0, alpha, assimilation, slope, surface,
) where {S}
    if !(exceeds(assimilation, zero(assimilation)) && !exact_zero_scalar(alpha))
        return S(g0), zero(S)
    end
    k = alpha * assimilation / surface
    dk = alpha * slope * env.ambient_co2 / surface^2
    gb = water.boundary_water
    da = env.vpd
    if isinf(primal_scalar(gb)) || is_at_most(da, p.vpd_floor)
        psi = medlyn_sensitivity(p, env)
        return S(g0 + k * psi), S(psi * dk)
    end
    if exact_zero_scalar(p.slope)
        return S(g0 + k), S(dk)
    end
    isinf(primal_scalar(k)) && return S(k), zero(S)
    # Unfloored quadratic u^2 - m u - H = 0 for u = sqrt(g_sw + g_bw) > 0, with
    # H = g0 + k + g_bw > 0 and m = k g1 / sqrt(D_a g_bw) >= 0; g_sw = g0 + k + m u.
    two = one(S) + one(S)
    a = g0 + k
    m = (k / sqrt(gb)) * (p.slope / sqrt(da))
    half_m = m / two
    h_scale = primal_scalar(primal_max(primal_max(g0, k), gb))
    s = max(primal_scalar(half_m), sqrt(h_scale))
    inv_s = inv(s)
    hm_s = half_m * inv_s
    h_s = (g0 * inv_s + k * inv_s + gb * inv_s) * inv_s
    r_s = sqrt(hm_s * hm_s + h_s)
    u = half_m + s * r_s
    gs_unfl = a + m * u
    ds = da * boundary_vapor_fraction(gs_unfl, gb)
    if is_finite(gs_unfl) && exceeds(ds, p.vpd_floor)
        psi = one(S) + p.slope / sqrt(ds)
        dgs_dk = (one(S) + hm_s / r_s) * psi
        return S(gs_unfl), S(dgs_dk * dk)
    end
    psi_floor = one(S) + p.slope / sqrt(p.vpd_floor)
    return S(g0 + k * psi_floor), S(psi_floor * dk)
end

# Return pressure residual, derivative, g_sw, surface CO₂, and total resistance.
@inline function equilibrium_residual(co2, p, r, electrons, env, d, base, water, g0, coeff)
    S = typeof(co2)
    assimilation, slope = assimilation_and_slope(
        r, co2, env.oxygen, electrons,
        p.stoichiometry, p.limitation, p.assimilation_sign,
    )
    conversion = env.pressure / d.mole_to_micromole
    flux = assimilation * conversion
    surface = env.ambient_co2 - flux / d.boundary_co2
    if exceeds(assimilation, zero(assimilation)) && is_at_most(surface, zero(surface))
        # Boundary supply is already insufficient even at infinite stomatal
        # conductance. This is a negative bracket endpoint, never a physical root.
        resistance = inv(d.boundary_co2) + inv(d.mesophyll_co2)
        residual = env.ambient_co2 - co2 - flux * resistance
        return (; residual = S(residual), derivative = S(-one(co2) - slope * conversion * resistance),
            assimilation, gs = S(g0), surface, resistance = S(resistance), physical = false)
    end
    gs, dgs = solve_stomatal_conductance(S, base, water, env, g0, coeff, assimilation, slope, surface)
    resistance = inv(d.boundary_co2) + d.diffusivity_ratio / gs + inv(d.mesophyll_co2)
    residual = env.ambient_co2 - co2 - flux * resistance
    derivative = -one(co2) - slope * conversion * resistance + flux * d.diffusivity_ratio * dgs / gs^2
    return (; residual = S(residual), derivative = S(derivative), assimilation, gs, surface,
        resistance = S(resistance), physical = true)
end

@inline function equilibrium_resolved(e, co2, env, d, solver)
    e.physical && isfinite(e.residual) || return false
    supply = (env.ambient_co2 - co2) / e.resistance * d.mole_to_micromole / env.pressure
    flux_error = e.residual / e.resistance * d.mole_to_micromole / env.pressure
    return is_at_most(abs(e.residual), solver.co2_atol + solver.co2_rtol * max(abs(env.ambient_co2), abs(co2))) &&
        is_at_most(abs(flux_error), solver.flux_atol + solver.flux_rtol * max(abs(e.assimilation), abs(supply)))
end

# Zero-cost no-op on hardware floats; on dual scalars, three safeguarded Newton
# updates apply the implicit function theorem (-df/dθ / (df/dCc)) to machine
# precision for both gradients and Hessians, even at coarse primal tolerances.
@inline polish_equilibrium_tangent(co2::S, lo, hi, p, r, supply, env, d, base, water, g0, coeff, status) where {S<:AbstractFloat} = co2
@inline function polish_equilibrium_tangent(co2::S, lo, hi, p, r, supply, env, d, base, water, g0, coeff, status) where {S<:Real}
    status == EquilibriumConverged || return co2
    lo_p = primal_scalar(lo)
    hi_p = primal_scalar(hi)
    x = co2
    for _ in 1:3
        e = equilibrium_residual(x, p, r, supply, env, d, base, water, g0, coeff)
        (e.physical && isfinite(e.residual) && isfinite(e.derivative) && !iszero(primal_scalar(e.derivative))) || break
        cand = S(x - e.residual / e.derivative)
        (isfinite(cand) && lo_p <= primal_scalar(cand) <= hi_p) || break
        x = cand
    end
    return x
end

# Assemble the solution at `co2`; outside the model's electron domain the solve is invalid.
@inline function equilibrium_result(
    ::Type{OutFT}, co2, p, r, electrons, supply, env, d, base, water, g0, coeff, width, iterations, status,
) where {OutFT}
    co2_s = OutFT(co2)
    valid, transport, extras = electron_state(p, r, supply, co2_s)
    valid || return invalid_equilibrium(OutFT, EquilibriumInvalidInput, p, r, supply)
    e = equilibrium_residual(co2_s, p, r, electrons, env, d, base, water, g0, coeff)
    carbon = typed_result(OutFT, carbon_assimilation(
        r, co2_s, env.oxygen, electrons, p.stoichiometry, p.limitation, p.assimilation_sign,
    ))
    conductance = OutFT(inv(e.resistance))
    flux_residual = e.residual * conductance * d.mole_to_micromole / env.pressure
    intercellular = co2_s + carbon.net_assimilation * env.pressure / (d.mole_to_micromole * d.mesophyll_co2)
    exchange = typed_result(OutFT, exchange_result(
        carbon, transport, extras, e.surface, intercellular, co2_s, conductance, flux_residual,
    ))
    # The solution constructor converts the solver scalars to OutFT.
    return EquilibriumSolution{OutFT,typeof(exchange)}(exchange, e.gs, e.residual, width, iterations, status)
end

@inline midpoint(lo, hi) = lo + (hi - lo) / (one(lo) + one(lo))
@inline strictly_between(x, lo, hi) = exceeds(x, lo) && exceeds(hi, x)
@inline equilibrium_step(::Bisection, x, e, lo, hi, iteration) = midpoint(lo, hi)
@inline function equilibrium_step(method::SafeguardedNewton, x, e, lo, hi, iteration)
    candidate = x - e.residual / e.derivative
    return iteration % method.bisection_interval != 0 && isfinite(candidate) &&
        strictly_between(candidate, lo, hi) && primal_scalar(candidate) != primal_scalar(x) ?
        oftype(x, candidate) : midpoint(lo, hi)
end

"""
    equilibrium_gas_exchange(photosynthesis, SteadyStateStomata(target), environment,
        diffusion, water, solver, excitation=BroadbandExcitation(), initial_co2=nothing)
    equilibrium_gas_exchange(leaf, environment, diffusion, water, solver,
        excitation=BroadbandExcitation(), initial_co2=nothing)
    equilibrium_gas_exchange(photosynthesis, SteadyStateStomata(target), environment,
        diffusion, solver, excitation=BroadbandExcitation(), initial_co2=nothing)
    equilibrium_gas_exchange(leaf, environment, diffusion, solver,
        excitation=BroadbandExcitation(), initial_co2=nothing)

Solve coupled steady-state C3 assimilation ([`C3Photosynthesis`](@ref) or
[`CytochromePhotosynthesis`](@ref)), series CO₂ diffusion, and Ball–Berry or Medlyn
stomatal conductance (optionally gain-scaled with [`ScaledStomatalTarget`](@ref)) at
prescribed leaf temperature and humidity.

`water` selects the humidity boundary condition:
- `water::WaterVaporDiffusion`: `environment.vpd` is the leaf-to-air deficit
  ``D_a = e_i - e_a`` [Pa] and `environment.relative_humidity` is ``h_a = e_a / e_i``
  outside the boundary layer (``e_i`` saturated at leaf temperature, ``e_a`` ambient air).
  Steady water flux through stomata (`g_sw` [mol H₂O m⁻² leaf s⁻¹]) and boundary layer
  (`g_bw = water.boundary_water` [mol H₂O m⁻² leaf s⁻¹]) in series gives leaf-surface
  deficit ``D_s = D_a g_{bw} / (g_{sw} + g_{bw})`` and surface relative humidity
  ``h_s = (g_{sw} + g_{bw} h_a) / (g_{sw} + g_{bw})``, solved together with surface CO₂
  ``C_s`` inside the single bracketed solve in `biochemical_co2` (`C_c` [Pa]) without nested
  iteration.
- `water::PrescribedLeafHumidity` (also selected when `water` is omitted):
  `environment.vpd` and `environment.relative_humidity` are already leaf-surface drivers
  ``D_s`` and ``h_s`` (for example from gas-exchange chamber data).

**Closed-form stomatal elimination and uniqueness.** At a trial `C_c` with positive net
assimilation ``A_n > 0`` [μmol CO₂ m⁻² leaf s⁻¹] and surface CO₂ ``C_s > 0`` [Pa], let
``k = \\beta \\alpha A_n / C_s`` [mol H₂O m⁻² leaf s⁻¹] be the uptake factor with
water-stress scale ``\\beta ∈ [0, 1]`` acting on the whole gain above ``g_0`` (``\\alpha =
g_1 u^{-1} P`` for [`BallBerry`](@ref), ``\\alpha = r u^{-1} P`` for [`Medlyn`](@ref)):
- **Ball–Berry** ``g_{sw} = g_0 + k (g_{sw} + g_{bw} h_a) / (g_{sw} + g_{bw})`` is the
  quadratic ``x^2 + (g_0 + g_{bw} - k) x - k (g_0 + g_{bw} h_a) = 0`` in
  ``x = g_{sw} - g_0 ≥ 0``. Its constant term is nonpositive (strictly negative whenever
  ``g_0 > 0`` or ``h_a > 0``), so its two roots have opposite signs and there is a unique
  root ``x ≥ 0`` (at ``g_0 = h_a = 0``, the limit ``g_0 → 0^+`` selects
  ``x = \\max(k - g_{bw}, 0)``).
- **Medlyn** ``g_{sw} = g_0 + k (1 + g_1 / \\sqrt{\\max(D_s(g_{sw}), D_{\\min})})`` defines
  ``F(g_{sw}) = g_{sw} - g_0 - k (1 + g_1 / \\sqrt{\\max(D_s(g_{sw}), D_{\\min})})`` on
  ``[g_0, ∞)``. On the unfloored branch ``D_s > D_{\\min}``, substituting
  ``u = \\sqrt{g_{sw} + g_{bw}} > 0`` gives the quadratic ``u^2 - m u - H = 0`` with
  ``m = k g_1 / \\sqrt{D_a g_{bw}} ≥ 0`` and ``H = g_0 + k + g_{bw} > 0``; because ``-H < 0``,
  it has a unique positive root ``u = m/2 + \\sqrt{(m/2)^2 + H}`` and ``g_{sw} = g_0 + k + m u``.
  Globally, ``F`` is continuous and convex on ``[g_0, ∞)`` — strictly convex where
  ``D_s > D_{\\min}`` (``F''(g_{sw}) = m / (4 (g_{sw} + g_{bw})^{3/2}) > 0``) and linear
  with unit slope ``≥ F'(g_{\\mathrm{switch}}^-)`` where ``D_s ≤ D_{\\min}`` — with
  ``F(g_0) < 0`` and ``F(g_{sw}) → +∞`` as ``g_{sw} → ∞``, so the root ``g_{sw} > g_0`` is
  unique across both branches, and lies on the unfloored branch if and only if the unfloored
  root satisfies ``D_s > D_{\\min}``.

**Dew (`e_a > e_i`).** For [`Medlyn`](@ref), finite negative `vpd` (`D_a < 0`) is accepted
and gives ``D_s ≤ 0 < D_{\\min}``, which floors at `vpd_floor` (`D_min`); no dew
condensation is modeled. For [`BallBerry`](@ref), `relative_humidity` must lie in `[0, 1]`
(saturated callers pass `1`, giving ``h_s = 1``; values above `1` return
[`EquilibriumInvalidInput`](@ref)).

`biochemical_co2` (`Cc`) is solved inside a physics-derived bracket while
`intercellular_co2` (`Ci`) and `surface_co2` (`Cs`) are reconstructed from
mesophyll and boundary-layer conductances. Thermal kinetic rates and available
electron supply are evaluated once per solve, darkness uses an exact analytic
branch, and invalid inputs or non-convergence return explicit
[`EquilibriumStatus`](@ref) codes without throwing.

With ``g_0 = 0``, the closed state is a steady state whenever Γ exists, so it can coexist
with an open root; the solver returns the limit ``g_0 → 0^+`` of the unique solution for
``g_0 > 0`` (as ``g_{sw} → 0^+``, surface humidity approaches the air outside the boundary
layer, so the open-stomata threshold uses the ambient gain):
- if net assimilation is negative at every CO₂ (darkness, or light below the light
  compensation point), no steady state exists: `EquilibriumInvalidBracket`, `NaN` fields;
- otherwise the model's CO₂ compensation point Γ (respiration included) exists. If
  ``\\mathrm{gain}_{\\mathrm{air}} > 0`` and
  ``C_a - Γ > (P / u)\\, r\\, C_a / \\mathrm{gain}_{\\mathrm{air}}``, stomata are open at
  the solution in ``(Γ, C_a)`` (`EquilibriumConverged`);
- otherwise the solution is the closed-stomata limit (`EquilibriumStomataClosed`, valid).

`initial_co2` [Pa] warm-starts the iteration, typically from the previous time step's
`biochemical_co2`. It is `nothing` (bracket midpoint) or a continuous scalar of the model's
binary precision. Being positional, it broadcasts per leaf. Return an
[`EquilibriumSolution`](@ref).

The humidity driver is checked per law: Ball–Berry reads `relative_humidity ∈ [0, 1]` and
ignores `vpd`, Medlyn reads finite `vpd` and ignores `relative_humidity` (the unused driver
may be `NaN`). The H₂O/CO₂ ratio of [`Medlyn`](@ref) is `diffusion.diffusivity_ratio`.

# Examples
```jldoctest
julia> using LeafPhotosynthesis

julia> temp = C3TemperatureResponse(
           ConstantResponse(60.0), ConstantResponse(120.0), ConstantResponse(1.0),
           ConstantResponse(40.0), ConstantResponse(28000.0), ConstantResponse(4.3),
       );

julia> photo = C3Photosynthesis(
           temp, ElectronTransportParameters(0.5, 0.85, QuadraticLimitation(0.7)),
           C3Stoichiometry(4.0, 2.0), QuadraticLimitation(0.98), SignedAssimilation(),
       );

julia> leaf = LeafModel(photo, SteadyStateStomata(Medlyn(0.01, 140.0, 1e-6, 50.0)), NoOxygenExchange());

julia> env = GasExchangeEnvironment(298.15, 1000.0, 40.0, 21000.0, 101325.0, NaN, 1500.0);

julia> diff = SeriesDiffusion(1.0, Inf, 1.6, 1e6);

julia> solver = EquilibriumSolver(SafeguardedNewton(8), 1e-9, 1e-10, 1e-9, 1e-10, 80);

julia> sol = equilibrium_gas_exchange(leaf, env, diff, WaterVaporDiffusion(1.4), solver);

julia> sol_surface = equilibrium_gas_exchange(leaf, env, diff, PrescribedLeafHumidity(), solver);

julia> sol.status == LeafPhotosynthesis.EquilibriumConverged && sol.stomatal_conductance > sol_surface.stomatal_conductance
true
```
"""
function equilibrium_gas_exchange(
    p::AbstractC3Photosynthesis,
    stomata::SteadyStateStomata,
    env::GasExchangeEnvironment{FT},
    d::SeriesDiffusion,
    water::Union{WaterVaporDiffusion,PrescribedLeafHumidity},
    solver::EquilibriumSolver,
    excitation::AbstractExcitation = BroadbandExcitation(),
    initial_co2::Union{Nothing,Real} = nothing,
) where {FT<:Real}
    require_compatible(equilibrium_gas_exchange, p, stomata, env, d, water, solver, excitation, initial_co2)
    continuous_or_nothing(initial_co2) ||
        throw(MethodError(equilibrium_gas_exchange, (p, stomata, env, d, water, solver, excitation, initial_co2)))
    base = base_stomatal_target(stomata.target)
    g0, coeff = closure_coefficients(stomata.target, env, d, water)
    r, electrons, supply = light_supply(p, env, excitation)
    OutFT = working_type(p, stomata, env, d, water, solver, excitation)
    valid_equilibrium_inputs(env, d, water, stomata.target, g0) && valid_excitation(excitation, env.absorbed_par) &&
        is_nonnegative(coeff) && valid_equilibrium_biochemistry(p, r) && is_nonnegative(electrons) ||
        return invalid_equilibrium(OutFT, EquilibriumInvalidInput, p, r, supply)
    if is_zero(g0)
        _, gain_air = stomatal_target_coefficients(stomata.target, env, d)
        return zero_minimum_conductance_equilibrium(
            OutFT, p, r, electrons, supply, env, d, base, water, coeff, gain_air, solver,
        )
    end
    resistance0 = inv(d.boundary_co2) + d.diffusivity_ratio / g0 + inv(d.mesophyll_co2)
    if iszero(primal_scalar(electrons)) || iszero(primal_scalar(r.vcmax))
        x = OutFT(env.ambient_co2 + r.respiration * env.pressure / d.mole_to_micromole * resistance0)
        e = equilibrium_residual(x, p, r, electrons, env, d, base, water, g0, coeff)
        status = equilibrium_resolved(e, x, env, d, solver) ? EquilibriumConverged : EquilibriumPrecisionLimit
        x_pol = polish_equilibrium_tangent(
            x, zero(OutFT), x + primal_max(one(OutFT), x), p, r, electrons, env, d, base, water, g0, coeff, status,
        )
        return equilibrium_result(OutFT, x_pol, p, r, electrons, supply, env, d, base, water, g0, coeff, zero(OutFT), 0, status)
    end
    lo = zero(OutFT)
    elo = equilibrium_residual(lo, p, r, electrons, env, d, base, water, g0, coeff)
    hi = OutFT(env.ambient_co2 + primal_max(-elo.assimilation, zero(elo.assimilation)) * env.pressure / d.mole_to_micromole * resistance0)
    ehi = equilibrium_residual(hi, p, r, electrons, env, d, base, water, g0, coeff)
    if equilibrium_resolved(elo, lo, env, d, solver)
        x_lo = polish_equilibrium_tangent(lo, lo, hi, p, r, electrons, env, d, base, water, g0, coeff, EquilibriumConverged)
        return equilibrium_result(OutFT, x_lo, p, r, electrons, supply, env, d, base, water, g0, coeff, hi - lo, 0, EquilibriumConverged)
    end
    if equilibrium_resolved(ehi, hi, env, d, solver)
        x_hi = polish_equilibrium_tangent(hi, lo, hi, p, r, electrons, env, d, base, water, g0, coeff, EquilibriumConverged)
        return equilibrium_result(OutFT, x_hi, p, r, electrons, supply, env, d, base, water, g0, coeff, hi - lo, 0, EquilibriumConverged)
    end
    isfinite(hi) && isfinite(elo.residual) && isfinite(ehi.residual) &&
        is_at_most(zero(OutFT), elo.residual) && is_at_most(ehi.residual, zero(OutFT)) ||
        return invalid_equilibrium(OutFT, EquilibriumInvalidBracket, p, r, supply)
    x = if isnothing(initial_co2)
        midpoint(lo, hi)
    else
        x0 = primal_scalar(initial_co2)
        isfinite(x0) && strictly_between(x0, lo, hi) ? OutFT(x0) : midpoint(lo, hi)
    end
    best, best_error = lo, OutFT(abs(elo.residual))
    if ehi.physical && exceeds(best_error, abs(ehi.residual))
        best, best_error = hi, OutFT(abs(ehi.residual))
    end
    return solve_bracket(OutFT, x, lo, hi, best, best_error, p, r, electrons, supply, env, d, base, water, g0, coeff, solver)
end

@inline equilibrium_gas_exchange(
    p::AbstractC3Photosynthesis,
    stomata::SteadyStateStomata,
    env::GasExchangeEnvironment,
    d::SeriesDiffusion,
    solver::EquilibriumSolver,
    excitation::AbstractExcitation = BroadbandExcitation(),
    initial_co2::Union{Nothing,Real} = nothing,
) = equilibrium_gas_exchange(p, stomata, env, d, PrescribedLeafHumidity(), solver, excitation, initial_co2)

@inline continuous_or_nothing(::Nothing) = true
@inline continuous_or_nothing(x::Real) = is_continuous_scalar(typeof(x))

# Safeguarded iteration on the pressure residual inside the bracket [lo, hi], starting at
# `x`; `best` is the physical point with the smallest residual seen so far.
function solve_bracket(
    ::Type{OutFT}, x, lo, hi, best, best_error, p, r, electrons, supply, env, d, base, water, g0, coeff, solver,
) where {OutFT}
    lo_orig, hi_orig = lo, hi
    for iteration in 1:solver.max_iterations
        e = equilibrium_residual(x, p, r, electrons, env, d, base, water, g0, coeff)
        isfinite(e.residual) || return invalid_equilibrium(OutFT, EquilibriumInvalidBracket, p, r, supply)
        if e.physical && exceeds(best_error, abs(e.residual))
            best, best_error = x, OutFT(abs(e.residual))
        end
        if equilibrium_resolved(e, x, env, d, solver)
            x_pol = polish_equilibrium_tangent(x, lo_orig, hi_orig, p, r, electrons, env, d, base, water, g0, coeff, EquilibriumConverged)
            return equilibrium_result(OutFT, x_pol, p, r, electrons, supply, env, d, base, water, g0, coeff, hi - lo, iteration, EquilibriumConverged)
        end
        if exceeds(e.residual, zero(OutFT))
            lo = x
        else
            hi = x
        end
        candidate = equilibrium_step(solver.method, x, e, lo, hi, iteration)
        if !strictly_between(candidate, lo, hi)
            return equilibrium_result(OutFT, best, p, r, electrons, supply, env, d, base, water, g0, coeff, hi - lo, iteration, EquilibriumPrecisionLimit)
        end
        x = candidate
    end
    return equilibrium_result(OutFT, best, p, r, electrons, supply, env, d, base, water, g0, coeff, hi - lo,
        solver.max_iterations, EquilibriumIterationLimit)
end

# Zero minimum conductance. With g0 = 0 the closed state (g_sw = 0, A_n = 0 at the CO₂
# compensation point Γ) is always a steady state when Γ exists, and the solution returned
# is the limit g0 → 0⁺ of the unique solution for g0 > 0:
# - no Γ (net respiration at every CO₂: darkness, light below the light compensation
#   point): no steady state, `EquilibriumInvalidBracket`;
# - an open root exists exactly when the pressure residual just above Γ is positive,
#   F(Γ⁺) = Ca − Γ − (P / u) r Ca / gain_air > 0 (as A → 0⁺, g_sw → 0⁺, surface humidity
#   approaches the air outside the boundary layer, the stomatal drop A r / g_sw → r Ca / gain_air,
#   and Cs → Ca); it lies in (Γ, Ca) and is solved there as for g0 > 0;
# - otherwise the limit is the closed state, `EquilibriumStomataClosed`.
function zero_minimum_conductance_equilibrium(
    ::Type{OutFT}, p, r, electrons, supply, env, d, base, water, coeff, gain_air, solver,
) where {OutFT}
    g0 = zero(OutFT)
    (is_zero(electrons) || is_zero(r.vcmax)) && return invalid_equilibrium(OutFT, EquilibriumInvalidBracket, p, r, supply)
    gamma, gamma_hi, width, iterations, status = compensation_co2(OutFT, p, r, electrons, env, solver)
    status == EquilibriumInvalidBracket && return invalid_equilibrium(OutFT, status, p, r, supply)
    status == EquilibriumConverged || return closed_stomata_result(
        OutFT, gamma, p, r, electrons, supply, env, d, width, iterations, status,
    )
    if is_positive(gain_air)
        open = env.ambient_co2 - gamma - env.pressure / d.mole_to_micromole * d.diffusivity_ratio * env.ambient_co2 / gain_air
        if exceeds(open, zero(open))
            lo, hi = OutFT(gamma_hi), OutFT(env.ambient_co2)
            ehi = equilibrium_residual(hi, p, r, electrons, env, d, base, water, g0, coeff)
            isfinite(ehi.residual) && is_at_most(ehi.residual, zero(OutFT)) ||
                return invalid_equilibrium(OutFT, EquilibriumInvalidBracket, p, r, supply)
            if equilibrium_resolved(ehi, hi, env, d, solver)
                x_hi = polish_equilibrium_tangent(hi, lo, hi, p, r, electrons, env, d, base, water, g0, coeff, EquilibriumConverged)
                return equilibrium_result(OutFT, x_hi, p, r, electrons, supply, env, d, base, water, g0, coeff, hi - lo, 0, EquilibriumConverged)
            end
            best_error = ehi.physical ? OutFT(abs(ehi.residual)) : OutFT(Inf)
            sol = exceeds(hi, lo) ?
                solve_bracket(OutFT, midpoint(lo, hi), lo, hi, hi, best_error,
                    p, r, electrons, supply, env, d, base, water, g0, coeff, solver) :
                invalid_equilibrium(OutFT, EquilibriumInvalidBracket, p, r, supply)
            sol.status == EquilibriumConverged && return sol
            if exceeds(hi, lo)
                elo_base = equilibrium_residual(lo, p, r, electrons, env, d, base, water, g0, coeff)
                isfinite(elo_base.residual) && exceeds(elo_base.residual, zero(OutFT)) && return sol
            end
            # Fallback only when the base bracket [gamma_hi, Ca] failed to straddle and
            # converge (e.g. compensation_co2 converged with A_n ≤ 0, leaving a stale upper
            # bracket hi above an open root just past the critical stomatal gain): tighten
            # the lower end to just above Γ where A_n > 0 and retry; if no positive-residual
            # bracket remains, the open root is indistinguishable from Γ (closed-stomata limit).
            a_g, slope_g = assimilation_and_slope(
                r, gamma, env.oxygen, electrons, p.stoichiometry, p.limitation, p.assimilation_sign,
            )
            # The stale-bracket case requires A_n ≤ 0 at the returned compensation point.
            exceeds(a_g, zero(a_g)) && return sol
            upper = exceeds(gamma_hi, gamma) ? primal_min(OutFT(gamma_hi), hi) : hi
            lo_tight = compensation_upper_bracket(OutFT, gamma, a_g, slope_g, upper, p, r, electrons, env)
            if exceeds(hi, lo_tight)
                elo = equilibrium_residual(lo_tight, p, r, electrons, env, d, base, water, g0, coeff)
                if isfinite(elo.residual) && exceeds(elo.residual, zero(OutFT))
                    if equilibrium_resolved(elo, lo_tight, env, d, solver)
                        x_lo = polish_equilibrium_tangent(lo_tight, lo_tight, hi, p, r, electrons, env, d, base, water, g0, coeff, EquilibriumConverged)
                        return equilibrium_result(OutFT, x_lo, p, r, electrons, supply, env, d, base, water, g0, coeff, hi - lo_tight, 0, EquilibriumConverged)
                    end
                    best_t, best_err_t = elo.physical ? (lo_tight, OutFT(abs(elo.residual))) : (hi, best_error)
                    if ehi.physical && exceeds(best_err_t, abs(ehi.residual))
                        best_t, best_err_t = hi, OutFT(abs(ehi.residual))
                    end
                    return solve_bracket(OutFT, midpoint(lo_tight, hi), lo_tight, hi, best_t, best_err_t,
                        p, r, electrons, supply, env, d, base, water, g0, coeff, solver)
                end
            end
        end
    end
    gamma_pol = polish_compensation_tangent(gamma, OutFT(r.gamma_star), gamma_hi, p, r, electrons, env)
    return closed_stomata_result(
        OutFT, gamma_pol, p, r, electrons, supply, env, d, width, iterations, EquilibriumStomataClosed,
    )
end

# Tighten the upper end of the compensation-point bracket so that it lies just above Γ with
# strictly positive net assimilation (within solver tolerance). Used only as a fallback in
# `zero_minimum_conductance_equilibrium` when the base bracket `[gamma_hi, Ca]` fails to
# straddle an open root because `compensation_co2` converged with `A_n ≤ 0` and a stale `hi`.
@inline function compensation_upper_bracket(
    ::Type{OutFT}, x, a, slope, hi, p, r, electrons, env,
) where {OutFT}
    exceeds(a, zero(a)) && return OutFT(x)
    PFT = primal_float_type(OutFT)
    c = primal_scalar(x)
    hi_p = primal_scalar(hi)
    has_upper = isfinite(hi_p) && hi_p > c
    a_p, s_p = primal_scalar(a), primal_scalar(slope)
    for _ in 1:3
        (isfinite(a_p) && isfinite(s_p) && s_p > zero(PFT)) || break
        cand = c - a_p / s_p
        (isfinite(cand) && cand > c && (!has_upper || cand < hi_p)) || break
        c = cand
        a_c, s_c = assimilation_and_slope(
            r, OutFT(c), env.oxygen, electrons, p.stoichiometry, p.limitation, p.assimilation_sign,
        )
        a_p, s_p = primal_scalar(a_c), primal_scalar(s_c)
        a_p > zero(PFT) && return OutFT(c)
    end
    step = max(eps(c), floatmin(PFT))
    for _ in 1:64
        c_try = c + step
        (isfinite(c_try) && c_try > c && (!has_upper || c_try < hi_p)) || break
        a_c, _ = assimilation_and_slope(
            r, OutFT(c_try), env.oxygen, electrons, p.stoichiometry, p.limitation, p.assimilation_sign,
        )
        primal_scalar(a_c) > zero(PFT) && return OutFT(c_try)
        step += step
    end
    return has_upper ? OutFT(hi) : OutFT(x)
end

# CO₂ compensation point Γ of the model, A_n(Γ) = 0 with respiration included, and the
# upper end of its final bracket (where A_n ≥ 0). Γ lies in [Γ*, C_u]: A_n(Γ*) = −R_d,
# and because every co-limitation is monotone and homogeneous of degree one,
# A_n(C) ≥ M (C − Γ*)/(C + k_max) − R_d with M = colimit(V_cmax, m_j) the capacity as
# C → ∞, which vanishes at C_u = (M Γ* + R_d k_max)/(M − R_d). No Γ exists for M ≤ R_d.
function compensation_co2(::Type{OutFT}, p, r, electrons, env, solver) where {OutFT}
    m, k = light_limited_kinetics(p, r, electrons)
    km = r.kc * (one(env.oxygen) + env.oxygen / r.ko)
    capacity = colimit(r.vcmax, m, p.limitation)
    exceeds(capacity, r.respiration) ||
        return (OutFT(NaN), OutFT(NaN), OutFT(NaN), 0, EquilibriumInvalidBracket)
    lo = OutFT(r.gamma_star)
    hi = OutFT((capacity * r.gamma_star + r.respiration * primal_max(km, k)) / (capacity - r.respiration))
    is_zero(r.respiration) && return (lo, lo, zero(OutFT), 0, EquilibriumConverged)
    x = midpoint(lo, hi)
    for iteration in 1:solver.max_iterations
        a, slope = assimilation_and_slope(
            r, x, env.oxygen, electrons, p.stoichiometry, p.limitation, p.assimilation_sign,
        )
        step = a / slope
        is_at_most(abs(a), solver.flux_atol + solver.flux_rtol * r.respiration) &&
            is_at_most(abs(step), solver.co2_atol + solver.co2_rtol * abs(x)) &&
            return (OutFT(x), exceeds(a, zero(a)) ? OutFT(x) : hi, hi - lo, iteration, EquilibriumConverged)
        if exceeds(a, zero(a))
            hi = x
        else
            lo = x
        end
        candidate = equilibrium_step(solver.method, x, (; residual = -a, derivative = -slope), lo, hi, iteration)
        strictly_between(candidate, lo, hi) ||
            return (OutFT(x), hi, hi - lo, iteration, EquilibriumPrecisionLimit)
        x = candidate
    end
    return (OutFT(x), hi, hi - lo, solver.max_iterations, EquilibriumIterationLimit)
end

# Implicit-function tangent of Γ for dual scalars (no-op on floats), as for the open root.
@inline polish_compensation_tangent(co2::S, lo, hi, p, r, electrons, env) where {S<:AbstractFloat} = co2
@inline function polish_compensation_tangent(co2::S, lo, hi, p, r, electrons, env) where {S<:Real}
    x = co2
    for _ in 1:3
        a, slope = assimilation_and_slope(
            r, x, env.oxygen, electrons, p.stoichiometry, p.limitation, p.assimilation_sign,
        )
        (isfinite(a) && is_finite(slope) && !is_zero(slope)) || break
        cand = S(x - a / slope)
        (isfinite(cand) && is_at_most(lo, cand) && is_at_most(cand, hi)) || break
        x = cand
    end
    return x
end

# Closed-stomata solution at the compensation point `co2`: zero stomatal and total
# conductance, `diffusion_residual = −A_n`, and `co2_residual` the Newton estimate
# −A_n / (∂A_n/∂C_c) of the distance to the exact compensation point [Pa].
@inline function closed_stomata_result(
    ::Type{OutFT}, co2, p, r, electrons, supply, env, d, width, iterations, status,
) where {OutFT}
    co2_s = OutFT(co2)
    valid, transport, extras = electron_state(p, r, supply, co2_s)
    valid || return invalid_equilibrium(OutFT, EquilibriumInvalidInput, p, r, supply)
    a, slope = assimilation_and_slope(
        r, co2_s, env.oxygen, electrons, p.stoichiometry, p.limitation, p.assimilation_sign,
    )
    carbon = typed_result(OutFT, carbon_assimilation(
        r, co2_s, env.oxygen, electrons, p.stoichiometry, p.limitation, p.assimilation_sign,
    ))
    flux = carbon.net_assimilation * env.pressure / d.mole_to_micromole
    closed = zero(OutFT)
    exchange = typed_result(OutFT, exchange_result(
        carbon, transport, extras, env.ambient_co2 - flux / d.boundary_co2, co2_s + flux / d.mesophyll_co2,
        co2_s, closed, -carbon.net_assimilation,
    ))
    return EquilibriumSolution{OutFT,typeof(exchange)}(exchange, closed, -a / slope, width, iterations, status)
end
