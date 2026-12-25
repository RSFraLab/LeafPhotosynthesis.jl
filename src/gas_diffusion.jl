"""
    AbstractLeafDiffusion

Supertype for leaf gas-diffusion parameterizations, kept separate from
biochemical demand and stomatal conductance state.
"""
abstract type AbstractLeafDiffusion <: AbstractLeafScalar end

"""
    SeriesDiffusion{FT}(; boundary_co2, mesophyll_co2, diffusivity_ratio, mole_to_micromole)
    SeriesDiffusion(boundary_co2, mesophyll_co2, diffusivity_ratio, mole_to_micromole)

Parameterize series CO₂ transport across boundary-layer conductance
`boundary_co2` [mol CO₂ m⁻² leaf s⁻¹], stomatal H₂O conductance (via
`StomatalState` divided by H₂O/CO₂ `diffusivity_ratio`), and mesophyll
conductance `mesophyll_co2` [mol CO₂ m⁻² leaf s⁻¹], with unit factor
`mole_to_micromole` [μmol mol⁻¹].

`diffusivity_ratio` is the only place the package stores the H₂O/CO₂ ratio of stomatal
conductances (1.6 for molecular diffusion in air; there is no default): the
[`Medlyn`](@ref) target reads it from the diffusion passed to [`target_conductance`](@ref),
[`leaf_tendencies`](@ref) and [`equilibrium_gas_exchange`](@ref).

Passing `Inf` for `boundary_co2` or `mesophyll_co2` removes that resistance. The
conductances may vary from leaf to leaf (wind, leaf size), so any value is stored without
throwing; [`gas_exchange`](@ref), [`assimilation_sensitivity`](@ref) and
[`equilibrium_gas_exchange`](@ref) share one domain: `boundary_co2 > 0` and
`mesophyll_co2 > 0` (`Inf` allowed), and finite positive `diffusivity_ratio` and
`mole_to_micromole`. Outside it they return `NaN` (`EquilibriumInvalidInput`).
"""
Base.@kwdef struct SeriesDiffusion{FT<:Real} <: AbstractLeafDiffusion
    boundary_co2::FT
    mesophyll_co2::FT
    diffusivity_ratio::FT
    mole_to_micromole::FT
    SeriesDiffusion{FT}(fields::Vararg{Any,4}) where {FT<:Real} =
        new{FT}(continuous_fields(FT, SeriesDiffusion{FT}, fields)...)
end
SeriesDiffusion(fields::Vararg{Real,4}) =
    SeriesDiffusion{scalar_type(SeriesDiffusion, fields...)}(fields...)

"""
    WaterVaporDiffusion(boundary_water)
    WaterVaporDiffusion{FT}(boundary_water)
    WaterVaporDiffusion(; boundary_water)

Specify leaf boundary-layer H₂O conductance `boundary_water` (`g_bw` [mol H₂O m⁻² leaf s⁻¹],
`> 0`; `Inf` removes boundary resistance), kept distinct from CO₂ boundary conductance.

Passed to [`equilibrium_gas_exchange`](@ref) to couple stomatal conductance with leaf-surface
humidity across the boundary layer in series with the stomata, and to
[`transpiration_sensitivity`](@ref). Like the other diffusion conductances it may vary from
leaf to leaf, so any continuous value is stored without throwing; invalid values yield `NaN`
in [`transpiration_sensitivity`](@ref), [`leaf_surface_vpd`](@ref), and
[`leaf_surface_relative_humidity`](@ref), and [`EquilibriumInvalidInput`](@ref) in
[`equilibrium_gas_exchange`](@ref).

# Examples
```jldoctest
julia> using LeafPhotosynthesis: leaf_surface_vpd

julia> leaf_surface_vpd(WaterVaporDiffusion(1.0), StomatalState(0.25), 1500.0)
1200.0
```
"""
Base.@kwdef struct WaterVaporDiffusion{FT<:Real} <: AbstractLeafDiffusion
    boundary_water::FT
    WaterVaporDiffusion{FT}(fields::Vararg{Any,1}) where {FT<:Real} =
        new{FT}(continuous_fields(FT, WaterVaporDiffusion{FT}, fields)...)
end
WaterVaporDiffusion(fields::Vararg{Real,1}) =
    WaterVaporDiffusion{scalar_type(WaterVaporDiffusion, fields...)}(fields...)

"""
    PrescribedLeafHumidity()

Select prescribed leaf-surface humidity drivers in [`equilibrium_gas_exchange`](@ref),
[`leaf_surface_vpd`](@ref), and [`leaf_surface_relative_humidity`](@ref).

Use this boundary rule when `relative_humidity` (`h_s ∈ [0, 1]`) or `vpd` (`D_s` [Pa]) in
[`GasExchangeEnvironment`](@ref) is already measured or prescribed at the leaf surface (for
example from gas-exchange chamber data), so no water-vapour boundary-layer solve is applied.
Pass [`WaterVaporDiffusion`](@ref) instead when the environment supplies leaf-to-air humidity
outside the boundary layer.

# Examples
```jldoctest
julia> using LeafPhotosynthesis: leaf_surface_vpd

julia> leaf_surface_vpd(PrescribedLeafHumidity(), StomatalState(0.25), 1200.0)
1200.0
```
"""
struct PrescribedLeafHumidity <: AbstractLeafScalar end

"""
    StomatalState(conductance)
    StomatalState{FT}(conductance)
    StomatalState(; conductance)

Hold leaf stomatal H₂O `conductance` [mol H₂O m⁻² leaf s⁻¹] separately from
immutable model parameters. Any value is stored without throwing; entry points treat a
negative or non-finite conductance as invalid input.
"""
Base.@kwdef struct StomatalState{FT<:Real} <: AbstractLeafScalar
    conductance::FT
    StomatalState{FT}(fields::Vararg{Any,1}) where {FT<:Real} =
        new{FT}(continuous_fields(FT, StomatalState{FT}, fields)...)
end
StomatalState(fields::Vararg{Real,1}) =
    StomatalState{scalar_type(StomatalState, fields...)}(fields...)

"""
    GasExchangeEnvironment{FT}(; temperature, absorbed_par, ambient_co2, oxygen, pressure,
        relative_humidity, vpd)
    GasExchangeEnvironment(temperature, absorbed_par, ambient_co2, oxygen, pressure,
        relative_humidity, vpd)

Represent prescribed leaf `temperature` [K], `absorbed_par` [μmol photons m⁻² leaf s⁻¹],
the ambient CO₂ partial pressure outside the boundary layer (`ambient_co2`, `Ca` [Pa]),
biochemical-site `oxygen` [Pa], total `pressure` [Pa], `relative_humidity` (`∈ [0, 1]`),
and `vpd` [Pa].

With [`WaterVaporDiffusion`](@ref) in [`equilibrium_gas_exchange`](@ref), `vpd` is the
leaf-to-air vapour pressure deficit ``D_a = e_i - e_a`` [Pa] and `relative_humidity` is
``h_a = e_a / e_i`` outside the boundary layer, where ``e_i`` is saturation vapour pressure
at leaf temperature and ``e_a`` is ambient vapour pressure. With
[`PrescribedLeafHumidity`](@ref) (or without a water boundary argument), they are the
leaf-surface drivers ``D_s`` and ``h_s`` directly. Only the stomatal target reads the
humidity, each law its own driver ([`BallBerry`](@ref) `relative_humidity`, [`Medlyn`](@ref)
`vpd`); the other may be `NaN`.
"""
Base.@kwdef struct GasExchangeEnvironment{FT<:Real} <: AbstractLeafScalar
    temperature::FT
    absorbed_par::FT
    ambient_co2::FT
    oxygen::FT
    pressure::FT
    relative_humidity::FT
    vpd::FT
    GasExchangeEnvironment{FT}(fields::Vararg{Any,7}) where {FT<:Real} =
        new{FT}(continuous_fields(FT, GasExchangeEnvironment{FT}, fields)...)
end
GasExchangeEnvironment(fields::Vararg{Real,7}) =
    GasExchangeEnvironment{scalar_type(GasExchangeEnvironment, fields...)}(fields...)

# Solve m * (C - gamma) / (C + k) - Rd = g * (Ca - C), where g is μmol m⁻² s⁻¹ Pa⁻¹.
# Choose the nonnegative root without subtractive cancellation; exact zero m is darkness,
# while dual m = 0 + δm propagates ∂C/∂m = -(C₀ - gamma) / (g * (k + C₀)).
@inline function diffusion_co2_root(m, k, gamma, respiration, ca, g)
    S = typeof(m + k + gamma + respiration + ca + g)
    if exact_zero_scalar(m) || (iszero(primal_scalar(m)) && iszero(primal_scalar(k + ca + respiration)))
        return S(ca + respiration / g)
    end
    b = S(m + g * (k - ca) - respiration)
    d = S(k * (g * ca + respiration) + m * gamma)
    two = one(S) + one(S)
    four = two + two
    PFT = primal_float_type(S)
    radical = if is_at_most(abs(b), sqrt(floatmax(PFT)) / four)
        disc = b * b + four * S(g) * d
        exceeds(disc, zero(disc)) ? sqrt(disc) : zero(disc)
    else
        g_pos = exceeds(g, zero(g)) ? sqrt(S(g)) : zero(S)
        d_pos = exceeds(d, zero(d)) ? sqrt(d) : zero(S)
        S(hypot(b, two * g_pos * d_pos))
    end
    return is_at_most(zero(S), b) ? S(two * d / (b + radical)) : S((radical - b) / (two * S(g)))
end

"""
    gas_exchange(photosynthesis, environment, state, diffusion,
        excitation=BroadbandExcitation())
    gas_exchange(leaf, environment, state, diffusion, excitation=BroadbandExcitation())

Solve analytical steady-state CO₂ diffusion and C3 assimilation at prescribed
nonnegative stomatal conductance `state` (Liu et al. 2024, Eqs. 1–2).

Supports [`MinimumLimitation`](@ref) with [`SignedAssimilation`](@ref) (for both
[`C3Photosynthesis`](@ref) and [`CytochromePhotosynthesis`](@ref)) without A–Ci
iteration: each limiting branch ``A = m (C_c - Γ^*)/(C_c + k) - R_d`` meets the supply
``g (C_a - C_c)`` at the root of a quadratic, and the binding branch is the larger
root above the compensation point and the smaller one below it. Return the fields of
[`photosynthesize`](@ref) (the carbon fluxes of [`carbon_assimilation`](@ref),
`electron_transport` and the model's extra electron diagnostics) at the solved
`biochemical_co2`, followed by `surface_co2`, `intercellular_co2`, `biochemical_co2` [Pa],
total CO₂ `conductance` [mol m⁻² leaf s⁻¹] and `diffusion_residual`
[μmol CO₂ m⁻² leaf s⁻¹]. Invalid excitation or forcing gives `NaN` in every field
(see [`is_valid`](@ref)).

Closed stomata (`state.conductance = 0`): the total conductance `g` is zero and each branch's
quadratic reduces to ``(m - R_d) C_c = m Γ^* + R_d k``. When ``m > R_d`` for both branches,
the result is the steady state of a sealed leaf in light: `biochemical_co2` is the CO₂
compensation point of the model, respiration included,
``Γ = \\max_i (m_i Γ^* + R_d k_i)/(m_i - R_d)``, net assimilation is zero (up to rounding;
`diffusion_residual` reports it), `intercellular_co2` equals `biochemical_co2` and
`surface_co2` equals ambient CO₂. When a branch has ``m ≤ R_d`` (darkness, or light below
the light compensation point) no steady state exists, since respiration would accumulate CO₂
in the sealed leaf without bound, and every field is `NaN`.
"""
@inline function gas_exchange(
    p::AbstractC3Photosynthesis{MinimumLimitation,SignedAssimilation},
    env::GasExchangeEnvironment,
    state::StomatalState,
    d::SeriesDiffusion,
    excitation::AbstractExcitation = BroadbandExcitation(),
)
    require_compatible(gas_exchange, p, env, state, d, excitation)
    conductance = co2_conductance(d, state.conductance)
    g = conductance * d.mole_to_micromole / env.pressure
    r, electrons, supply = light_supply(p, env, excitation)
    km = r.kc * (one(env.oxygen) + env.oxygen / r.ko)
    rubisco_co2 = diffusion_co2_root(r.vcmax, km, r.gamma_star, r.respiration, env.ambient_co2, g)
    m, k = light_limited_kinetics(p, r, electrons)
    light_co2 = diffusion_co2_root(m, k, r.gamma_star, r.respiration, env.ambient_co2, g)
    # Both roots lie on the same side of gamma_star. Below it, the smaller
    # positive capacity produces the less negative pre-respiration assimilation.
    above_compensation = is_at_most(zero(g), g * (env.ambient_co2 - r.gamma_star) + r.respiration)
    co2 = above_compensation ? primal_max(rubisco_co2, light_co2) : primal_min(rubisco_co2, light_co2)
    valid_co2, transport, extras = electron_state(p, r, supply, co2)
    carbon = carbon_assimilation(
        r, co2, env.oxygen, electrons, p.stoichiometry, p.limitation, p.assimilation_sign,
    )
    pressure_flux = carbon.net_assimilation * env.pressure / d.mole_to_micromole
    valid = valid_co2 && isfinite(co2) && valid_excitation(excitation, env.absorbed_par) &&
        valid_diffusion(d) && valid_exchange_inputs(env, state, g) && valid_biochemistry(p, r)
    return checked_result(valid, exchange_result(
        carbon, transport, extras,
        env.ambient_co2 - pressure_flux / d.boundary_co2,
        co2 + pressure_flux / d.mesophyll_co2,
        co2,
        conductance,
        g * (env.ambient_co2 - co2) - carbon.net_assimilation,
    ))
end

# The fields of a gas-exchange result, shared by `gas_exchange` and the `exchange` of an
# `EquilibriumSolution`.
@inline exchange_result(carbon, transport, extras, surface, intercellular, co2, conductance, residual) =
    (; carbon..., electron_transport = transport, extras..., surface_co2 = surface,
        intercellular_co2 = intercellular, biochemical_co2 = co2, conductance,
        diffusion_residual = residual)

# Domain of gas exchange at prescribed conductance: a valid site (`valid_site`),
# positive finite total pressure [Pa], finite nonnegative stomatal conductance
# [mol H₂O m⁻² s⁻¹] and CO₂ supply conductance `g` [μmol CO₂ m⁻² s⁻¹ Pa⁻¹]; the diffusion
# parameters are checked by `valid_diffusion`.
@inline valid_site(env::GasExchangeEnvironment) = valid_site(env.temperature, env.ambient_co2, env.oxygen)

@inline valid_exchange_inputs(env, state, g) =
    valid_site(env) && is_positive(env.pressure) && is_nonnegative(state.conductance) &&
    is_nonnegative(g)

# Total CO₂ conductance [mol CO₂ m⁻² leaf s⁻¹] of boundary layer, stomata (H₂O
# conductance `gs` divided by the diffusivity ratio) and mesophyll in series. A closed
# stomate (`gs = 0`) gives zero, written as gs / (r + gs (1/gb + 1/gm)) so that a dual
# `gs` carries the one-sided derivative 1/r.
@inline co2_conductance(d::SeriesDiffusion, gs) =
    is_zero(gs) ? gs / (d.diffusivity_ratio + gs * (inv(d.boundary_co2) + inv(d.mesophyll_co2))) :
    inv(inv(d.boundary_co2) + d.diffusivity_ratio / gs + inv(d.mesophyll_co2))

# Total CO₂ conductance per unit stomatal H₂O conductance, G / g_sw, with its limit 1/r at
# a closed stomate.
@inline stomatal_conductance_share(d::SeriesDiffusion, gs, conductance) =
    is_zero(gs) ? inv(d.diffusivity_ratio + gs * (inv(d.boundary_co2) + inv(d.mesophyll_co2))) :
    conductance / gs

# Domain of a series diffusion path, shared by every entry point that uses one.
@inline valid_diffusion(d::SeriesDiffusion) =
    is_positive_or_inf(d.boundary_co2) && is_positive_or_inf(d.mesophyll_co2) &&
    is_positive(d.diffusivity_ratio) && is_positive(d.mole_to_micromole)

# Complementary fractions g_bw / (g_sw + g_bw) and g_sw / (g_sw + g_bw) of steady water
# transport through stomata and leaf boundary layer in series, evaluated without summing
# g_sw + g_bw so large conductances cannot overflow.
@inline function boundary_vapor_fraction(gs, gb)
    S = typeof(gs + gb)
    isinf(primal_scalar(gb)) && return one(S)
    if is_at_most(gs, gb)
        return S(inv(one(S) + gs / gb))
    end
    ratio = gb / gs
    return S(ratio / (one(S) + ratio))
end

@inline function stomatal_vapor_fraction(gs, gb)
    S = typeof(gs + gb)
    isinf(primal_scalar(gb)) && return zero(S)
    if is_at_most(gs, gb)
        ratio = gs / gb
        return S(ratio / (one(S) + ratio))
    end
    return S(inv(one(S) + gb / gs))
end

"""
    leaf_surface_vpd(water::WaterVaporDiffusion, state::StomatalState, leaf_to_air_vpd)
    leaf_surface_vpd(::PrescribedLeafHumidity, state::StomatalState, surface_vpd)

Compute the leaf-surface vapour pressure deficit ``D_s`` [Pa] for stomatal H₂O conductance
`state.conductance` (`g_sw` [mol H₂O m⁻² leaf s⁻¹]).

For [`WaterVaporDiffusion`](@ref) with boundary-layer H₂O conductance `g_bw`
[mol H₂O m⁻² leaf s⁻¹] and leaf-to-air deficit ``D_a = e_i - e_a`` [Pa], steady water
flux through stomata and boundary layer in series gives

```math
D_s = e_i - e_s = D_a \\frac{g_{bw}}{g_{sw} + g_{bw}},
```

reducing to ``D_a`` as ``g_{bw} → ∞`` or ``g_{sw} = 0``. For
[`PrescribedLeafHumidity`](@ref), `surface_vpd` is returned unchanged. Negative deficits
(dew, ``e_a > e_i``) are finite and preserve their sign. Invalid inputs (non-positive or
`NaN` `boundary_water`, negative or non-finite `conductance`, or non-finite VPD) return
`NaN`.

# Examples
```jldoctest
julia> using LeafPhotosynthesis: leaf_surface_vpd

julia> leaf_surface_vpd(WaterVaporDiffusion(1.5), StomatalState(0.5), 2000.0)
1500.0
```
"""
@inline function leaf_surface_vpd(water::WaterVaporDiffusion, state::StomatalState, leaf_to_air_vpd)
    require_compatible(leaf_surface_vpd, water, state, leaf_to_air_vpd)
    valid = is_positive_or_inf(water.boundary_water) && is_nonnegative(state.conductance) &&
        is_finite(leaf_to_air_vpd)
    return checked_result(valid, leaf_to_air_vpd * boundary_vapor_fraction(state.conductance, water.boundary_water))
end
@inline function leaf_surface_vpd(::PrescribedLeafHumidity, state::StomatalState, surface_vpd)
    require_compatible(leaf_surface_vpd, state, surface_vpd)
    valid = is_nonnegative(state.conductance) && is_finite(surface_vpd)
    return checked_result(valid, oftype(surface_vpd + state.conductance, surface_vpd))
end

"""
    leaf_surface_relative_humidity(water::WaterVaporDiffusion, state::StomatalState,
        relative_humidity)
    leaf_surface_relative_humidity(::PrescribedLeafHumidity, state::StomatalState,
        relative_humidity)

Compute the leaf-surface relative humidity ``h_s = e_s / e_i`` (dimensionless, in `[0, 1]`)
at stomatal H₂O conductance `state.conductance` (`g_sw` [mol H₂O m⁻² leaf s⁻¹]).

For [`WaterVaporDiffusion`](@ref) with boundary-layer H₂O conductance `g_bw`
[mol H₂O m⁻² leaf s⁻¹] and air-to-leaf vapour ratio ``h_a = e_a / e_i ∈ [0, 1]``, steady
series water diffusion gives

```math
h_s = \\frac{g_{sw} + g_{bw} h_a}{g_{sw} + g_{bw}} = h_a + (1 - h_a)\\frac{g_{sw}}{g_{sw} + g_{bw}},
```

reducing to ``h_a`` as ``g_{bw} → ∞`` or ``g_{sw} = 0``. For
[`PrescribedLeafHumidity`](@ref), `relative_humidity` is returned unchanged. Invalid
inputs (`relative_humidity` outside `[0, 1]`, non-positive or `NaN` `boundary_water`, or
negative or non-finite `conductance`) return `NaN`.

# Examples
```jldoctest
julia> using LeafPhotosynthesis: leaf_surface_relative_humidity

julia> leaf_surface_relative_humidity(WaterVaporDiffusion(1.5), StomatalState(0.5), 0.6)
0.7
```
"""
@inline function leaf_surface_relative_humidity(
    water::WaterVaporDiffusion, state::StomatalState, relative_humidity,
)
    require_compatible(leaf_surface_relative_humidity, water, state, relative_humidity)
    valid = is_positive_or_inf(water.boundary_water) && is_nonnegative(state.conductance) &&
        is_fraction(relative_humidity)
    frac = stomatal_vapor_fraction(state.conductance, water.boundary_water)
    return checked_result(valid, relative_humidity + frac * (one(relative_humidity) - relative_humidity))
end
@inline function leaf_surface_relative_humidity(
    ::PrescribedLeafHumidity, state::StomatalState, relative_humidity,
)
    require_compatible(leaf_surface_relative_humidity, state, relative_humidity)
    valid = is_nonnegative(state.conductance) && is_fraction(relative_humidity)
    return checked_result(valid, oftype(relative_humidity + state.conductance, relative_humidity))
end
