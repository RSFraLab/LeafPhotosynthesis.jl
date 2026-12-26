"""
    AbstractStomatalTarget

Supertype for instantaneous stomatal conductance target laws, kept separate from
prognostic time evolution.
"""
abstract type AbstractStomatalTarget <: AbstractLeafScalar end

"""
    AbstractLinearStomatalTarget

Supertype for linear empirical stomatal target laws of the form
``g_{sw} = g_0 + \\mathrm{gain} \\cdot \\max(A_n, 0) / C_s``, implemented by
[`BallBerry`](@ref), [`Medlyn`](@ref), and [`ScaledStomatalTarget`](@ref).
"""
abstract type AbstractLinearStomatalTarget <: AbstractStomatalTarget end

"""
    AbstractStomatalModel

Supertype for equilibrium, prognostic, or disabled stomatal conductance models.
"""
abstract type AbstractStomatalModel <: AbstractLeafScalar end

"""
    NoStomatalDynamics()

Disable stomatal conductance evolution and retain the caller's prescribed conductance.
"""
struct NoStomatalDynamics <: AbstractStomatalModel end

"""
    StomatalDrivers{FT}(; assimilation, surface_co2, pressure, relative_humidity, vpd)
    StomatalDrivers(assimilation, surface_co2, pressure, relative_humidity, vpd)

Bundle leaf-surface drivers for stomatal target evaluation: net `assimilation`
[μmol CO₂ m⁻² leaf s⁻¹], `surface_co2` [Pa], total `pressure` [Pa],
`relative_humidity` (`∈ [0, 1]`), and leaf-surface `vpd` [Pa]. Each target law reads one
humidity driver ([`BallBerry`](@ref) `relative_humidity`, [`Medlyn`](@ref) `vpd`); the other
is not used and may be `NaN`.
"""
Base.@kwdef struct StomatalDrivers{FT <: Real} <: AbstractLeafScalar
    assimilation::FT
    surface_co2::FT
    pressure::FT
    relative_humidity::FT
    vpd::FT
    StomatalDrivers{FT}(fields::Vararg{Any, 5}) where {FT <: Real} =
        new{FT}(continuous_fields(FT, StomatalDrivers{FT}, fields)...)
end
StomatalDrivers(fields::Vararg{Real, 5}) =
    StomatalDrivers{scalar_type(StomatalDrivers, fields...)}(fields...)

"""
    BallBerry{FT}(; minimum_conductance, slope, micromole_to_mole)
    BallBerry(minimum_conductance, slope, micromole_to_mole)

Parameterize the Ball–Berry stomatal H₂O conductance target
``g_0 + g_1 \\max(A_n, 0) h_s / χ_s`` [mol H₂O m⁻² leaf s⁻¹], where
``χ_s = C_s / P`` is the leaf-surface CO₂ mole fraction (`surface_co2 / pressure`
in [`StomatalDrivers`](@ref)), with `minimum_conductance` (`g₀` [mol H₂O m⁻² leaf s⁻¹]),
dimensionless `slope` (`g₁`), and `micromole_to_mole` [mol μmol⁻¹] converting `A_n`.

Throws `ArgumentError` unless `minimum_conductance ≥ 0`, `slope ≥ 0` and
`micromole_to_mole > 0` are finite; `minimum_conductance = 0` is valid (see
[`equilibrium_gas_exchange`](@ref) for the closed-stomata limit it allows). These are fixed
parameters, set once on the host, so an invalid value is reported where it is entered
rather than as `NaN` results later.
"""
Base.@kwdef struct BallBerry{FT <: Real} <: AbstractLinearStomatalTarget
    minimum_conductance::FT
    slope::FT
    micromole_to_mole::FT
    function BallBerry{FT}(fields::Vararg{Any, 3}) where {FT <: Real}
        p = new{FT}(continuous_fields(FT, BallBerry{FT}, fields)...)
        is_nonnegative(p.minimum_conductance) && is_nonnegative(p.slope) &&
        is_positive(p.micromole_to_mole) ||
            throw(ArgumentError("BallBerry requires finite minimum_conductance ≥ 0, slope ≥ 0 and micromole_to_mole > 0"))
        return p
    end
end
BallBerry(fields::Vararg{Real, 3}) =
    BallBerry{scalar_type(BallBerry, fields...)}(fields...)

"""
    Medlyn{FT}(; minimum_conductance, slope, micromole_to_mole, vpd_floor)
    Medlyn(minimum_conductance, slope, micromole_to_mole, vpd_floor)

Parameterize the Medlyn stomatal H₂O conductance target
``g_0 + r (1 + g_1 / \\sqrt{\\max(D_s, D_{\\min})}) \\max(A_n, 0) / χ_s``
[mol H₂O m⁻² leaf s⁻¹], where ``χ_s = C_s / P`` is the leaf-surface CO₂ mole fraction
(`surface_co2 / pressure` in [`StomatalDrivers`](@ref)), with `minimum_conductance`
(`g₀`), `slope` (`g₁` [Pa¹ᐟ²]), `micromole_to_mole` [mol μmol⁻¹] converting `A_n`, and
positive regularization `vpd_floor` (`D_min` [Pa]).

The H₂O/CO₂ diffusivity ratio ``r`` is not a parameter of the target: it is the
`diffusivity_ratio` of the leaf's [`SeriesDiffusion`](@ref), passed to
[`target_conductance`](@ref) and read by [`equilibrium_gas_exchange`](@ref) and
[`leaf_tendencies`](@ref), so the stomatal law and the CO₂ diffusion path use one value.

Throws `ArgumentError` unless `minimum_conductance ≥ 0`, `slope ≥ 0`,
`micromole_to_mole > 0` and `vpd_floor > 0` are finite. These are fixed parameters, set
once on the host, so an invalid value is reported where it is entered rather than as
`NaN` results later.
"""
Base.@kwdef struct Medlyn{FT <: Real} <: AbstractLinearStomatalTarget
    minimum_conductance::FT
    slope::FT
    micromole_to_mole::FT
    vpd_floor::FT
    function Medlyn{FT}(fields::Vararg{Any, 4}) where {FT <: Real}
        p = new{FT}(continuous_fields(FT, Medlyn{FT}, fields)...)
        is_nonnegative(p.minimum_conductance) && is_nonnegative(p.slope) &&
        is_positive(p.micromole_to_mole) && is_positive(p.vpd_floor) ||
            throw(ArgumentError("Medlyn requires finite minimum_conductance ≥ 0, slope ≥ 0, and positive micromole_to_mole and vpd_floor"))
        return p
    end
end
Medlyn(fields::Vararg{Real, 4}) =
    Medlyn{scalar_type(Medlyn, fields...)}(fields...)

"""
    ScaledStomatalTarget(target, scale)
    ScaledStomatalTarget(; target, scale)

Scale the assimilation-coupled gain of a linear stomatal target
([`AbstractLinearStomatalTarget`](@ref): [`BallBerry`](@ref), [`Medlyn`](@ref), or another
`ScaledStomatalTarget`) by a dimensionless factor `scale` (`β ∈ [0, 1]`, for example a
hydraulic water-stress factor):

```math
g_{sw} = g_0 + \\beta \\cdot \\mathrm{gain} \\cdot \\frac{\\max(A_n, 0)}{C_s},
```

where `g₀` [mol H₂O m⁻² leaf s⁻¹] is the wrapped `target`'s minimum conductance, `A_n`
[μmol CO₂ m⁻² leaf s⁻¹] is net assimilation, `C_s` [Pa] is leaf-surface CO₂ partial
pressure, and `gain` [Pa mol H₂O (μmol CO₂)⁻¹] is the wrapped `target`'s assimilation-coupled
gain including the unit factor `u⁻¹ = micromole_to_mole` [mol μmol⁻¹] and total pressure `P`
[Pa] that convert leaf-surface mole fraction ``χ_s = C_s / P`` to `C_s`:
- for [`BallBerry`](@ref): ``\\mathrm{gain} = g_1 h_s u^{-1} P``;
- for [`Medlyn`](@ref): ``\\mathrm{gain} = r (1 + g_1 / \\sqrt{\\max(D_s, D_{\\min})}) u^{-1} P``,
  with ``r`` taken from `SeriesDiffusion.diffusivity_ratio`;
- for a nested `ScaledStomatalTarget(inner, β₁)`: ``\\mathrm{gain} = β_1 \\, \\mathrm{gain}_{\\mathrm{inner}}``.

At fixed leaf-surface drivers this equals the linear interpolation
``g_0 + \\beta (g_{\\mathrm{target}} - g_0)``. Usable directly in
[`target_conductance`](@ref) and inside [`SteadyStateStomata`](@ref),
[`PrognosticStomata`](@ref), and [`equilibrium_gas_exchange`](@ref).

**Domain.** The unscaled `gain` of `target` times the assimilation rate ``\\max(A_n, 0)``
(the product the law forms, in the law's units) must be finite. Inside that domain, `scale`
multiplies `gain` in one shared expression used by both [`target_conductance`](@ref) and
[`equilibrium_gas_exchange`](@ref); a plain floating-point `scale = 1` is bitwise identical
to `target` at both entry points (a `scale` carried as a `Dual`, even with zero tangent,
takes the package's dual-number solve path, whose primal may differ in the last bits);
`scale = 0` returns `g₀`; and derivatives with respect to `scale` (including at a seeded
zero) follow the linear law. Outside that domain, derivatives are unspecified, while the
primal follows:
- an exact zero primal `scale` returns `g₀` at both entry points (for valid drivers and
  diffusion);
- a non-finite scaled `gain` yields `NaN` from [`target_conductance`](@ref),
  [`stomatal_tendency`](@ref), and [`leaf_tendencies`](@ref) and
  [`EquilibriumInvalidInput`](@ref) from [`equilibrium_gas_exchange`](@ref), so the direct
  target and the solver never disagree.

Wrapping a non-linear `AbstractStomatalTarget`, mixing binary precisions, or passing a
discrete scalar throws a `MethodError` at construction. Because `scale` (hydraulic `β`)
varies from leaf to leaf and step to step, any continuous value is stored without throwing;
values outside `[0, 1]` or non-finite values yield `NaN` in [`target_conductance`](@ref),
[`stomatal_tendency`](@ref), and [`leaf_tendencies`](@ref) and
[`EquilibriumInvalidInput`](@ref) in [`equilibrium_gas_exchange`](@ref). Humidity-driver
and diffusivity-ratio checks delegate to `target`.
"""
Base.@kwdef struct ScaledStomatalTarget{
    T <: AbstractLinearStomatalTarget, FT <: Real,
} <: AbstractLinearStomatalTarget
    target::T
    scale::FT
    ScaledStomatalTarget{T, FT}(fields::Vararg{
        Any,
        2,
    }) where {
        T <: AbstractLinearStomatalTarget, FT <: Real,
    } =
        new{T, FT}(continuous_fields(FT, ScaledStomatalTarget{T, FT}, fields)...)
end
ScaledStomatalTarget(target::AbstractLinearStomatalTarget, scale::Real) =
    ScaledStomatalTarget{typeof(target), scalar_type(ScaledStomatalTarget, scale)}(target, scale)

"""
    SteadyStateStomata(target)
    SteadyStateStomata(; target)

Wrap an [`AbstractStomatalTarget`](@ref) for steady-state stomatal target
evaluation and coupled [`equilibrium_gas_exchange`](@ref) solves.
"""
Base.@kwdef struct SteadyStateStomata{T <: AbstractStomatalTarget} <: AbstractStomatalModel
    target::T
end

"""
    PrognosticStomata(; target, opening_timescale, closing_timescale)
    PrognosticStomata(target, opening_timescale, closing_timescale)

Parameterize first-order prognostic stomatal conductance relaxation
(Liu et al. 2024, Eq. 3) with independent positive finite `opening_timescale`
and `closing_timescale` [s].

Parameters are immutable; the caller owns [`StomatalState`](@ref) and time stepping.
"""
Base.@kwdef struct PrognosticStomata{T <: AbstractStomatalTarget, FT <: Real} <:
                   AbstractStomatalModel
    target::T
    opening_timescale::FT
    closing_timescale::FT
    function PrognosticStomata{T, FT}(fields::Vararg{
        Any,
        3,
    }) where {
        T <: AbstractStomatalTarget, FT <: Real,
    }
        p = new{T, FT}(continuous_fields(FT, PrognosticStomata{T, FT}, fields)...)
        is_positive(p.opening_timescale) && is_positive(p.closing_timescale) ||
            throw(ArgumentError("stomatal timescales must be positive and finite"))
        return p
    end
end
PrognosticStomata(
    target::AbstractStomatalTarget, opening_timescale::Real, closing_timescale::Real,
) =
    PrognosticStomata{
        typeof(target), scalar_type(PrognosticStomata, opening_timescale, closing_timescale),
    }(
        target,
        opening_timescale,
        closing_timescale,
    )

# Domain of the target itself: fixed targets are validated on the host; per-leaf
# `ScaledStomatalTarget` carries a runtime `scale ∈ [0, 1]` checked here at every entry point.
@inline valid_stomatal_target(::AbstractStomatalTarget) = true
@inline valid_stomatal_target(p::ScaledStomatalTarget) =
    is_fraction(p.scale) && valid_stomatal_target(p.target)

# Domain of the stomatal drivers for a target law, shared by the target, the tendency,
# `leaf_tendencies` and the equilibrium solver: valid target parameters, finite assimilation
# of either sign, finite nonnegative surface CO₂ that is positive whenever assimilation is
# (uptake from zero CO₂ has no steady state), positive finite pressure, and the humidity
# driver of the law (`valid_humidity`).
@inline valid_stomatal_drivers(p::AbstractStomatalTarget, d::StomatalDrivers) =
    valid_stomatal_target(p) &&
    is_finite(d.assimilation) && is_nonnegative(d.surface_co2) &&
    (is_positive(d.surface_co2) || !exceeds(d.assimilation, zero(d.assimilation))) &&
    is_positive(d.pressure) && valid_humidity(p, d.relative_humidity, d.vpd)

# Each law checks only the humidity driver it reads: Ball–Berry the relative humidity
# (in [0, 1]), Medlyn the vapour pressure deficit (finite; values below `vpd_floor`,
# including negative ones, are floored). The other driver is ignored and may be `NaN`.
@inline valid_humidity(::BallBerry, relative_humidity, vpd) = is_fraction(relative_humidity)
@inline valid_humidity(::Medlyn, relative_humidity, vpd) = is_finite(vpd)
@inline valid_humidity(p::ScaledStomatalTarget, relative_humidity, vpd) =
    valid_humidity(p.target, relative_humidity, vpd)

# Only laws that read the H₂O/CO₂ diffusivity ratio from `SeriesDiffusion` require it to be valid.
@inline valid_target_diffusion(::BallBerry, ::SeriesDiffusion) = true
@inline valid_target_diffusion(::Medlyn, diffusion::SeriesDiffusion) =
    is_positive(diffusion.diffusivity_ratio)
@inline valid_target_diffusion(p::ScaledStomatalTarget, diffusion::SeriesDiffusion) =
    valid_target_diffusion(p.target, diffusion)

# Shared linear stomatal target helpers: base target unwrapping, minimum conductance,
# exact-zero and exact-one scale detection, Medlyn sensitivity factor, and compile-time
# scalar return type.
@inline base_stomatal_target(p::BallBerry) = p
@inline base_stomatal_target(p::Medlyn) = p
@inline base_stomatal_target(p::ScaledStomatalTarget) = base_stomatal_target(p.target)

@inline stomatal_minimum_conductance(p::BallBerry) = p.minimum_conductance
@inline stomatal_minimum_conductance(p::Medlyn) = p.minimum_conductance
@inline stomatal_minimum_conductance(p::ScaledStomatalTarget) =
    stomatal_minimum_conductance(p.target)

@inline exact_zero_scale(::BallBerry) = false
@inline exact_zero_scale(::Medlyn) = false
@inline exact_zero_scale(p::ScaledStomatalTarget) =
    exact_zero_scalar(p.scale) || exact_zero_scale(p.target)

@inline exact_one_scalar(x::AbstractFloat) = isone(x)
@inline exact_one_scalar(x::Real) = isone(primal_scalar(x)) && has_zero_tangent(x)

@inline exact_one_scale(::BallBerry) = true
@inline exact_one_scale(::Medlyn) = true
@inline exact_one_scale(p::ScaledStomatalTarget) =
    exact_one_scalar(p.scale) && exact_one_scale(p.target)

@inline medlyn_sensitivity(p::Medlyn, drivers) =
    one(drivers.vpd) + p.slope / sqrt(primal_max(drivers.vpd, p.vpd_floor))

@inline target_scalar_type(
    ::BallBerry{FT}, ::Union{StomatalDrivers{D}, GasExchangeEnvironment{D}}, ::SeriesDiffusion,
) where {FT, D} = promote_type(FT, D)
@inline target_scalar_type(
    ::Medlyn{FT}, ::Union{StomatalDrivers{D}, GasExchangeEnvironment{D}}, ::SeriesDiffusion{DF},
) where {FT, D, DF} = promote_type(FT, D, DF)
@inline target_scalar_type(
    p::ScaledStomatalTarget{T, FT}, drivers, diffusion::SeriesDiffusion,
) where {T, FT} = promote_type(FT, target_scalar_type(p.target, drivers, diffusion))

# Shared `(g0, gain)` coefficients for linear stomatal targets of the form
# `g_sw = g0 + gain * max(A_n, 0) / C_s`, where `gain` has units
# [Pa mol H₂O (μmol CO₂)⁻¹]. `drivers` supplies `pressure`, `relative_humidity`, and `vpd`
# (`StomatalDrivers` or `GasExchangeEnvironment`). Both `target_conductance` (for wrapped
# targets) and `equilibrium_gas_exchange` obtain scaled gain here in the same operation
# order. More general optimality laws must provide their own closure rather than forcing
# them into this linear form.
@inline stomatal_target_coefficients(p::BallBerry, drivers, ::SeriesDiffusion) =
    (
        p.minimum_conductance,
        p.slope * drivers.relative_humidity * p.micromole_to_mole * drivers.pressure,
    )
@inline stomatal_target_coefficients(p::Medlyn, drivers, diffusion::SeriesDiffusion) =
    (
        p.minimum_conductance,
        diffusion.diffusivity_ratio * medlyn_sensitivity(p, drivers) *
        p.micromole_to_mole * drivers.pressure,
    )
@inline function stomatal_target_coefficients(
    p::ScaledStomatalTarget, drivers, diffusion::SeriesDiffusion,
)
    g0 = stomatal_minimum_conductance(p.target)
    S = target_scalar_type(p, drivers, diffusion)
    exact_zero_scale(p) && return (g0, zero(S))
    _, inner_gain = stomatal_target_coefficients(p.target, drivers, diffusion)
    is_zero(p.scale) && !is_finite(inner_gain) && return (g0, zero(S))
    return (g0, S(p.scale * inner_gain))
end

# Humidity-free uptake coefficients `(g0, alpha)` [mol H₂O m⁻² s⁻¹, Pa mol H₂O (μmol CO₂)⁻¹]
# for surface-humidity stomatal closures, where `k = alpha * max(A_n, 0) / C_s` multiplies
# the leaf-surface humidity response `h_s(g_sw)` (Ball–Berry) or `1 + g1 / sqrt(max(D_s, D_min))`
# (Medlyn). Water stress (`ScaledStomatalTarget`) scales `alpha`, i.e., the whole gain above `g0`.
@inline stomatal_uptake_coefficients(p::BallBerry, drivers, ::SeriesDiffusion) =
    (p.minimum_conductance, p.slope * p.micromole_to_mole * drivers.pressure)
@inline stomatal_uptake_coefficients(p::Medlyn, drivers, diffusion::SeriesDiffusion) =
    (p.minimum_conductance, diffusion.diffusivity_ratio * p.micromole_to_mole * drivers.pressure)
@inline function stomatal_uptake_coefficients(
    p::ScaledStomatalTarget, drivers, diffusion::SeriesDiffusion,
)
    g0 = stomatal_minimum_conductance(p.target)
    S = target_scalar_type(p, drivers, diffusion)
    exact_zero_scale(p) && return (g0, zero(S))
    _, inner_alpha = stomatal_uptake_coefficients(p.target, drivers, diffusion)
    is_zero(p.scale) && !is_finite(inner_alpha) && return (g0, zero(S))
    return (g0, S(p.scale * inner_alpha))
end

"""
    target_conductance(target, drivers::StomatalDrivers, diffusion::SeriesDiffusion)
    target_conductance(stomatal_model, drivers::StomatalDrivers, diffusion::SeriesDiffusion)
    target_conductance(leaf, drivers::StomatalDrivers, diffusion::SeriesDiffusion)

Evaluate the steady-state stomatal H₂O conductance target [mol H₂O m⁻² leaf s⁻¹] of a
[`BallBerry`](@ref), [`Medlyn`](@ref), or [`ScaledStomatalTarget`](@ref) target (directly,
in a [`SteadyStateStomata`](@ref) or [`PrognosticStomata`](@ref), or in a
[`LeafModel`](@ref)) for `drivers`, or return `nothing` for [`NoStomatalDynamics`](@ref).

`diffusion` is the leaf's CO₂ diffusion path; its `diffusivity_ratio` is the H₂O/CO₂ ratio
``r`` of the Medlyn law (the one value the stomatal law and the diffusion share). Ball–Berry
does not use it (its slope already includes the ratio).

Drivers or `ScaledStomatalTarget` scales outside their domain give `NaN`, never the minimum
conductance: non-finite assimilation, negative or non-finite surface CO₂ (zero only without
net uptake), non-positive or non-finite pressure, a `ScaledStomatalTarget` scale outside
`[0, 1]` or non-finite, a `ScaledStomatalTarget` whose scaled `gain` is not finite, and an
invalid humidity driver of the law: relative humidity outside `[0, 1]` for Ball–Berry, a
non-finite VPD for Medlyn. Each law checks only the driver it uses; the other may be `NaN`.
Net assimilation ≤ 0 (or an exact zero primal scale in `ScaledStomatalTarget`) gives the
minimum conductance `g₀`.
"""
@inline function target_conductance(p::BallBerry, d::StomatalDrivers, diffusion::SeriesDiffusion)
    require_compatible(target_conductance, p, d, diffusion)
    pos_assim =
        exceeds(d.assimilation, zero(d.assimilation)) ? d.assimilation : zero(d.assimilation)
    uptake = pos_assim * p.micromole_to_mole
    S = typeof(p.minimum_conductance +
           p.slope * uptake * d.relative_humidity * d.pressure / d.surface_co2)
    valid_stomatal_drivers(p, d) || return S(NaN)
    (exact_zero_scalar(uptake) ||
     (iszero(primal_scalar(uptake)) && iszero(primal_scalar(d.surface_co2)))) &&
        return S(p.minimum_conductance)
    return S(p.minimum_conductance +
             p.slope * uptake * d.relative_humidity * d.pressure / d.surface_co2)
end

@inline function target_conductance(p::Medlyn, d::StomatalDrivers, diffusion::SeriesDiffusion)
    require_compatible(target_conductance, p, d, diffusion)
    ratio = diffusion.diffusivity_ratio
    pos_assim =
        exceeds(d.assimilation, zero(d.assimilation)) ? d.assimilation : zero(d.assimilation)
    uptake = pos_assim * p.micromole_to_mole
    S = typeof(p.minimum_conductance + p.slope + ratio + p.vpd_floor +
           uptake * d.pressure / d.surface_co2 + d.vpd)
    valid_stomatal_drivers(p, d) && is_positive(ratio) || return S(NaN)
    (exact_zero_scalar(uptake) ||
     (iszero(primal_scalar(uptake)) && iszero(primal_scalar(d.surface_co2)))) &&
        return S(p.minimum_conductance)
    sensitivity = medlyn_sensitivity(p, d)
    return S(p.minimum_conductance + ratio * sensitivity * uptake * d.pressure / d.surface_co2)
end

@inline function target_conductance(
    p::ScaledStomatalTarget, d::StomatalDrivers, diffusion::SeriesDiffusion,
)
    require_compatible(target_conductance, p, d, diffusion)
    S = target_scalar_type(p, d, diffusion)
    valid_stomatal_drivers(p, d) && valid_target_diffusion(p, diffusion) || return S(NaN)
    g0, gain = stomatal_target_coefficients(p, d, diffusion)
    is_nonnegative(gain) || return S(NaN)
    exact_one_scale(p) && return S(target_conductance(base_stomatal_target(p), d, diffusion))
    pos_assim =
        exceeds(d.assimilation, zero(d.assimilation)) ? d.assimilation : zero(d.assimilation)
    (exact_zero_scalar(pos_assim) || exact_zero_scalar(gain) ||
     (iszero(primal_scalar(pos_assim)) && iszero(primal_scalar(d.surface_co2)))) &&
        return S(g0)
    return S(g0 + gain * pos_assim / d.surface_co2)
end

@inline target_conductance(
    p::Union{
        SteadyStateStomata, PrognosticStomata,
    }, d::StomatalDrivers, diffusion::SeriesDiffusion, water...,
) = target_conductance(p.target, d, diffusion, water...)
@inline target_conductance(::NoStomatalDynamics, ::StomatalDrivers, ::SeriesDiffusion) = nothing

# `g_sw` [mol H₂O m⁻² s⁻¹] and `∂g_sw/∂k` at the uptake factor `k = coeff A_n / C_s` > 0, where `coeff`
# is the gain of the humidity at the leaf surface (`PrescribedLeafHumidity`) or, with
# `WaterVaporDiffusion`, the humidity-free coefficient of `stomatal_uptake_coefficients`. `air` holds
# `relative_humidity` and `vpd`.
@inline conductance_at_uptake(
    ::AbstractLinearStomatalTarget, ::PrescribedLeafHumidity, air, g0, k,
) =
    (g0 + k, one(k))

@inline function conductance_at_uptake(::BallBerry, water::WaterVaporDiffusion, air, g0, k)
    gb, ha = water.boundary_conductance_water, air.relative_humidity
    is_finite(gb) || return g0 + k * ha, ha
    # x = g_sw - g0 ≥ 0 solves x² + 2 b x - k h = 0, without cancellation for either sign of b.
    b = (g0 + gb - k) / 2
    h = g0 + gb * ha
    root = sqrt(b^2 + k * h)
    x = is_positive(b) ? k * h / (b + root) : root - b
    return g0 + x, (x + h) / (2 * root)
end

@inline function conductance_at_uptake(p::Medlyn, water::WaterVaporDiffusion, air, g0, k)
    gb, da = water.boundary_conductance_water, air.vpd
    if !is_finite(gb) || is_at_most(da, p.vpd_floor)
        ψ = medlyn_sensitivity(p, air)
        return g0 + k * ψ, ψ
    end
    # Above the floor of D_s, u = sqrt(g_sw + g_bw) solves u² - m u - (g0 + k + g_bw) = 0.
    half_m = k * p.slope / sqrt(da * gb) / 2
    root = sqrt(half_m^2 + g0 + k + gb)
    gs = g0 + k + 2 * half_m * (half_m + root)
    ds = da / (1 + gs / gb)
    exceeds(ds, p.vpd_floor) && return gs, (1 + half_m / root) * (1 + p.slope / sqrt(ds))
    ψ = 1 + p.slope / sqrt(p.vpd_floor)
    return g0 + k * ψ, ψ
end

"""
    target_conductance(target, drivers::StomatalDrivers, diffusion, water::WaterVaporDiffusion)

The steady-state conductance [mol H₂O m⁻² leaf s⁻¹] at given net assimilation and leaf-surface CO₂,
with `drivers.relative_humidity` and `drivers.vpd` those of the air outside the boundary layer
`water`. The humidity at the leaf surface and the conductance are solved together, in closed form
(see [`equilibrium_gas_exchange`](@ref)).
"""
@inline function target_conductance(
    p::AbstractLinearStomatalTarget, d::StomatalDrivers, diffusion::SeriesDiffusion,
    water::WaterVaporDiffusion,
)
    require_compatible(target_conductance, p, d, diffusion, water)
    S = promote_type(target_scalar_type(p, d, diffusion), typeof(water.boundary_conductance_water))
    valid_stomatal_drivers(p, d) && valid_target_diffusion(p, diffusion) &&
    is_positive_or_inf(water.boundary_conductance_water) || return S(NaN)
    g0, coeff = stomatal_uptake_coefficients(p, d, diffusion)
    exceeds(d.assimilation, zero(d.assimilation)) && !exact_zero_scalar(coeff) || return S(g0)
    return S(first(conductance_at_uptake(
        base_stomatal_target(p), water, d, g0, coeff * d.assimilation / d.surface_co2,
    )))
end

"""
    stomatal_tendency(model_or_leaf, state::StomatalState, drivers::StomatalDrivers,
        diffusion::SeriesDiffusion)

Compute the stomatal H₂O conductance rate of change ``\\mathrm{d}g_{sw}/\\mathrm{d}t``
[mol H₂O m⁻² leaf s⁻²] without mutating `state` (`0` for [`NoStomatalDynamics`](@ref)).
`diffusion` supplies the diffusivity ratio of the target, as in [`target_conductance`](@ref).
Invalid drivers (see [`target_conductance`](@ref)) or a negative or non-finite state
conductance give `NaN`; a closed state (`conductance = 0`) is valid.
"""
@inline function stomatal_tendency(
    p::PrognosticStomata, state::StomatalState, d::StomatalDrivers, diffusion::SeriesDiffusion,
)
    require_compatible(stomatal_tendency, p, state, d, diffusion)
    target = target_conductance(p, d, diffusion)
    tau = exceeds(target, state.conductance) ? p.opening_timescale : p.closing_timescale
    tendency = (target - state.conductance) / tau
    return is_nonnegative(state.conductance) ? tendency : oftype(tendency, NaN)
end

@inline stomatal_tendency(
    ::NoStomatalDynamics, state::StomatalState, ::StomatalDrivers, ::SeriesDiffusion,
) =
    zero(state.conductance)

@inline stomatal_outputs(p::PrognosticStomata, state, drivers, diffusion) =
    (;
        conductance_target = target_conductance(p, drivers, diffusion),
        conductance_tendency = stomatal_tendency(p, state, drivers, diffusion),
    )
@inline function stomatal_outputs(::NoStomatalDynamics, state, drivers, diffusion)
    S = typeof(state.conductance + zero(drivers.assimilation))
    return (; conductance_target = S(state.conductance), conductance_tendency = zero(S))
end
