# Gain-scaled stomatal target (`ScaledStomatalTarget`): construction, non-throwing per-leaf
# scale validation, linear-target restriction, frozen f374fc2 bitwise parity, finite
# unscaled gain * max(A_n, 0) domain contract (including exact zero primal scale and
# non-finite scaled gain outside the domain, unwrapped base behavior for extreme Ball-Berry
# slopes), intermediate scaling against direct formulas and independent 256-bit BigFloat
# bracketed roots (FvCB and Cytochrome), PrognosticStomata use, zero-minimum-conductance /
# zero-gain guards (including near β_crit vs g0 = 1e-12 reference), precision, inference,
# zero allocations, and throw-free pointwise kernel `code_typed`.

struct _TestNonLinearStomatalTarget <: LeafPhotosynthesis.AbstractStomatalTarget end

function scaled_case(::Type{FT}) where {FT}
    p = read_bonan_parameters(FT, parameter_path)
    settings = read_bonan_parameters(FT, joinpath(EXAMPLES, "parameters", "core_exchange.toml"))
    leaf, diffusion = core_leaf(FT, p, settings)
    env = core_environment(FT, p, settings)
    solver = core_solver(FT, settings)
    bisector = core_solver(FT, settings; method = Bisection())
    s = settings["stomata"]
    bb = leaf.stomata.target
    md = Medlyn{FT}(;
        minimum_conductance = s["minimum_conductance"],
        slope = s["medlyn_slope"],
        micromole_to_mole = s["micromole_to_mole"],
        vpd_floor = s["vpd_floor"],
    )
    stress = setup_cytochrome_stress(FT)
    return (; leaf, photo = leaf.photosynthesis, diffusion, env, solver, bisector, bb, md, stress)
end

# Independent high-precision bracketed equilibrium for a gain-scaled target given any
# BigFloat demand function A_n(Cc).
function reference_scaled_equilibrium_from_demand(
    demand, target::ScaledStomatalTarget, env, diffusion,
)
    ca, pressure, conversion =
        BigFloat(env.ambient_co2), BigFloat(env.pressure), BigFloat(diffusion.mole_to_micromole)
    rb, rm, ratio = inv(BigFloat(diffusion.boundary_conductance_co2)),
    inv(BigFloat(diffusion.mesophyll_conductance)),
    BigFloat(diffusion.diffusivity_ratio)
    inner = target.target
    scale = BigFloat(target.scale)
    g0 = BigFloat(inner.minimum_conductance)
    function residual(c)
        a = demand(c)
        cs = ca - a * pressure / conversion * rb
        if a > 0 && cs <= 0
            return -one(c)
        end
        gs = g0
        if a > 0
            slope = BigFloat(inner.slope)
            factor =
                inner isa BallBerry ? slope * BigFloat(env.relative_humidity) :
                ratio * (1 + slope / sqrt(max(BigFloat(env.vpd), BigFloat(inner.vpd_floor))))
            gs += scale * factor * a * BigFloat(inner.micromole_to_mole) * pressure / cs
        end
        return ca - c - a * pressure / conversion * (rb + ratio / gs + rm)
    end
    lo, hi = BigFloat(0),
    ca + max(
        -demand(BigFloat(0)), 0,
    ) * pressure / conversion * (rb + ratio / g0 + rm)
    for _ in 1:200
        mid = (lo + hi) / 2
        if residual(mid) > 0
            lo = mid
        else
            hi = mid
        end
    end
    cc = (lo + hi) / 2
    a = demand(cc)
    cs = ca - a * pressure / conversion * rb
    gs = g0
    if a > 0
        slope = BigFloat(inner.slope)
        factor =
            inner isa BallBerry ? slope * BigFloat(env.relative_humidity) :
            ratio * (1 + slope / sqrt(max(BigFloat(env.vpd), BigFloat(inner.vpd_floor))))
        gs += scale * factor * a * BigFloat(inner.micromole_to_mole) * pressure / cs
    end
    return cc, a, gs
end

reference_scaled_equilibrium(p::C3Photosynthesis, target::ScaledStomatalTarget, env, diffusion) =
    reference_scaled_equilibrium_from_demand(reference_demand(p, env), target, env, diffusion)

# Independent 256-bit BigFloat Johnson & Berry (2021) demand directly from Eqs. 7–16
# (without sharing the production c1/c2 shortcuts) for scaled Cytochrome root checks.
function reference_cytochrome_demand(p::CytochromePhotosynthesis, env)
    rates = biochemical_rates(p.temperature, env.temperature, env.oxygen)
    vc = BigFloat(rates.vcmax)
    vq = BigFloat(rates.vqmax)
    rd = BigFloat(rates.respiration)
    kc = BigFloat(rates.kc)
    ko = BigFloat(rates.ko)
    gamma = BigFloat(rates.gamma_star)
    nl = BigFloat(rates.linear_atp_per_electron)
    nc = BigFloat(rates.cyclic_atp_per_electron)
    o2 = BigFloat(env.oxygen)
    et = p.electron_transport
    q1_exc = (big(1) - BigFloat(et.psii_fraction)) * BigFloat(env.absorbed_par)
    j1_light = BigFloat(et.psi_maximum_yield) * q1_exc
    j1_avail = iszero(vq + j1_light) ? big(0) : (vq * j1_light) / (vq + j1_light)
    s = p.stoichiometry
    ec = BigFloat(s.electrons_per_carboxylation)
    eg = BigFloat(s.electrons_per_photorespiratory_co2)
    ac = BigFloat(s.atp_per_carboxylation)
    ag = BigFloat(s.atp_per_photorespiratory_co2)
    function demand(c)
        cap_c = vc / (c + kc * (big(1) + o2 / ko))
        lef_cost = ec * c + eg * gamma
        cap_j = if iszero(lef_cost)
            c1 = (big(1) - nl / nc) * ec + ac / nc
            c2 = (big(1) - nl / nc) * eg + ag / nc
            j1_avail / (c1 * c + c2 * gamma)
        else
            eta = big(1) - nl / nc + (ac * c + ag * gamma) / (lef_cost * nc)
            (j1_avail / eta) / lef_cost
        end
        cap = if p.limitation isa MinimumLimitation
            min(cap_c, cap_j)
        else
            theta = BigFloat(p.limitation.curvature)
            (cap_c + cap_j - sqrt((cap_c + cap_j)^2 - 4 * theta * cap_c * cap_j)) / (2 * theta)
        end
        excess = p.assimilation_sign isa SignedAssimilation ? c - gamma : max(c - gamma, big(0))
        return cap * excess - rd
    end
    return demand
end

reference_scaled_equilibrium(
    p::CytochromePhotosynthesis, target::ScaledStomatalTarget, env, diffusion,
) =
    reference_scaled_equilibrium_from_demand(
        reference_cytochrome_demand(p, env), target, env, diffusion,
    )

# Specialize on the function and argument types (Julia 1.10 does not for a plain vararg).
scaled_allocations(f::F, args::Vararg{Any, N}) where {F, N} = (f(args...); @allocated f(args...))

function ir_throw_lines(f, types)
    ir, _ = only(code_typed(f, types; optimize = true))
    return [
        string(stmt) for stmt in ir.code if occursin("throw", string(stmt)) ||
            occursin("ArgumentError", string(stmt)) || occursin("MethodError", string(stmt))
    ]
end

# Pointwise kernel helpers that construct ScaledStomatalTarget from a runtime β inside the kernel.
_kernel_target_conductance(target, beta, drivers, diffusion) =
    target_conductance(ScaledStomatalTarget(target, beta), drivers, diffusion)
_kernel_equilibrium(photo, target, beta, env, diffusion, solver) =
    equilibrium_gas_exchange(
        photo, SteadyStateStomata(ScaledStomatalTarget(target, beta)), env, diffusion,
        PrescribedLeafHumidity(), solver,
    )

# Frozen bitwise fixture computed directly from base revision f374fc2 (not from HEAD).
const _F374_TARGET_BITS_F32 = (
    bb = (
        lit = (0x3e77572b, 0x39113474),
        low_a = (0x3cceecdb, 0xb998b0cf),
        dark = (0x3c23d70a, 0xb9a60648),
        zero_a = (0x3c23d70a, 0xb9a60648),
    ),
    md = (
        lit = (0x3e932839, 0x3998c55e),
        low_a = (0x3d0931dc, 0xb9917e94),
        dark = (0x3c23d70a, 0xb9a60648),
        zero_a = (0x3c23d70a, 0xb9a60648),
    ),
)
const _F374_TARGET_BITS_F64 = (
    bb = (
        lit = (0x3fceeae560418938, 0x3f22268e986d021b),
        low_a = (0x3f99dd9b66492d69, 0xbf331619bfd76d2a),
        dark = (0x3f847ae147ae147b, 0xbf34c0c8fa210a83),
        zero_a = (0x3f847ae147ae147b, 0xbf34c0c8fa210a83),
    ),
    md = (
        lit = (0x3fd265072d91b650, 0x3f3318abf4f8df9d),
        low_a = (0x3fa1263b717f9682, 0xbf322fd28cfe0a38),
        dark = (0x3f847ae147ae147b, 0xbf34c0c8fa210a83),
        zero_a = (0x3f847ae147ae147b, 0xbf34c0c8fa210a83),
    ),
)
const _F374_EQ_BITS_F32 = (
    bb = (
        lit = (
            newton = (0x41aea01e, 0x4124f2bd, 0x3e24707f, 4),
            bisect = (0x41aea014, 0x4124f2b3, 0x3e247076, 20),
        ),
        dark = (
            newton = (0x425690d9, 0xbf666666, 0x3c23d70a, 0),
            bisect = (0x425690d9, 0xbf666666, 0x3c23d70a, 0),
        ),
    ),
    md = (
        lit = (
            newton = (0x41bf3200, 0x4135d6e0, 0x3e7531a6, 4),
            bisect = (0x41bf3216, 0x4135d6f7, 0x3e7531c7, 20),
        ),
        dark = (
            newton = (0x425690d9, 0xbf666666, 0x3c23d70a, 0),
            bisect = (0x425690d9, 0xbf666666, 0x3c23d70a, 0),
        ),
    ),
)
const _F374_EQ_BITS_F64 = (
    bb = (
        lit = (
            newton = (0x4035d404bd6a65b2, 0x40249e58785354d2, 0x3fc48e1086ac9ee7, 5),
            bisect = (0x4035d404bd703a6b, 0x40249e5878596822, 0x3fc48e1086b27568, 32),
        ),
        dark = (
            newton = (0x404ad21b328b6d86, 0xbfeccccccccccccc, 0x3f847ae147ae147b, 0),
            bisect = (0x404ad21b328b6d86, 0xbfeccccccccccccc, 0x3f847ae147ae147b, 0),
        ),
    ),
    md = (
        lit = (
            newton = (0x4037e64048d44755, 0x4026badc242c0ef5, 0x3fcea634f00f93d0, 5),
            bisect = (0x4037e64048d2f194, 0x4026badc242aba1f, 0x3fcea634f00dcdd6, 35),
        ),
        dark = (
            newton = (0x404ad21b328b6d86, 0xbfeccccccccccccc, 0x3f847ae147ae147b, 0),
            bisect = (0x404ad21b328b6d86, 0xbfeccccccccccccc, 0x3f847ae147ae147b, 0),
        ),
    ),
)

const _F374_MD_OV_NEXTFLOAT_F32 = (0x3c23d70a, 0xb9a60648)
const _F374_MD_OV_NEXTFLOAT_F64 = (0x3f847ae147ae147b, 0xbf34c0c8fa210a83)
const _F374_EQ_G0_ZERO_BITS_F32 = (
    newton = (0x41aa61a6, 0x41208042, 0x3e15ede8, 3),
    bisect = (0x41aa61a2, 0x4120803d, 0x3e15ede3, 18),
)
const _F374_EQ_G0_ZERO_BITS_F64 = (
    newton = (0x40354c34d9422443, 0x402410083197d4b1, 0x3fc2bdbccf96c7d2, 4),
    bisect = (0x40354c34d93d24e8, 0x4024100831929076, 0x3fc2bdbccf91ba3f, 29),
)

@testset "ScaledStomatalTarget construction, linear-target restriction, and non-throwing validation" begin
    for FT in (Float32, Float64)
        c = scaled_case(FT)
        d = c.diffusion
        state = StomatalState(FT(0.2))
        lit_drv = StomatalDrivers{FT}(12.5, 32.0, 101325.0, 0.65, 1400.0)
        dark_drv = StomatalDrivers{FT}(-0.9, 41.5, 101325.0, 0.65, 1400.0)
        dark_env = GasExchangeEnvironment(c.env.temperature, zero(FT), c.env.ambient_co2,
            c.env.oxygen, c.env.pressure, c.env.relative_humidity, c.env.vpd)
        bb = BallBerry{FT}(0.01, 9.0, 1e-6)
        md = Medlyn{FT}(0.01, 126.49, 1e-6, 50.0)
        for base in (bb, md)
            s_pos = @inferred ScaledStomatalTarget(base, FT(0.5))
            s_kw = @inferred ScaledStomatalTarget(; target = base, scale = FT(0.5))
            @test s_pos === s_kw
            @test s_pos isa ScaledStomatalTarget{typeof(base), FT}
            @test s_pos isa LeafPhotosynthesis.AbstractLinearStomatalTarget
            @test s_pos isa LeafPhotosynthesis.AbstractStomatalTarget
            @test isbitstype(typeof(s_pos))
            @test ScaledStomatalTarget(base, zero(FT)).scale === zero(FT)
            @test ScaledStomatalTarget(base, one(FT)).scale === one(FT)
            # Negative zero lies in [0, 1] and is accepted.
            @test ScaledStomatalTarget(base, -zero(FT)) isa ScaledStomatalTarget{typeof(base), FT}
            # Nested wrapping composes.
            nested = @inferred ScaledStomatalTarget(s_pos, FT(0.4))
            @test isbitstype(typeof(nested))
            # Per-leaf non-throwing contract: out-of-domain or NaN scales construct without
            # throwing and produce NaN / EquilibriumInvalidInput at every entry point.
            for bad_scale in (
                FT(-1e-6), FT(-0.5), FT(1.0) + eps(FT), FT(1.5), FT(NaN), FT(Inf), FT(-Inf),
            )
                bad_pos = @inferred ScaledStomatalTarget(base, bad_scale)
                bad_kw = @inferred ScaledStomatalTarget(; target = base, scale = bad_scale)
                @test bad_pos isa ScaledStomatalTarget{typeof(base), FT}
                @test bad_kw isa ScaledStomatalTarget{typeof(base), FT}
                @test isnan(target_conductance(bad_pos, lit_drv, d))
                @test isnan(target_conductance(bad_pos, dark_drv, d))
                prog_bad = PrognosticStomata(bad_pos, FT(300), FT(600))
                @test isnan(stomatal_tendency(prog_bad, state, lit_drv, d))
                leaf_bad = LeafModel(;
                    photosynthesis = c.photo, stomata = prog_bad, oxygen = c.leaf.oxygen,
                )
                @test !is_valid(leaf_tendencies(leaf_bad, c.env, state, d))
                for env_i in (c.env, dark_env)
                    sol_bad = equilibrium_gas_exchange(
                        c.photo, SteadyStateStomata(bad_pos), env_i, d,
                        PrescribedLeafHumidity(),
                        c.solver,
                    )
                    @test sol_bad.status == EquilibriumInvalidInput && !is_valid(sol_bad)
                    @test isnan(sol_bad.stomatal_conductance) &&
                          isnan(sol_bad.exchange.net_assimilation)
                end
                # Nested invalid inner scale under a valid (even zero) outer scale still invalidates.
                nested_bad = ScaledStomatalTarget(bad_pos, zero(FT))
                @test isnan(target_conductance(nested_bad, lit_drv, d))
                @test equilibrium_gas_exchange(
                    c.photo, SteadyStateStomata(nested_bad), c.env, d, PrescribedLeafHumidity(),
                    c.solver,
                ).status ==
                      EquilibriumInvalidInput
            end
            # Mixed precision and discrete scalars throw MethodError (static type checks).
            other = FT === Float32 ? Float64 : Float32
            @test_throws MethodError ScaledStomatalTarget(base, other(0.5))
            for discrete in (0, 1, true, 1 // 2, π)
                @test_throws MethodError ScaledStomatalTarget(base, discrete)
            end
        end
        # Non-linear AbstractStomatalTarget subtypes are rejected statically at construction.
        @test_throws MethodError ScaledStomatalTarget(_TestNonLinearStomatalTarget(), FT(0.5))
        @test_throws MethodError ScaledStomatalTarget(;
            target = _TestNonLinearStomatalTarget(), scale = FT(0.5),
        )
        @test_throws MethodError ScaledStomatalTarget(FT(1.0), FT(0.5))
        @test_throws UndefKeywordError ScaledStomatalTarget()
    end
end

@testset "Bitwise parity with base revision f374fc2 (frozen fixture)" begin
    for FT in (Float32, Float64)
        c = scaled_case(FT)
        d = c.diffusion
        state = StomatalState(FT(0.2))
        dark_env = GasExchangeEnvironment(c.env.temperature, zero(FT), c.env.ambient_co2,
            c.env.oxygen, c.env.pressure, c.env.relative_humidity, c.env.vpd)
        t_fix = FT === Float32 ? _F374_TARGET_BITS_F32 : _F374_TARGET_BITS_F64
        e_fix = FT === Float32 ? _F374_EQ_BITS_F32 : _F374_EQ_BITS_F64
        U = FT === Float32 ? UInt32 : UInt64
        drv_cases = (
            lit = (12.5, 32.0, 101325.0, 0.65, 1400.0),
            low_a = (0.75, 18.3, 98500.0, 0.42, 2300.0),
            dark = (-0.9, 41.5, 101325.0, 0.70, 800.0),
            zero_a = (0.0, 0.0, 101325.0, 0.50, 1000.0),
        )
        for (name, base) in ((:bb, c.bb), (:md, c.md))
            s1 = ScaledStomatalTarget(base, one(FT))
            for tgt in (base, s1)
                prog = PrognosticStomata(tgt, FT(300), FT(600))
                for (lbl, vals) in pairs(drv_cases)
                    drv = StomatalDrivers{FT}(vals...)
                    g_bits, t_bits = t_fix[name][lbl]
                    @test reinterpret(U, target_conductance(tgt, drv, d)) === g_bits
                    @test reinterpret(U, stomatal_tendency(prog, state, drv, d)) === t_bits
                end
                for (elbl, env_i) in ((:lit, c.env), (:dark, dark_env)),
                    (slbl, slv) in ((:newton, c.solver), (:bisect, c.bisector))

                    cc_b, an_b, gs_b, it_ref = e_fix[name][elbl][slbl]
                    sol = equilibrium_gas_exchange(
                        c.photo, SteadyStateStomata(tgt), env_i, d, PrescribedLeafHumidity(),
                        slv,
                    )
                    @test reinterpret(U, sol.exchange.biochemical_co2) === cc_b
                    @test reinterpret(U, sol.exchange.net_assimilation) === an_b
                    @test reinterpret(U, sol.stomatal_conductance) === gs_b
                    @test sol.iterations == it_ref
                end
            end
        end
        # Zero-g0 unwrapped BallBerry(0, 9, 1e-6) with Newton and Bisection (and plain β = 1)
        # must remain bitwise identical to f374fc2 whenever f374fc2 already converged validly.
        bb0_fix = BallBerry{FT}(0.0, 9.0, 1e-6)
        g0_fix = FT === Float32 ? _F374_EQ_G0_ZERO_BITS_F32 : _F374_EQ_G0_ZERO_BITS_F64
        for tgt in (bb0_fix, ScaledStomatalTarget(bb0_fix, one(FT)))
            for (slbl, slv) in ((:newton, c.solver), (:bisect, c.bisector))
                cc_b, an_b, gs_b, it_ref = g0_fix[slbl]
                sol = equilibrium_gas_exchange(
                    c.photo, SteadyStateStomata(tgt), c.env, d, PrescribedLeafHumidity(), slv,
                )
                @test sol.status == EquilibriumConverged
                @test reinterpret(U, sol.exchange.biochemical_co2) === cc_b
                @test reinterpret(U, sol.exchange.net_assimilation) === an_b
                @test reinterpret(U, sol.stomatal_conductance) === gs_b
                @test sol.iterations == it_ref
            end
        end
        # Inside the finite-product domain, A = nextfloat(zero(FT)) is also bitwise identical at β = 1.
        drv_next_in = StomatalDrivers{FT}(
            nextfloat(zero(FT)), FT(35.0), FT(101325.0), FT(0.6), FT(1400.0),
        )
        for base in (c.bb, c.md)
            s1 = ScaledStomatalTarget(base, one(FT))
            @test target_conductance(s1, drv_next_in, d) === target_conductance(
                base, drv_next_in, d,
            )
        end
        # Outside the finite-gain domain (Medlyn unscaled gain overflows to Inf):
        # - unwrapped Medlyn at A = nextfloat(zero(FT)) stays bitwise identical to f374fc2 (g0);
        # - wrapped target with nonzero scaled gain (including β = 1) yields NaN / EquilibriumInvalidInput.
        md_ov = Medlyn{FT}(FT(0.01), floatmax(FT), FT(1e-6), one(FT))
        d_ov = SeriesDiffusion{FT}(one(FT), FT(Inf), FT(1.6), FT(1e6))
        drv_next = StomatalDrivers{FT}(
            nextfloat(zero(FT)), FT(35.0), FT(101325.0), FT(0.6), one(FT),
        )
        g_ov_bits, t_ov_bits =
            FT === Float32 ? _F374_MD_OV_NEXTFLOAT_F32 : _F374_MD_OV_NEXTFLOAT_F64
        prog_ov = PrognosticStomata(md_ov, FT(300), FT(600))
        @test reinterpret(U, target_conductance(md_ov, drv_next, d_ov)) === g_ov_bits
        @test reinterpret(U, stomatal_tendency(prog_ov, state, drv_next, d_ov)) === t_ov_bits
        s1_ov = ScaledStomatalTarget(md_ov, one(FT))
        @test isnan(target_conductance(s1_ov, drv_next, d_ov))
        @test isnan(stomatal_tendency(
            PrognosticStomata(s1_ov, FT(300), FT(600)), state, drv_next, d_ov,
        ))
    end
end

@testset "ScaledStomatalTarget endpoints, domain contract, and intermediate scaling" begin
    for FT in (Float32, Float64)
        c = scaled_case(FT)
        d = c.diffusion
        state = StomatalState(FT(0.2))
        drivers = StomatalDrivers{FT}(12.5, 32.0, 101325.0, 0.65, 1400.0)
        dark_env = GasExchangeEnvironment(c.env.temperature, zero(FT), c.env.ambient_co2,
            c.env.oxygen, c.env.pressure, c.env.relative_humidity, c.env.vpd)

        for base in (c.bb, c.md)
            g0 = base.minimum_conductance
            s1 = ScaledStomatalTarget(base, one(FT))
            s0 = ScaledStomatalTarget(base, zero(FT))
            s0_neg = ScaledStomatalTarget(base, -zero(FT))

            # β = 1: bitwise identical to unscaled target across target, prognostic, and equilibrium.
            @test target_conductance(s1, drivers, d) === target_conductance(base, drivers, d)
            @test target_conductance(SteadyStateStomata(s1), drivers, d) ===
                  target_conductance(SteadyStateStomata(base), drivers, d)
            prog_base = PrognosticStomata(base, FT(300), FT(600))
            prog_s1 = PrognosticStomata(s1, FT(300), FT(600))
            @test stomatal_tendency(prog_s1, state, drivers, d) ===
                  stomatal_tendency(prog_base, state, drivers, d)
            leaf_base = LeafModel(;
                photosynthesis = c.photo, stomata = prog_base, oxygen = c.leaf.oxygen,
            )
            leaf_s1 = LeafModel(;
                photosynthesis = c.photo, stomata = prog_s1, oxygen = c.leaf.oxygen,
            )
            @test leaf_tendencies(leaf_s1, c.env, state, d) === leaf_tendencies(
                leaf_base, c.env, state, d,
            )
            @test leaf_tendencies(leaf_s1, dark_env, state, d) === leaf_tendencies(
                leaf_base, dark_env, state, d,
            )

            for env_i in (c.env, dark_env), solver_i in (c.solver, c.bisector)
                sol_base = equilibrium_gas_exchange(
                    c.photo, SteadyStateStomata(base), env_i, d, PrescribedLeafHumidity(),
                    solver_i,
                )
                sol_s1 = equilibrium_gas_exchange(
                    c.photo, SteadyStateStomata(s1), env_i, d, PrescribedLeafHumidity(),
                    solver_i,
                )
                @test sol_s1 === sol_base
            end

            # Cytochrome model β = 1 bitwise identity.
            cyto_photo = c.stress.cyto_leaf.photosynthesis
            sol_cyto_base = equilibrium_gas_exchange(
                cyto_photo, SteadyStateStomata(base), c.env, d, PrescribedLeafHumidity(),
                c.solver,
            )
            sol_cyto_s1 = equilibrium_gas_exchange(
                cyto_photo, SteadyStateStomata(s1), c.env, d, PrescribedLeafHumidity(), c.solver,
            )
            @test sol_cyto_s1 === sol_cyto_base

            # β = 0: exact g = g0 for target_conductance and equilibrium_gas_exchange.
            @test target_conductance(s0, drivers, d) === g0
            @test target_conductance(s0_neg, drivers, d) === g0
            prog_s0 = PrognosticStomata(s0, FT(300), FT(600))
            @test stomatal_tendency(
                prog_s0, state, drivers, d,
            ) === (g0 - state.conductance) / FT(600)
            @test stomatal_tendency(
                prog_s0, StomatalState(zero(FT)), drivers, d,
            ) === (g0 - zero(FT)) / FT(300)
            sol_s0 = @inferred equilibrium_gas_exchange(
                c.photo, SteadyStateStomata(s0), c.env, d, PrescribedLeafHumidity(), c.solver,
            )
            @test is_valid(sol_s0) && sol_s0.status == EquilibriumConverged
            @test sol_s0.stomatal_conductance === g0
            # At β = 0, coupled equilibrium equals prescribed-conductance gas_exchange at gs = g0.
            fixed = gas_exchange(c.photo, c.env, StomatalState(g0), d)
            tol_c =
                c.solver.co2_atol +
                c.solver.co2_rtol * max(
                    abs(c.env.ambient_co2), abs(fixed.biochemical_co2),
                )
            tol_a = c.solver.flux_atol + c.solver.flux_rtol * abs(fixed.net_assimilation)
            @test isapprox(
                sol_s0.exchange.biochemical_co2, fixed.biochemical_co2; atol = 4tol_c,
                rtol = 64eps(FT),
            )
            @test isapprox(
                sol_s0.exchange.net_assimilation, fixed.net_assimilation; atol = 4tol_a,
                rtol = 64eps(FT),
            )
            # Dark β = 0 converges in 0 iterations with gs === g0.
            sol_s0_dark = equilibrium_gas_exchange(
                c.photo, SteadyStateStomata(s0), dark_env, d, PrescribedLeafHumidity(), c.solver,
            )
            @test is_valid(sol_s0_dark) && sol_s0_dark.iterations == 0 &&
                  sol_s0_dark.stomatal_conductance === g0

            # Domain validation still applies at β = 0 (invalid drivers give NaN, never g0),
            # while the unused humidity driver may still be NaN.
            bad_cs = StomatalDrivers{FT}(10.0, 0.0, 101325.0, 0.65, 1400.0)
            @test isnan(target_conductance(s0, bad_cs, d))
            if base isa BallBerry
                @test target_conductance(
                    s0, StomatalDrivers{FT}(10.0, 32.0, 101325.0, 0.65, NaN), d,
                ) === g0
                @test isnan(target_conductance(
                    s0, StomatalDrivers{FT}(10.0, 32.0, 101325.0, 1.5, 1400.0), d,
                ))
                @test equilibrium_gas_exchange(c.photo, SteadyStateStomata(s0),
                    GasExchangeEnvironment(c.env.temperature, c.env.absorbed_par, c.env.ambient_co2,
                        c.env.oxygen, c.env.pressure, FT(1.5), c.env.vpd), d, PrescribedLeafHumidity(), c.solver).status ==
                      EquilibriumInvalidInput
            else
                @test target_conductance(
                    s0, StomatalDrivers{FT}(10.0, 32.0, 101325.0, NaN, 1400.0), d,
                ) === g0
                @test isnan(target_conductance(
                    s0, StomatalDrivers{FT}(10.0, 32.0, 101325.0, 0.65, NaN), d,
                ))
                @test isnan(target_conductance(
                    s0, StomatalDrivers{FT}(10.0, 32.0, 101325.0, 0.65, Inf), d,
                ))
                dnan = SeriesDiffusion(
                    d.boundary_conductance_co2, d.mesophyll_conductance, FT(NaN),
                    d.mole_to_micromole,
                )
                @test isnan(target_conductance(s0, drivers, dnan))
                @test equilibrium_gas_exchange(c.photo, SteadyStateStomata(s0),
                    GasExchangeEnvironment(c.env.temperature, c.env.absorbed_par, c.env.ambient_co2,
                        c.env.oxygen, c.env.pressure, c.env.relative_humidity, FT(NaN)), d, PrescribedLeafHumidity(), c.solver).status ==
                      EquilibriumInvalidInput
            end

            # Intermediate β: direct formula check and monotonicity.
            g_unscaled = target_conductance(base, drivers, d)
            prev_g = g0
            for beta in FT.((0.05, 0.25, 0.5, 0.75))
                sb = ScaledStomatalTarget(base, beta)
                g_val = @inferred target_conductance(sb, drivers, d)
                # Direct law equation in BigFloat.
                expected_big = if base isa BallBerry
                    BigFloat(g0) +
                    BigFloat(beta) * BigFloat(base.slope) *
                    BigFloat(drivers.relative_humidity) *
                    BigFloat(base.micromole_to_mole) * BigFloat(drivers.pressure) *
                    BigFloat(drivers.assimilation) / BigFloat(drivers.surface_co2)
                else
                    BigFloat(g0) +
                    BigFloat(beta) * BigFloat(d.diffusivity_ratio) *
                    (1 +
                     BigFloat(base.slope) /
                     sqrt(max(BigFloat(drivers.vpd), BigFloat(base.vpd_floor)))) *
                    BigFloat(base.micromole_to_mole) * BigFloat(drivers.pressure) *
                    BigFloat(drivers.assimilation) / BigFloat(drivers.surface_co2)
                end
                @test isapprox(g_val, FT(expected_big); rtol = 16eps(FT))
                @test isapprox(g_val, g0 + beta * (g_unscaled - g0); rtol = 16eps(FT))
                @test g_val > prev_g
                prev_g = g_val
            end
            # Nested wrapping matches product of scales.
            nested = ScaledStomatalTarget(ScaledStomatalTarget(base, FT(0.5)), FT(0.4))
            direct = ScaledStomatalTarget(base, FT(0.2))
            @test isapprox(
                target_conductance(nested, drivers, d), target_conductance(direct, drivers, d);
                rtol = 16eps(FT))
        end

        # Outside-domain contract (unscaled stomatal gain is Inf):
        # 1. Unwrapped targets keep f374fc2 behavior (dark/zero returns g0; lit Medlyn direct
        #    returns Inf and solver returns EquilibriumInvalidInput).
        # 2. Wrapped target with exact zero primal scale returns g0 at both entry points (for
        #    valid drivers/diffusion; invalid drivers still return NaN / EquilibriumInvalidInput).
        # 3. Wrapped target whose scaled gain is not finite yields NaN conductance /
        #    EquilibriumInvalidInput at both entry points, so direct target and solver never disagree.
        md_ov = Medlyn{FT}(FT(0.01), floatmax(FT), FT(1e-6), one(FT))
        bb_inf = BallBerry{FT}(FT(0.01), floatmax(FT), FT(1e-4))
        d_ov = SeriesDiffusion{FT}(one(FT), FT(Inf), FT(1.6), FT(1e6))
        drv_ov_lit = StomatalDrivers{FT}(10.0, 35.0, 101325.0, 1.0, 1.0)
        drv_ov_dark = StomatalDrivers{FT}(-1.0, 35.0, 101325.0, 1.0, 1.0)
        drv_ov_zero = StomatalDrivers{FT}(0.0, 0.0, 101325.0, 1.0, 1.0)
        env_ov = GasExchangeEnvironment(c.env.temperature, c.env.absorbed_par, c.env.ambient_co2,
            c.env.oxygen, c.env.pressure, one(FT), one(FT))
        env_ov_dark = GasExchangeEnvironment(c.env.temperature, zero(FT), c.env.ambient_co2,
            c.env.oxygen, c.env.pressure, one(FT), one(FT))
        for raw_ov in (md_ov, bb_inf)
            for zero_wrapped in (
                ScaledStomatalTarget(raw_ov, zero(FT)),
                ScaledStomatalTarget(raw_ov, -zero(FT)),
                ScaledStomatalTarget(ScaledStomatalTarget(raw_ov, FT(0.5)), zero(FT)),
                ScaledStomatalTarget(ScaledStomatalTarget(raw_ov, zero(FT)), FT(0.5)),
            )
                @test target_conductance(zero_wrapped, drv_ov_lit, d_ov) === FT(0.01)
                @test target_conductance(zero_wrapped, drv_ov_dark, d_ov) === FT(0.01)
                @test isnan(target_conductance(
                    zero_wrapped, StomatalDrivers{FT}(10.0, 0.0, 101325.0, 1.0, 1.0), d_ov,
                ))
                sol_ov = @inferred equilibrium_gas_exchange(
                    c.photo, SteadyStateStomata(zero_wrapped), env_ov, d_ov,
                    PrescribedLeafHumidity(), c.solver,
                )
                @test is_valid(sol_ov) && sol_ov.status == EquilibriumConverged
                @test sol_ov.stomatal_conductance === FT(0.01)
                if raw_ov isa Medlyn
                    @test isnan(target_conductance(
                        zero_wrapped, StomatalDrivers{FT}(10.0, 35.0, 101325.0, 1.0, NaN), d_ov,
                    ))
                    @test isnan(target_conductance(
                        zero_wrapped, drv_ov_lit,
                        SeriesDiffusion{FT}(one(FT), FT(Inf), -one(FT), FT(1e6)),
                    ))
                    bad_env_ov = GasExchangeEnvironment(
                        c.env.temperature, c.env.absorbed_par, c.env.ambient_co2,
                        c.env.oxygen, c.env.pressure, one(FT), FT(NaN))
                    @test equilibrium_gas_exchange(
                        c.photo, SteadyStateStomata(zero_wrapped), bad_env_ov, d_ov,
                        PrescribedLeafHumidity(), c.solver,
                    ).status ==
                          EquilibriumInvalidInput
                else
                    @test isnan(target_conductance(
                        zero_wrapped, StomatalDrivers{FT}(10.0, 35.0, 101325.0, 1.5, 1.0), d_ov,
                    ))
                    bad_env_ov = GasExchangeEnvironment(
                        c.env.temperature, c.env.absorbed_par, c.env.ambient_co2,
                        c.env.oxygen, c.env.pressure, FT(1.5), one(FT))
                    @test equilibrium_gas_exchange(
                        c.photo, SteadyStateStomata(zero_wrapped), bad_env_ov, d_ov,
                        PrescribedLeafHumidity(), c.solver,
                    ).status ==
                          EquilibriumInvalidInput
                end
            end
            # Non-zero scales with non-finite scaled gain return NaN / EquilibriumInvalidInput at both entry points.
            for nz_wrapped in (
                ScaledStomatalTarget(raw_ov, FT(10) / floatmax(FT)),
                ScaledStomatalTarget(raw_ov, FT(0.5)),
                ScaledStomatalTarget(raw_ov, one(FT)),
                ScaledStomatalTarget(ScaledStomatalTarget(raw_ov, FT(0.5)), FT(0.5)),
            )
                for drv_i in (drv_ov_lit, drv_ov_dark, drv_ov_zero)
                    @test isnan(target_conductance(nz_wrapped, drv_i, d_ov))
                end
                for env_i in (env_ov, env_ov_dark)
                    sol_nz = equilibrium_gas_exchange(
                        c.photo, SteadyStateStomata(nz_wrapped), env_i, d_ov,
                        PrescribedLeafHumidity(), c.solver,
                    )
                    @test sol_nz.status == EquilibriumInvalidInput && !is_valid(sol_nz)
                    @test isnan(sol_nz.stomatal_conductance)
                end
            end
        end
        # Zero g0 + overflowing Medlyn at scale = 0: EquilibriumStomataClosed in light.
        md_ov0 = Medlyn{FT}(zero(FT), floatmax(FT), FT(1e-6), one(FT))
        sol_ov0 = equilibrium_gas_exchange(
            c.photo, SteadyStateStomata(ScaledStomatalTarget(md_ov0, zero(FT))),
            env_ov, d_ov, PrescribedLeafHumidity(), c.solver)
        @test is_valid(sol_ov0) && sol_ov0.status == EquilibriumStomataClosed
        @test sol_ov0.stomatal_conductance === zero(FT)
        # Unwrapped Medlyn with overflowing slope keeps f374fc2 behavior: dark/zero returns g0,
        # lit direct returns Inf, and solver returns EquilibriumInvalidInput.
        @test target_conductance(md_ov, drv_ov_dark, d_ov) === FT(0.01)
        @test target_conductance(md_ov, drv_ov_zero, d_ov) === FT(0.01)
        @test isnan(target_conductance(
            md_ov, StomatalDrivers{FT}(-1.0, 35.0, 101325.0, 1.0, NaN), d_ov,
        ))
        @test target_conductance(md_ov, drv_ov_lit, d_ov) === FT(Inf)
        @test equilibrium_gas_exchange(
            c.photo, SteadyStateStomata(md_ov), env_ov, d_ov, PrescribedLeafHumidity(), c.solver,
        ).status ==
              EquilibriumInvalidInput

        # Outside the finite gain * max(A_n, 0) domain: Ball-Berry slope 3.062541f38 (F32) /
        # 1.6179238213760842e308 (F64) has finite unscaled gain (3.103e37 in F32 / 1.639e307 in
        # F64), while unscaled gain * A overflows. Primal contract only: unwrapped solver and
        # direct target match f374fc2 (both Inf), plain β = 1 matches unwrapped, and β = 10 / slope
        # scales the shared gain cleanly at both entry points.
        env_unit = GasExchangeEnvironment(c.env.temperature, c.env.absorbed_par, c.env.ambient_co2,
            c.env.oxygen, c.env.pressure, one(FT), one(FT))
        bb_extreme_slope = FT === Float32 ? 3.062541f38 : 1.6179238213760842e308
        bb_extreme = BallBerry{FT}(FT(0.01), bb_extreme_slope, FT(1e-6))
        sol_bb_unwrapped = @inferred equilibrium_gas_exchange(
            c.photo, SteadyStateStomata(bb_extreme),
            env_unit, d, PrescribedLeafHumidity(), c.solver)
        @test is_valid(sol_bb_unwrapped) && sol_bb_unwrapped.status == EquilibriumConverged
        @test sol_bb_unwrapped.stomatal_conductance === FT(Inf)
        drv_bb_unwrapped = StomatalDrivers(sol_bb_unwrapped.exchange.net_assimilation,
            sol_bb_unwrapped.exchange.surface_co2, env_unit.pressure,
            env_unit.relative_humidity, env_unit.vpd)
        @test target_conductance(bb_extreme, drv_bb_unwrapped, d) === FT(Inf)
        # β = 1 wrapper on finite-gain bb_extreme is bitwise identical to unwrapped at both entry points.
        bb_extreme_s1 = ScaledStomatalTarget(bb_extreme, one(FT))
        @test equilibrium_gas_exchange(
            c.photo, SteadyStateStomata(bb_extreme_s1), env_unit, d, PrescribedLeafHumidity(),
            c.solver,
        ) ===
              sol_bb_unwrapped
        @test target_conductance(bb_extreme_s1, drv_bb_unwrapped, d) === FT(Inf)
        # β = 10 / slope on finite-gain bb_extreme scales gain in one shared place; solver and target agree.
        bb_scaled_extreme = ScaledStomatalTarget(bb_extreme, FT(10) / bb_extreme_slope)
        sol_bb_ext = @inferred equilibrium_gas_exchange(
            c.photo, SteadyStateStomata(bb_scaled_extreme),
            env_unit, d, PrescribedLeafHumidity(), c.solver)
        @test is_valid(sol_bb_ext) && sol_bb_ext.status == EquilibriumConverged
        drv_bb_ext = StomatalDrivers(
            sol_bb_ext.exchange.net_assimilation, sol_bb_ext.exchange.surface_co2,
            env_unit.pressure, env_unit.relative_humidity, env_unit.vpd)
        g_bb_ext = @inferred target_conductance(bb_scaled_extreme, drv_bb_ext, d)
        @test isfinite(g_bb_ext)
        @test isapprox(g_bb_ext, sol_bb_ext.stomatal_conductance; rtol = 16eps(FT))
        sol_bb_ref10 = equilibrium_gas_exchange(
            c.photo, SteadyStateStomata(BallBerry{FT}(FT(0.01), FT(10), FT(1e-6))),
            env_unit, d, PrescribedLeafHumidity(), c.solver)
        @test isapprox(
            sol_bb_ext.stomatal_conductance, sol_bb_ref10.stomatal_conductance; rtol = 16eps(FT),
        )
    end
end

@testset "ScaledStomatalTarget coupled equilibrium vs independent bracketed root (FvCB & Cytochrome)" begin
    for FT in (Float32, Float64)
        c = scaled_case(FT)
        base_photo = c.photo
        for raw_target in (c.bb, c.md), beta in FT.((0.0, 0.05, 0.35, 1.0))
            target = ScaledStomatalTarget(raw_target, beta)
            steady = SteadyStateStomata(target)
            for limitation in (MinimumLimitation(), QuadraticLimitation(FT(0.95))),
                assimilation_sign in (SignedAssimilation(), NonnegativeAssimilation())

                model = C3Photosynthesis(;
                    temperature = base_photo.temperature,
                    electron_transport = base_photo.electron_transport,
                    stoichiometry = base_photo.stoichiometry,
                    limitation,
                    assimilation_sign,
                )
                for light in FT.((0, 1000)), ca in FT.((4, 41.5)),
                    boundary in FT.((1, Inf)), vpd in FT.((0, 1400))

                    forcing = GasExchangeEnvironment(c.env.temperature, light, ca, c.env.oxygen,
                        c.env.pressure, c.env.relative_humidity, vpd)
                    diffusion = SeriesDiffusion(boundary, c.diffusion.mesophyll_conductance,
                        c.diffusion.diffusivity_ratio, c.diffusion.mole_to_micromole)
                    res = @inferred equilibrium_gas_exchange(
                        model, steady, forcing, diffusion, PrescribedLeafHumidity(), c.solver,
                    )
                    @test is_valid(res) && res.status == EquilibriumConverged
                    cc_ref, an_ref, gs_ref = reference_scaled_equilibrium(
                        model, target, forcing, diffusion,
                    )
                    tol_c =
                        c.solver.co2_atol +
                        c.solver.co2_rtol * max(
                            abs(ca), abs(res.exchange.biochemical_co2),
                        )
                    tol_a =
                        c.solver.flux_atol + c.solver.flux_rtol * abs(res.exchange.net_assimilation)
                    @test isapprox(
                        res.exchange.biochemical_co2, cc_ref; atol = 4tol_c, rtol = 64eps(FT),
                    )
                    @test isapprox(
                        res.exchange.net_assimilation, an_ref; atol = 4tol_a, rtol = 64eps(FT),
                    )
                    @test isapprox(
                        res.stomatal_conductance, gs_ref; atol = 4tol_c,
                        rtol = 64eps(FT) + 4c.solver.co2_rtol,
                    )
                    # Solver and target_conductance agree to machine precision at the solved state.
                    at_sol = StomatalDrivers(
                        res.exchange.net_assimilation, res.exchange.surface_co2,
                        forcing.pressure, forcing.relative_humidity, forcing.vpd)
                    @test isapprox(
                        res.stomatal_conductance, target_conductance(target, at_sol, diffusion);
                        rtol = 16eps(FT))
                    b = equilibrium_gas_exchange(
                        model, steady, forcing, diffusion, PrescribedLeafHumidity(), c.bisector,
                    )
                    @test is_valid(b)
                    @test isapprox(res.exchange.biochemical_co2, b.exchange.biochemical_co2;
                        atol = 8tol_c, rtol = 64eps(FT))
                end
            end
        end
        # CytochromePhotosynthesis with scaled targets compared against independent 256-bit BigFloat root.
        cyto = c.stress.cyto_leaf
        cyto_diff = c.stress.diffusion
        for raw_target in (c.bb, c.md), beta in FT.((0.0, 0.3, 0.7, 1.0))
            target = ScaledStomatalTarget(raw_target, beta)
            scaled_cyto = LeafModel(;
                photosynthesis = cyto.photosynthesis,
                stomata = SteadyStateStomata(target),
                oxygen = cyto.oxygen,
            )
            sol = @inferred equilibrium_gas_exchange(
                scaled_cyto, c.env, cyto_diff, PrescribedLeafHumidity(), c.solver,
            )
            @test is_valid(sol) && sol.status == EquilibriumConverged
            cc_ref, an_ref, gs_ref = reference_scaled_equilibrium(
                cyto.photosynthesis, target, c.env, cyto_diff,
            )
            tol_c =
                c.solver.co2_atol +
                c.solver.co2_rtol * max(
                    abs(c.env.ambient_co2), abs(sol.exchange.biochemical_co2),
                )
            tol_a = c.solver.flux_atol + c.solver.flux_rtol * abs(sol.exchange.net_assimilation)
            @test isapprox(sol.exchange.biochemical_co2, cc_ref; atol = 4tol_c, rtol = 64eps(FT))
            @test isapprox(sol.exchange.net_assimilation, an_ref; atol = 4tol_a, rtol = 64eps(FT))
            @test isapprox(
                sol.stomatal_conductance, gs_ref; atol = 4tol_c,
                rtol = 64eps(FT) + 4c.solver.co2_rtol,
            )
            at_sol = StomatalDrivers(sol.exchange.net_assimilation, sol.exchange.surface_co2,
                c.env.pressure, c.env.relative_humidity, c.env.vpd)
            @test isapprox(sol.stomatal_conductance,
                target_conductance(target, at_sol, cyto_diff); rtol = 16eps(FT))
        end
    end
end

@testset "ScaledStomatalTarget with PrognosticStomata relaxation toward scaled equilibrium" begin
    for FT in (Float32, Float64)
        c = scaled_case(FT)
        for raw_target in (c.bb, c.md)
            target = ScaledStomatalTarget(raw_target, FT(0.25))
            eq = equilibrium_gas_exchange(
                c.photo, SteadyStateStomata(target), c.env, c.diffusion,
                PrescribedLeafHumidity(),
                c.solver,
            )
            @test is_valid(eq)
            prog = LeafModel(;
                photosynthesis = c.photo,
                stomata = PrognosticStomata(target, FT(60), FT(60)),
                oxygen = c.leaf.oxygen,
            )
            # At the scaled equilibrium conductance, tendency is zero (within solver tolerance).
            at_eq = @inferred leaf_tendencies(
                prog, c.env, StomatalState(eq.stomatal_conductance), c.diffusion,
            )
            @test is_valid(at_eq)
            @test abs(at_eq.conductance_tendency) <= FT(1e-4)
            # Explicit Euler from above and below relaxes to the scaled equilibrium.
            for g_init in (raw_target.minimum_conductance, FT(0.4))
                gs = g_init
                for _ in 1:400
                    t = leaf_tendencies(prog, c.env, StomatalState(gs), c.diffusion)
                    gs += FT(5.0) * t.conductance_tendency
                end
                @test isapprox(gs, eq.stomatal_conductance; rtol = FT(1e-3))
            end
        end
    end
end

@testset "ScaledStomatalTarget with zero minimum conductance (g0 = 0), zero gain, and β_crit transition" begin
    for FT in (Float32, Float64)
        c = scaled_case(FT)
        photo, env, d, solver = c.photo, c.env, c.diffusion, c.solver
        closed_exchange = gas_exchange(photo, env, StomatalState(zero(FT)), d)
        gamma = closed_exchange.biochemical_co2
        targets0 = (
            BallBerry{FT}(0.0, c.bb.slope, c.bb.micromole_to_mole),
            Medlyn{FT}(0.0, c.md.slope, c.md.micromole_to_mole, c.md.vpd_floor),
        )
        for base0 in targets0
            # β = 1 bitwise identical to unscaled g0 = 0 target.
            sol_base = equilibrium_gas_exchange(
                photo, SteadyStateStomata(base0), env, d, PrescribedLeafHumidity(), solver,
            )
            sol_s1 = equilibrium_gas_exchange(
                photo, SteadyStateStomata(ScaledStomatalTarget(base0, one(FT))),
                env, d, PrescribedLeafHumidity(), solver)
            @test sol_s1 === sol_base && sol_s1.status == EquilibriumConverged

            # β = 0 (and -0.0) with g0 = 0 in light: closed-stomata limit at Γ (no 0/0).
            for zscale in (zero(FT), -zero(FT))
                s0 = ScaledStomatalTarget(base0, zscale)
                for ca in (env.ambient_co2, zero(FT))
                    e_ca =
                        GasExchangeEnvironment(env.temperature, env.absorbed_par, ca, env.oxygen,
                            env.pressure, env.relative_humidity, env.vpd)
                    closed = @inferred equilibrium_gas_exchange(
                        photo, SteadyStateStomata(s0), e_ca, d, PrescribedLeafHumidity(), solver,
                    )
                    @test closed.status == EquilibriumStomataClosed && is_valid(closed)
                    @test closed.stomatal_conductance === zero(FT) &&
                          closed.exchange.conductance === zero(FT)
                    @test isapprox(closed.exchange.biochemical_co2, gamma;
                        atol = 4 * solver.co2_atol, rtol = 4 * solver.co2_rtol + 64eps(FT))
                end
                # Darkness and sub-light-compensation with g0 = 0 and β = 0: no steady state.
                for par in (zero(FT), FT(1))
                    e_dark = GasExchangeEnvironment(
                        env.temperature, par, env.ambient_co2, env.oxygen,
                        env.pressure, env.relative_humidity, env.vpd)
                    none = equilibrium_gas_exchange(
                        photo, SteadyStateStomata(s0), e_dark, d, PrescribedLeafHumidity(),
                        solver,
                    )
                    @test none.status == EquilibriumInvalidBracket && !is_valid(none)
                    @test isnan(none.exchange.net_assimilation)
                end
            end

            # Tiny β below the open-stomata threshold gives EquilibriumStomataClosed;
            # moderate β above it gives EquilibriumConverged matching the g0 → 0⁺ limit.
            small = ScaledStomatalTarget(base0, FT(1e-3))
            shut = equilibrium_gas_exchange(
                photo, SteadyStateStomata(small), env, d, PrescribedLeafHumidity(), solver,
            )
            @test shut.status == EquilibriumStomataClosed && is_valid(shut)
            @test isapprox(shut.exchange.biochemical_co2, gamma;
                atol = 4 * solver.co2_atol, rtol = 4 * solver.co2_rtol + 64eps(FT))

            mid = ScaledStomatalTarget(base0, FT(0.5))
            open = @inferred equilibrium_gas_exchange(
                photo, SteadyStateStomata(mid), env, d, PrescribedLeafHumidity(), solver,
            )
            @test open.status == EquilibriumConverged && is_valid(open)
            @test open.stomatal_conductance > zero(FT)
            tiny_g0 =
                base0 isa BallBerry ?
                BallBerry{FT}(1e-7, base0.slope, base0.micromole_to_mole) :
                Medlyn{FT}(1e-7, base0.slope, base0.micromole_to_mole, base0.vpd_floor)
            open_tiny = equilibrium_gas_exchange(
                photo, SteadyStateStomata(ScaledStomatalTarget(tiny_g0, FT(0.5))),
                env, d, PrescribedLeafHumidity(), solver)
            @test isapprox(
                open.exchange.biochemical_co2, open_tiny.exchange.biochemical_co2; rtol = FT(1e-4),
            )
        end

        # Unscaled BallBerry with zero gain (slope = 0 or rh = 0) and g0 = 0 at Ca = 0 also guarded.
        bb_zero_slope = BallBerry{FT}(0.0, 0.0, c.bb.micromole_to_mole)
        e_ca0 = GasExchangeEnvironment(env.temperature, env.absorbed_par, zero(FT), env.oxygen,
            env.pressure, zero(FT), env.vpd)
        for t in (bb_zero_slope, BallBerry{FT}(0.0, c.bb.slope, c.bb.micromole_to_mole))
            sol = equilibrium_gas_exchange(
                photo, SteadyStateStomata(t), e_ca0, d, PrescribedLeafHumidity(), solver,
            )
            @test sol.status == EquilibriumStomataClosed && is_valid(sol)
            @test sol.stomatal_conductance === zero(FT)
        end

        # Closed-to-open transition at β_crit ± 1e-5 and ± 1e-3 across both limitation laws,
        # both stomatal laws, both precisions, and both scaled and unscaled g0 = 0 targets,
        # verified against the converged Float64 g0 = 1e-12 reference (including the reviewer's
        # constant-rate 298.15 K / PAR = 1000 / Ca = 41.5 Pa / D = 1500 Pa case).
        c64 = scaled_case(Float64)
        ref_solver64 = EquilibriumSolver(;
            method = SafeguardedNewton(4),
            co2_atol = c64.solver.co2_atol, co2_rtol = c64.solver.co2_rtol,
            flux_atol = c64.solver.flux_atol, flux_rtol = c64.solver.flux_rtol,
            max_iterations = 200,
        )
        const_temp = C3TemperatureResponse(;
            vcmax = ConstantResponse(FT(60.0)), jmax = ConstantResponse(FT(120.0)),
            respiration = ConstantResponse(FT(0.9)), kc = ConstantResponse(FT(40.5)),
            ko = ConstantResponse(FT(27840.0)), gamma_star = ConstantResponse(FT(4.28)),
        )
        const_temp64 = C3TemperatureResponse(;
            vcmax = ConstantResponse(60.0), jmax = ConstantResponse(120.0),
            respiration = ConstantResponse(0.9), kc = ConstantResponse(40.5),
            ko = ConstantResponse(27840.0), gamma_star = ConstantResponse(4.28),
        )
        const_env = GasExchangeEnvironment{FT}(
            298.15, 1000.0, 41.5, 21000.0, 101325.0, 0.65, 1500.0,
        )
        const_env64 = GasExchangeEnvironment{Float64}(
            298.15, 1000.0, 41.5, 21000.0, 101325.0, 0.65, 1500.0,
        )
        const_diff = SeriesDiffusion{FT}(1.0, Inf, 1.6, 1e6)
        const_diff64 = SeriesDiffusion{Float64}(1.0, Inf, 1.6, 1e6)
        const_md0 = Medlyn{FT}(0.0, 126.49, 1e-6, 50.0)
        const_bb0 = BallBerry{FT}(0.0, 9.0, 1e-6)
        const_et = ElectronTransportParameters(FT(0.5), FT(0.85), QuadraticLimitation(FT(0.7)))
        const_et64 = ElectronTransportParameters(0.5, 0.85, QuadraticLimitation(0.7))
        const_stoich = C3Stoichiometry{FT}(4.0, 2.0)
        const_stoich64 = C3Stoichiometry{Float64}(4.0, 2.0)
        ref_targets64_core = (
            BallBerry{Float64}(1e-12, c64.bb.slope, c64.bb.micromole_to_mole),
            Medlyn{Float64}(1e-12, c64.md.slope, c64.md.micromole_to_mole, c64.md.vpd_floor),
        )
        ref_targets64_const = (
            BallBerry{Float64}(1e-12, 9.0, 1e-6),
            Medlyn{Float64}(1e-12, 126.49, 1e-6, 50.0),
        )

        for (case_temp, case_et, case_stoich, case_env, case_diff, case_targets0,
            ref_temp64, ref_et64, ref_stoich64, ref_env64, ref_diff64, ref_targets64) in (
            (photo.temperature, photo.electron_transport, photo.stoichiometry, env, d, targets0,
                c64.photo.temperature, c64.photo.electron_transport, c64.photo.stoichiometry,
                c64.env, c64.diffusion, ref_targets64_core),
            (const_temp, const_et, const_stoich, const_env, const_diff, (const_bb0, const_md0),
                const_temp64, const_et64, const_stoich64, const_env64, const_diff64,
                ref_targets64_const),
        )
            for (lim, lim64) in (
                (MinimumLimitation(), MinimumLimitation()),
                (QuadraticLimitation(FT(0.95)), QuadraticLimitation(0.95)),
            )
                model = C3Photosynthesis(; temperature = case_temp, electron_transport = case_et,
                    stoichiometry = case_stoich, limitation = lim,
                    assimilation_sign = SignedAssimilation())
                model64 = C3Photosynthesis(;
                    temperature = ref_temp64, electron_transport = ref_et64,
                    stoichiometry = ref_stoich64, limitation = lim64,
                    assimilation_sign = SignedAssimilation())
                r, el, _ = LeafPhotosynthesis.light_supply(model, case_env, BroadbandExcitation())
                gamma_m, gamma_hi_m, _, _, st_m = LeafPhotosynthesis.compensation_co2(
                    FT, model, r, el, case_env, solver,
                )
                @test st_m == EquilibriumConverged
                # Narrowed fallback lower end lies strictly above Γ with A_n > 0 and within solver tolerance of Γ.
                a_g_m, s_g_m = LeafPhotosynthesis.assimilation_and_slope(
                    r, gamma_m, case_env.oxygen, el, model.stoichiometry, model.limitation,
                    model.assimilation_sign,
                )
                lo_tight_m = LeafPhotosynthesis.compensation_upper_bracket(
                    FT, gamma_m, a_g_m, s_g_m, gamma_hi_m, model, r, el, case_env,
                )
                a_hi, _ = LeafPhotosynthesis.assimilation_and_slope(
                    r, lo_tight_m, case_env.oxygen, el, model.stoichiometry, model.limitation,
                    model.assimilation_sign,
                )
                @test a_hi > zero(FT)
                @test lo_tight_m - gamma_m <= max(
                    FT(16) * eps(gamma_m),
                    FT(2) * (solver.co2_atol + solver.co2_rtol * abs(gamma_m)),
                )

                for (base0, ref_target_g0) in zip(case_targets0, ref_targets64)
                    _, gain0 = LeafPhotosynthesis.stomatal_target_coefficients(
                        base0, case_env, case_diff,
                    )
                    gain_crit =
                        (case_env.pressure / case_diff.mole_to_micromole *
                         case_diff.diffusivity_ratio *
                         case_env.ambient_co2) / (case_env.ambient_co2 - gamma_m)
                    beta_crit = gain_crit / gain0

                    for delta in (FT(-1e-3), FT(-1e-5))
                        b = beta_crit + delta
                        sol = equilibrium_gas_exchange(
                            model, SteadyStateStomata(ScaledStomatalTarget(base0, b)),
                            case_env, case_diff, PrescribedLeafHumidity(), solver)
                        ref = equilibrium_gas_exchange(
                            model64,
                            SteadyStateStomata(ScaledStomatalTarget(ref_target_g0, Float64(b))),
                            ref_env64, ref_diff64, PrescribedLeafHumidity(), ref_solver64)
                        @test sol.status == EquilibriumStomataClosed && is_valid(sol)
                        @test sol.stomatal_conductance === zero(FT)
                        @test is_valid(ref)
                        @test isapprox(
                            Float64(sol.exchange.biochemical_co2), ref.exchange.biochemical_co2;
                            atol = FT === Float32 ? 2e-3 : 5e-5, rtol = 1e-4)
                    end
                    for delta in (FT(1e-5), FT(1e-3))
                        b = beta_crit + delta
                        sol = equilibrium_gas_exchange(
                            model, SteadyStateStomata(ScaledStomatalTarget(base0, b)),
                            case_env, case_diff, PrescribedLeafHumidity(), solver)
                        ref = equilibrium_gas_exchange(
                            model64,
                            SteadyStateStomata(ScaledStomatalTarget(ref_target_g0, Float64(b))),
                            ref_env64, ref_diff64, PrescribedLeafHumidity(), ref_solver64)
                        @test sol.status == EquilibriumConverged && is_valid(sol)
                        @test sol.stomatal_conductance > zero(FT)
                        @test is_valid(ref)
                        # Account for the physical O(g0 / δ) shift of the g0 = 1e-12 reference (~1e-5 Pa at δ = 1e-5, ~1e-7 Pa at δ = 1e-3).
                        g0_shift_tol = FT === Float32 ? 2e-3 : (delta < FT(1e-4) ? 5e-5 : 1e-6)
                        @test isapprox(
                            Float64(sol.exchange.biochemical_co2), ref.exchange.biochemical_co2;
                            atol = g0_shift_tol, rtol = 1e-4)
                        @test isapprox(
                            Float64(sol.exchange.net_assimilation), ref.exchange.net_assimilation;
                            atol = g0_shift_tol, rtol = 1e-4)
                        @test isapprox(Float64(sol.stomatal_conductance), ref.stomatal_conductance;
                            atol = g0_shift_tol, rtol = 1e-2)
                    end
                    # Root indistinguishable from Γ (at exact β_crit or +1 ULP): must return valid
                    # (EquilibriumStomataClosed or converged at Γ), never EquilibriumPrecisionLimit.
                    for b_edge in (beta_crit, nextfloat(beta_crit))
                        sol_edge = equilibrium_gas_exchange(
                            model, SteadyStateStomata(ScaledStomatalTarget(base0, b_edge)),
                            case_env, case_diff, PrescribedLeafHumidity(), solver)
                        @test is_valid(sol_edge)
                        @test isapprox(sol_edge.exchange.biochemical_co2, gamma_m;
                            atol = FT(8) * solver.co2_atol + FT(1e-3), rtol = FT(1e-3))
                    end
                    # Unscaled g0 = 0 path just above gain_crit also converges (predating ScaledStomatalTarget).
                    if base0 isa BallBerry
                        slope_crit =
                            gain_crit / (case_env.relative_humidity * base0.micromole_to_mole *
                             case_env.pressure)
                        unscaled_open = BallBerry{FT}(
                            0.0, slope_crit * FT(1.0001), base0.micromole_to_mole,
                        )
                        ref_unscaled = BallBerry{Float64}(
                            1e-12, Float64(unscaled_open.slope),
                            Float64(base0.micromole_to_mole),
                        )
                        sol_u = equilibrium_gas_exchange(
                            model, SteadyStateStomata(unscaled_open), case_env, case_diff,
                            PrescribedLeafHumidity(), solver,
                        )
                        ref_u = equilibrium_gas_exchange(
                            model64, SteadyStateStomata(ref_unscaled), ref_env64, ref_diff64,
                            PrescribedLeafHumidity(), ref_solver64,
                        )
                        @test sol_u.status == EquilibriumConverged && is_valid(sol_u)
                        @test is_valid(ref_u)
                        @test isapprox(
                            Float64(sol_u.exchange.biochemical_co2), ref_u.exchange.biochemical_co2;
                            atol = FT === Float32 ? 2e-3 : 5e-5, rtol = 1e-4)
                    end
                end
            end
        end
    end
end

@testset "ScaledStomatalTarget zero allocations and throw-free hot-path & pointwise kernel code_typed" begin
    for FT in (Float32, Float64)
        c = scaled_case(FT)
        drivers = StomatalDrivers{FT}(10.0, 32.0, 101325.0, 0.65, 1400.0)
        state = StomatalState(FT(0.2))
        for raw_target in (c.bb, c.md), beta in (zero(FT), FT(0.5), one(FT))
            scaled = ScaledStomatalTarget(raw_target, beta)
            steady = SteadyStateStomata(scaled)
            prog = PrognosticStomata(scaled, FT(300), FT(600))
            leaf_prog = LeafModel(;
                photosynthesis = c.photo, stomata = prog, oxygen = c.leaf.oxygen,
            )

            @test scaled_allocations(target_conductance, scaled, drivers, c.diffusion) == 0
            @test scaled_allocations(stomatal_tendency, prog, state, drivers, c.diffusion) == 0
            @test scaled_allocations(leaf_tendencies, leaf_prog, c.env, state, c.diffusion) == 0
            @test scaled_allocations(
                equilibrium_gas_exchange, c.photo, steady, c.env, c.diffusion,
                PrescribedLeafHumidity(), c.solver,
            ) == 0
            # Pointwise kernel construction from runtime β is also allocation-free.
            @test scaled_allocations(
                _kernel_target_conductance, raw_target, beta, drivers, c.diffusion,
            ) == 0
            @test scaled_allocations(
                _kernel_equilibrium, c.photo, raw_target, beta, c.env, c.diffusion, c.solver,
            ) == 0

            # Hot paths AND pointwise kernel construction must not retain ArgumentError,
            # MethodError, or any throw from ScaledStomatalTarget.
            for (f, args) in (
                (target_conductance, (scaled, drivers, c.diffusion)),
                (stomatal_tendency, (prog, state, drivers, c.diffusion)),
                (leaf_tendencies, (leaf_prog, c.env, state, c.diffusion)),
                (
                    equilibrium_gas_exchange,
                    (c.photo, steady, c.env, c.diffusion, PrescribedLeafHumidity(), c.solver),
                ),
                (_kernel_target_conductance, (raw_target, beta, drivers, c.diffusion)),
                (_kernel_equilibrium, (c.photo, raw_target, beta, c.env, c.diffusion, c.solver)),
            )
                throws = ir_throw_lines(f, Tuple{map(typeof, args)...})
                @test !any(
                    s ->
                        occursin("ArgumentError", s) || occursin("MethodError", s) ||
                        occursin("LeafPhotosynthesis", s) || occursin("ScaledStomatalTarget", s),
                    throws)
                if raw_target isa BallBerry &&
                   (f === target_conductance || f === stomatal_tendency ||
                    f === _kernel_target_conductance)
                    @test isempty(throws)
                end
            end
        end
        # Zero-g0 + zero-scale path is also allocation-free and throw-free of wrapper throws.
        s00 = SteadyStateStomata(ScaledStomatalTarget(
            BallBerry{FT}(0.0, c.bb.slope, c.bb.micromole_to_mole), zero(FT),
        ))
        @test scaled_allocations(
            equilibrium_gas_exchange, c.photo, s00, c.env, c.diffusion, PrescribedLeafHumidity(),
            c.solver,
        ) == 0
        throws00 = ir_throw_lines(equilibrium_gas_exchange,
            Tuple{
                typeof(c.photo), typeof(s00), typeof(c.env), typeof(c.diffusion),
                PrescribedLeafHumidity, typeof(c.solver),
            })
        @test !any(
            s ->
                occursin("ArgumentError", s) || occursin("MethodError", s) ||
                occursin("LeafPhotosynthesis", s), throws00)
    end
end

@testset "ScaledStomatalTarget: compensation fallback only when A_n ≤ 0 at Γ" begin
    # A precision-limited open solve with positive assimilation at the compensation point
    # must keep its base status; the fallback may not turn it into closed stomata.
    c = scaled_case(Float64)
    target = BallBerry(0.0, 3.4158121372075385, 1e-6)
    d = SeriesDiffusion(1.0, 0.01, 1.6, 1e6)
    env = GasExchangeEnvironment(283.15, 30.0, 10.0, 21176.925, 101325.0, 0.65, 1500.0)
    base = equilibrium_gas_exchange(
        c.photo, SteadyStateStomata(target), env, d, PrescribedLeafHumidity(), c.bisector,
    )
    scaled = equilibrium_gas_exchange(
        c.photo, SteadyStateStomata(ScaledStomatalTarget(target, 1.0)),
        env, d, PrescribedLeafHumidity(), c.bisector)
    @test base.status != EquilibriumStomataClosed
    @test scaled.status == base.status
end
