# Coupled leaf-surface humidity equilibrium: fixed point, large-g_b limit,
# ForwardDiff sensitivities through all inputs, zero allocation, Float32/Float64,
# dew and water-stress rules, and KernelAbstractions execution.

using LeafPhotosynthesis: leaf_surface_vpd, leaf_surface_relative_humidity

const _HAS_AD_SURFACE = Base.find_package("ForwardDiff") !== nothing
const _HAS_KA_SURFACE = Base.find_package("KernelAbstractions") !== nothing
if _HAS_AD_SURFACE
    using ForwardDiff
end
if _HAS_KA_SURFACE
    using KernelAbstractions
    @eval @kernel function _surface_eq_kernel!(
        out, @Const(envs), @Const(waters), leaf, diff, solver,
    )
        i = @index(Global)
        @inbounds out[i] = equilibrium_gas_exchange(leaf, envs[i], diff, waters[i], solver)
    end
end

function surface_solver_allocs(leaf, env, diff, water, solver)
    equilibrium_gas_exchange(leaf, env, diff, water, solver)
    return @allocated equilibrium_gas_exchange(leaf, env, diff, water, solver)
end

@testset "Leaf-surface humidity equilibrium" begin
    @testset "Fixed point, large-g_b limit, dew, stress, g0=0, and Float32 ($FT)" for FT in (
        Float32, Float64,
    )
        p = read_bonan_parameters(FT, parameter_path)
        settings = read_bonan_parameters(FT, joinpath(EXAMPLES, "parameters", "core_exchange.toml"))
        leaf, d = core_leaf(FT, p, settings)
        env0 = core_environment(FT, p, settings)
        solver = core_solver(FT, settings)
        bisector = core_solver(FT, settings; method = Bisection())
        s = settings["stomata"]
        bb = leaf.stomata.target
        med = Medlyn{FT}(;
            minimum_conductance = s["minimum_conductance"],
            slope = s["medlyn_slope"],
            micromole_to_mole = s["micromole_to_mole"],
            vpd_floor = s["vpd_floor"],
        )
        cyto = setup_cytochrome_stress(FT).cyto_leaf.photosynthesis
        base = leaf.photosynthesis
        quad_c3 = C3Photosynthesis(;
            temperature = base.temperature,
            electron_transport = base.electron_transport,
            stoichiometry = base.stoichiometry,
            limitation = QuadraticLimitation(FT(0.95)),
            assimilation_sign = SignedAssimilation(),
        )

        # Layout, type stability, and zero allocation
        water = WaterVaporDiffusion(FT(0.8))
        steady_med = LeafModel(quad_c3, SteadyStateStomata(med), NoOxygenExchange())
        steady_bb = LeafModel(quad_c3, SteadyStateStomata(bb), NoOxygenExchange())
        @test isbitstype(typeof(water)) && isbitstype(PrescribedLeafHumidity)
        @test surface_solver_allocs(steady_med, env0, d, water, solver) == 0
        @test surface_solver_allocs(steady_bb, env0, d, water, solver) == 0
        @test surface_solver_allocs(steady_med, env0, d, PrescribedLeafHumidity(), solver) == 0

        # Fixed point: insert solved state back into every coupled equation
        rt_eq = FT === Float32 ? FT(2e-5) : FT(1e-11)
        at_pa = FT === Float32 ? FT(5e-4) : FT(1e-8)
        # Each law with the humidity it reads: (relative humidity, deficit [Pa])
        dryness = ((bb, ((0.0, NaN), (0.45, NaN), (1.0, NaN))),
            (med, ((NaN, -200.0), (NaN, 40.0), (NaN, 1800.0))))
        for photo in (quad_c3, cyto),
            (raw_target, states) in dryness, (rh, vpd) in map(x -> FT.(x), states),
            scale in FT.((0.35, 1.0)),
            gbw in FT.((0.2, Inf)),
            light in FT.((0.0, 1200.0))

            target = isone(scale) ? raw_target : ScaledStomatalTarget(raw_target, scale)
            env = GasExchangeEnvironment(env0.temperature, light, env0.ambient_co2,
                env0.oxygen, env0.pressure, rh, vpd)
            w = WaterVaporDiffusion(gbw)
            sol = @inferred equilibrium_gas_exchange(
                photo, SteadyStateStomata(target), env, d, w, solver,
            )
            @test is_valid(sol) && sol.status == EquilibriumConverged
            @test sol.stomatal_conductance isa FT && sol.exchange.biochemical_co2 isa FT
            x = sol.exchange
            gs = sol.stomatal_conductance
            flux_pa = x.net_assimilation * env.pressure / d.mole_to_micromole
            @test isapprox(
                x.surface_co2, env.ambient_co2 - flux_pa / d.boundary_conductance_co2; rtol = rt_eq,
                atol = at_pa,
            )
            @test isapprox(
                x.intercellular_co2, x.surface_co2 - flux_pa * d.diffusivity_ratio / gs;
                rtol = rt_eq, atol = at_pa,
            )
            @test isapprox(
                x.biochemical_co2, x.intercellular_co2 - flux_pa / d.mesophyll_conductance;
                rtol = rt_eq,
                atol = at_pa,
            )
            bio = photosynthesize(
                photo, LeafEnvironment(env.temperature, light, x.biochemical_co2, env.oxygen),
            )
            @test x.net_assimilation === bio.net_assimilation
            ds = @inferred leaf_surface_vpd(w, StomatalState(gs), env.vpd)
            hs = @inferred leaf_surface_relative_humidity(
                w, StomatalState(gs), env.relative_humidity,
            )
            target_gs = target_conductance(
                target,
                StomatalDrivers(x.net_assimilation, x.surface_co2, env.pressure, hs, ds), d,
            )
            @test isapprox(
                gs, target_gs; rtol = FT === Float32 ? FT(1e-5) : FT(1e-12), atol = 32eps(FT),
            )
            at_solution = StomatalDrivers(
                x.net_assimilation, x.surface_co2, env.pressure, env.relative_humidity, env.vpd,
            )
            @test target_conductance(target, at_solution, d, w) ≈ gs rtol = 32eps(FT)
            isnan(vpd) && continue
            # The same water leaves through the stomata as through the boundary layer.
            tr = transpiration_sensitivity(
                w, StomatalState(gs), env.vpd, env.pressure,
            ).transpiration
            @test isapprox(gs * ds / env.pressure, tr; rtol = 64eps(FT), atol = 64eps(FT))
        end

        # Dry air and a small minimum conductance: Ball–Berry has several steady states, and one
        # from g0 = 0.01 on. The solver gives one of them.
        function steady_states(g0, rh)
            target = BallBerry{FT}(FT(g0), bb.slope, bb.micromole_to_mole)
            env = GasExchangeEnvironment(env0.temperature, env0.absorbed_par, env0.ambient_co2,
                env0.oxygen, env0.pressure, FT(rh), FT(NaN))
            w = WaterVaporDiffusion(FT(0.05))
            r, electrons, _ = LeafPhotosynthesis.light_supply(quad_c3, env, BroadbandExcitation())
            minimum_conductance, coefficient = LeafPhotosynthesis.closure_coefficients(
                target, env, d, w,
            )
            residual(co2) = LeafPhotosynthesis.equilibrium_residual(
                co2, quad_c3, r, electrons, env, d, target, w, minimum_conductance, coefficient).residual
            falling = map(
                co2 -> signbit(residual(FT(co2))), range(0, 2 * env.ambient_co2; length = 2000),
            )
            @test is_valid(equilibrium_gas_exchange(
                quad_c3, SteadyStateStomata(target), env, d, w, solver,
            ))
            return count(i -> falling[i] != falling[i + 1], 1:(length(falling) - 1))
        end
        @test maximum(rh -> steady_states(0.002, rh), 0.02:0.02:0.2) == 3
        @test all(rh -> steady_states(0.01, rh) == 1, 0.02:0.02:0.2)

        # Bisection agrees with SafeguardedNewton
        for target in (bb, med, ScaledStomatalTarget(med, FT(0.4)))
            n_sol = equilibrium_gas_exchange(
                quad_c3, SteadyStateStomata(target), env0, d, water, solver,
            )
            b_sol = equilibrium_gas_exchange(
                quad_c3, SteadyStateStomata(target), env0, d, water, bisector,
            )
            @test is_valid(n_sol) && is_valid(b_sol)
            @test isapprox(
                n_sol.stomatal_conductance, b_sol.stomatal_conductance;
                rtol = FT === Float32 ? FT(1e-4) : FT(1e-9),
            )
            @test isapprox(
                n_sol.exchange.biochemical_co2, b_sol.exchange.biochemical_co2;
                rtol = FT === Float32 ? FT(1e-4) : FT(1e-9),
            )
        end

        # Large g_b recovers PrescribedLeafHumidity; finite g_b opens stomata further
        for target in (bb, med)
            prescribed = equilibrium_gas_exchange(
                quad_c3, SteadyStateStomata(target), env0, d, PrescribedLeafHumidity(), solver,
            )
            inf_gb = equilibrium_gas_exchange(
                quad_c3, SteadyStateStomata(target), env0, d, WaterVaporDiffusion(FT(Inf)),
                solver,
            )
            huge_gb = equilibrium_gas_exchange(
                quad_c3, SteadyStateStomata(target), env0, d, WaterVaporDiffusion(FT(1e6)),
                solver,
            )
            finite_gb = equilibrium_gas_exchange(
                quad_c3, SteadyStateStomata(target), env0, d, WaterVaporDiffusion(FT(0.5)),
                solver,
            )
            @test isapprox(
                inf_gb.stomatal_conductance, prescribed.stomatal_conductance; rtol = 64eps(FT),
            )
            @test isapprox(
                huge_gb.stomatal_conductance, prescribed.stomatal_conductance;
                rtol = FT === Float32 ? FT(1e-4) : FT(1e-5),
            )
            @test finite_gb.stomatal_conductance > prescribed.stomatal_conductance
            @test finite_gb.exchange.net_assimilation > prescribed.exchange.net_assimilation
        end

        # Dew: Medlyn floors negative D_a at vpd_floor identically to D_a = 0; BallBerry rejects h_a > 1
        dew_env = GasExchangeEnvironment(env0.temperature, env0.absorbed_par, env0.ambient_co2,
            env0.oxygen, env0.pressure, one(FT), FT(-500))
        sat_env = GasExchangeEnvironment(env0.temperature, env0.absorbed_par, env0.ambient_co2,
            env0.oxygen, env0.pressure, one(FT), zero(FT))
        @test equilibrium_gas_exchange(steady_med, dew_env, d, water, solver) ===
              equilibrium_gas_exchange(steady_med, sat_env, d, water, solver)
        @test equilibrium_gas_exchange(steady_bb, sat_env, d, water, solver).stomatal_conductance ≈
              equilibrium_gas_exchange(
            steady_bb, sat_env, d, PrescribedLeafHumidity(), solver,
        ).stomatal_conductance rtol = 64eps(FT)
        over_rh = GasExchangeEnvironment(env0.temperature, env0.absorbed_par, env0.ambient_co2,
            env0.oxygen, env0.pressure, FT(1.05), FT(-500))
        @test equilibrium_gas_exchange(
            steady_bb, over_rh, d, water, solver,
        ).status == EquilibriumInvalidInput

        # Zero minimum conductance (open root and closed limit) + warm start + invalid g_bw
        for zero_t in (BallBerry{FT}(zero(FT), bb.slope, bb.micromole_to_mole),
            Medlyn{FT}(zero(FT), med.slope, med.micromole_to_mole, med.vpd_floor))
            open_sol = @inferred equilibrium_gas_exchange(
                quad_c3, SteadyStateStomata(zero_t), env0, d, water, solver,
            )
            @test open_sol.status == EquilibriumConverged &&
                  open_sol.stomatal_conductance > zero(FT)
            ds = leaf_surface_vpd(water, StomatalState(open_sol.stomatal_conductance), env0.vpd)
            hs = leaf_surface_relative_humidity(
                water, StomatalState(open_sol.stomatal_conductance), env0.relative_humidity,
            )
            @test isapprox(open_sol.stomatal_conductance,
                target_conductance(zero_t,
                    StomatalDrivers(
                        open_sol.exchange.net_assimilation, open_sol.exchange.surface_co2,
                        env0.pressure, hs, ds,
                    ), d);
                rtol = FT === Float32 ? FT(1e-5) : FT(1e-11))
            low_ca = GasExchangeEnvironment(env0.temperature, env0.absorbed_par, FT(2),
                env0.oxygen, env0.pressure, env0.relative_humidity, env0.vpd)
            closed_sol = equilibrium_gas_exchange(
                quad_c3, SteadyStateStomata(zero_t), low_ca, d, water, solver,
            )
            @test closed_sol.status == EquilibriumStomataClosed && is_valid(closed_sol)
        end
        sol0 = equilibrium_gas_exchange(steady_med, env0, d, water, solver)
        warm = equilibrium_gas_exchange(
            steady_med, env0, d, water, solver, BroadbandExcitation(),
            sol0.exchange.biochemical_co2,
        )
        @test is_valid(warm) && warm.iterations == 1
        for bad_gb in FT.((-1, 0, NaN))
            bad = equilibrium_gas_exchange(steady_med, env0, d, WaterVaporDiffusion(bad_gb), solver)
            @test bad.status == EquilibriumInvalidInput && !is_valid(bad)
            @test isnan(leaf_surface_vpd(
                WaterVaporDiffusion(bad_gb), StomatalState(FT(0.2)), env0.vpd,
            ))
            @test isnan(leaf_surface_relative_humidity(
                WaterVaporDiffusion(bad_gb), StomatalState(FT(0.2)), env0.relative_humidity,
            ))
        end
        other = FT === Float32 ? Float64 : Float32
        @test_throws MethodError equilibrium_gas_exchange(
            steady_med, env0, d, WaterVaporDiffusion(other(0.8)), solver,
        )

        # KernelAbstractions CPU kernel execution
        if _HAS_KA_SURFACE
            envs = [
                GasExchangeEnvironment(env0.temperature, l, env0.ambient_co2,
                    env0.oxygen, env0.pressure, env0.relative_humidity, v)
                for l in FT.((0, 200, 1200)) for v in FT.((0, 1200, 3500))
            ]
            waters = [WaterVaporDiffusion(FT(0.4) + FT(0.2) * FT(i)) for i in eachindex(envs)]
            expected = equilibrium_gas_exchange.(steady_med, envs, d, waters, solver)
            out = similar(expected)
            backend = KernelAbstractions.CPU()
            _surface_eq_kernel!(backend)(
                out, envs, waters, steady_med, d, solver; ndrange = length(envs),
            )
            KernelAbstractions.synchronize(backend)
            @test out == expected
        end
    end

    if _HAS_AD_SURFACE
        @testset "ForwardDiff gradients and Hessians through all inputs against finite differences" begin
            p = read_bonan_parameters(Float64, parameter_path)
            settings = read_bonan_parameters(
                Float64, joinpath(EXAMPLES, "parameters", "core_exchange.toml"),
            )
            leaf, d0 = core_leaf(Float64, p, settings)
            env0 = core_environment(Float64, p, settings)
            coarse = EquilibriumSolver(SafeguardedNewton(4), 1e-4, 0.0, 1e-4, 0.0, 60)
            bisect = EquilibriumSolver(Bisection(), 1e-8, 0.0, 1e-8, 0.0, 100)
            tight = EquilibriumSolver(SafeguardedNewton(4), 1e-13, 0.0, 1e-13, 0.0, 100)
            s = settings["stomata"]
            photo = C3Photosynthesis(;
                temperature = leaf.photosynthesis.temperature,
                electron_transport = leaf.photosynthesis.electron_transport,
                stoichiometry = leaf.photosynthesis.stoichiometry,
                limitation = QuadraticLimitation(0.95),
                assimilation_sign = SignedAssimilation(),
            )
            # Vector of all continuous inputs: [T, PAR, Ca, O2, P, rh, vpd, g_bc, g_m, ratio, g_bw, g0, g1, vpd_floor, beta]
            x0 =
                [env0.temperature, env0.absorbed_par, env0.ambient_co2, env0.oxygen, env0.pressure,
                    0.55, 1600.0, d0.boundary_conductance_co2, d0.mesophyll_conductance,
                    d0.diffusivity_ratio,
                    0.65, s["minimum_conductance"], s["medlyn_slope"], s["vpd_floor"], 0.7]

            function eval_law(law, slv, v)
                env = GasExchangeEnvironment(v[1], v[2], v[3], v[4], v[5], v[6], v[7])
                diff = SeriesDiffusion(v[8], v[9], v[10], oftype(v[1], 1e6))
                water = WaterVaporDiffusion(v[11])
                base_t =
                    law === :medlyn ?
                    Medlyn(v[12], v[13], oftype(v[1], 1e-6), v[14]) :
                    BallBerry(v[12], v[13], oftype(v[1], 1e-6))
                sol = equilibrium_gas_exchange(
                    photo, SteadyStateStomata(ScaledStomatalTarget(base_t, v[15])), env, diff,
                    water, slv,
                )
                return sol.stomatal_conductance,
                sol.exchange.net_assimilation,
                sol.exchange.biochemical_co2
            end

            for (law, g1_val) in (
                (:medlyn, s["medlyn_slope"]), (:ballberry, leaf.stomata.target.slope),
            )
                x = copy(x0)
                x[13] = g1_val
                f_vec(slv, v) = collect(eval_law(law, slv, v))
                J_fd = Matrix{Float64}(undef, 3, length(x))
                for j in eachindex(x)
                    h = max(abs(x[j]) * 1e-7, 1e-9)
                    xp, xm = copy(x), copy(x)
                    xp[j] += h
                    xm[j] -= h
                    J_fd[:, j] .= (f_vec(tight, xp) .- f_vec(tight, xm)) ./ (2h)
                end
                for slv in (coarse, bisect)
                    J_ad = ForwardDiff.jacobian(v -> f_vec(slv, v), x)
                    @test all(isfinite, J_ad)
                    @test isapprox(J_ad, J_fd; rtol = 1e-6, atol = 1e-9)
                end
                # Active derivative with respect to boundary_conductance_water on unfloored branch
                dg_dgb = ForwardDiff.derivative(gb -> begin
                        v = typeof(gb).(x);
                        v[11] = gb;
                        eval_law(law, coarse, v)[1]
                    end, x[11])
                @test dg_dgb < 0

                # Seeded zero water stress (beta = 0): exact right derivative
                d_beta0 = ForwardDiff.derivative(b -> begin
                        v = typeof(b).(x);
                        v[15] = b;
                        eval_law(law, coarse, v)[1]
                    end, 0.0)
                h = 1e-8
                vp = copy(x)
                vp[15] = h
                v0 = copy(x)
                v0[15] = 0.0
                fd_beta0 = (eval_law(law, tight, vp)[1] - eval_law(law, tight, v0)[1]) / h
                @test isapprox(d_beta0, fd_beta0; rtol = 1e-6)

                # Hessian accuracy even under coarse primal tolerances (tests tangent polishing)
                sub(w) = begin
                    v = collect(promote(x..., w...))[1:length(x)]
                    v[1], v[7], v[11] = w[1], w[2], w[3]
                    if law === :ballberry
                        v[6] = w[2] / 3000.0
                    end
                    eval_law(law, coarse, v)[1]
                end
                sub_tight(w) = begin
                    v = collect(promote(x..., w...))[1:length(x)]
                    v[1], v[7], v[11] = w[1], w[2], w[3]
                    if law === :ballberry
                        v[6] = w[2] / 3000.0
                    end
                    eval_law(law, tight, v)[1]
                end
                w0 = [x[1], 1600.0, x[11]]
                @test isapprox(
                    ForwardDiff.hessian(sub, w0), ForwardDiff.hessian(sub_tight, w0); rtol = 1e-9,
                    atol = 1e-12,
                )
            end

            # Medlyn floored branch (D_s < vpd_floor) has zero derivative wrt D_a and g_bw, nonzero wrt vpd_floor
            xf = copy(x0)
            xf[7] = 60.0
            xf[11] = 0.1
            xf[14] = 50.0
            gf = ForwardDiff.gradient(v -> eval_law(:medlyn, coarse, v)[1], xf)
            @test iszero(gf[7]) && iszero(gf[11]) && gf[14] < 0
        end
    end
end
