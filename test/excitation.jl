@testset "Explicit excitation interfaces and independent leaf responses" begin
    @test isempty(Test.detect_ambiguities(LeafPhotosynthesis))
    for FT in (Float32, Float64)
        case=setup_excitation_test(FT)
        p=case.leaf.photosynthesis
        inputs=case.settings["inputs"]
        tolerances=case.settings[FT==Float32 ? "float32" : "float64"]
        rtol, atol=tolerances["relative_tolerance"], tolerances["flux_atol"]
        env=case.environment
        rates=biochemical_rates(p.temperature, env.temperature, env.oxygen)
        @test isconcretetype(LeafEnvironment{FT})
        @test isconcretetype(GasExchangeEnvironment{FT})
        @test fieldnames(LeafEnvironment{FT})==(
            :temperature, :absorbed_par, :biochemical_co2, :oxygen,
        )
        @test fieldnames(GasExchangeEnvironment{FT})==(
            :temperature,
            :absorbed_par,
            :ambient_co2,
            :oxygen,
            :pressure,
            :relative_humidity,
            :vpd,
        )
        @test sizeof(LeafEnvironment{FT})==4sizeof(FT)
        @test sizeof(GasExchangeEnvironment{FT})==7sizeof(FT)
        @test isbitstype(PrescribedPSIIExcitation{FT})
        for light in inputs["absorbed_par"],
            fraction in inputs["psii_fractions"],
            co2_factor in inputs["co2_gamma_factors"]

            site=LeafEnvironment(
                env.temperature,
                light,
                rates.gamma_star*co2_factor,
                env.oxygen,
            )
            excitation=PrescribedPSIIExcitation(fraction*light)
            @test @inferred valid_excitation(excitation, light)
            @test (@inferred psii_excitation(
                p.electron_transport, light, excitation,
            ))===excitation.photons
            carbon=@inferred photosynthesize(case.leaf, site, excitation)
            turnover=@inferred biochemical_turnover(case.leaf, site, excitation)
            oxygen=@inferred oxygen_exchange(case.leaf, site, excitation)
            flux=@inferred fluorescence_inputs(p, site, excitation)
            fluorescence_result=@inferred fluorescence(case.fluorescence.regulated, flux)
            reference=excitation_demand_reference(p, site, excitation.photons)(
                BigFloat(site.biochemical_co2),
            )
            @test all(x->x isa FT, values(carbon))
            @test all(x->x isa FT, values(turnover))
            @test all(x->x isa FT, values(oxygen))
            @test isapprox(carbon.net_assimilation, FT(reference.net); rtol, atol)
            @test isapprox(carbon.electron_transport, FT(reference.supply); rtol, atol)
            @test isapprox(turnover.carboxylation, FT(reference.carboxylation); rtol, atol)
            @test isapprox(
                turnover.photorespiratory_co2,
                FT(reference.photorespiration);
                rtol,
                atol,
            )
            @test isapprox(
                turnover.linear_electron_flow,
                FT(reference.electrons);
                rtol,
                atol,
            )
            @test flux.psii_excitation===excitation.photons
            @test flux.linear_electron_flow===turnover.linear_electron_flow
            @test is_valid(fluorescence_result)
            @test fluorescence_result.status ==
                  (iszero(excitation.photons) ? FluorescenceDark : FluorescenceLit)
            o=case.leaf.oxygen
            # Gross O2 from carboxylation and oxygenation (answer 9; before: electrons / e_O,
            # the same value for this canonical stoichiometry).
            ref_oxygenation=reference.photorespiration/BigFloat(o.co2_per_oxygenation)
            ref_oxygen=reference.carboxylation +
                       (BigFloat(o.oxygen_per_oxygenation)-BigFloat(o.co2_per_oxygenation))*ref_oxygenation -
                       BigFloat(o.oxygen_per_oxygenation)*ref_oxygenation -
                       reference.respiration/BigFloat(o.respiratory_quotient)
            @test isapprox(oxygen.net_release, FT(ref_oxygen); rtol, atol)
            @test oxygen.linear_electron_flow===turnover.linear_electron_flow
            # Explicit broadband remains bitwise equal to the old entry points.
            @test photosynthesize(case.leaf, site, BroadbandExcitation())==photosynthesize(
                case.leaf,
                site,
            )
            @test biochemical_turnover(
                case.leaf, site, BroadbandExcitation(),
            )==biochemical_turnover(
                case.leaf,
                site,
            )
            @test oxygen_exchange(case.leaf, site, BroadbandExcitation())==oxygen_exchange(
                case.leaf,
                site,
            )
        end
        site=LeafEnvironment(env.temperature, env.absorbed_par, env.ambient_co2, env.oxygen)
        excitation=PrescribedPSIIExcitation(
            p.electron_transport.psii_fraction*env.absorbed_par,
        )
        @test excitation_allocations(case, site, excitation)==0
        @test electron_transport(
            p.electron_transport,
            env.absorbed_par,
            rates.jmax,
            BroadbandExcitation(),
        ) === electron_transport(p.electron_transport, env.absorbed_par, rates.jmax)
        @test isempty(
            photosynthesize.(
            Ref(case.leaf),
            LeafEnvironment{FT}[],
            PrescribedPSIIExcitation{FT}[],
        ),
        )
        @test isconcretetype(
            eltype(
            photosynthesize.(
            Ref(case.leaf),
            LeafEnvironment{FT}[],
            PrescribedPSIIExcitation{FT}[],
        ),
        ),
        )
    end
end

@testset "Explicit excitation in diffusion, equilibrium, stomata and sensitivities" begin
    for FT in (Float32, Float64)
        case=setup_excitation_test(FT)
        p, base=case.leaf.photosynthesis, case.environment
        inputs=case.settings["inputs"]
        tol=case.settings[FT==Float32 ? "float32" : "float64"]
        rtol, atol=tol["relative_tolerance"], tol["flux_atol"]
        for light in inputs["absorbed_par"], fraction in inputs["psii_fractions"]
            env=GasExchangeEnvironment(
                base.temperature,
                light,
                base.ambient_co2,
                base.oxygen,
                base.pressure,
                base.relative_humidity,
                base.vpd,
            )
            excitation=PrescribedPSIIExcitation(light*fraction)
            fixed=@inferred gas_exchange(
                case.leaf,
                env,
                case.state,
                case.diffusion,
                excitation,
            )
            reference=excitation_equilibrium_reference(
                p,
                case.steady.stomata.target,
                env,
                case.diffusion,
                excitation.photons;
                fixed_gs = case.state.conductance,
            )
            @test isapprox(
                fixed.biochemical_co2,
                FT(reference.co2);
                rtol,
                atol = case.solver.co2_atol,
            )
            @test isapprox(
                fixed.net_assimilation,
                FT(reference.carbon.net);
                rtol,
                atol,
            )
            @test abs(fixed.diffusion_residual)<=atol
            equilibrium=@inferred equilibrium_gas_exchange(
                case.steady,
                env,
                case.diffusion,
                PrescribedLeafHumidity(), case.solver,
                excitation,
            )
            @test is_valid(equilibrium)
            @test equilibrium.status===EquilibriumConverged
            @test equilibrium.iterations isa Int
            ref_eq=excitation_equilibrium_reference(
                p,
                case.steady.stomata.target,
                env,
                case.diffusion,
                excitation.photons,
            )
            @test isapprox(
                equilibrium.exchange.biochemical_co2,
                FT(ref_eq.co2);
                rtol,
                atol = 4case.solver.co2_atol,
            )
            @test isapprox(
                equilibrium.exchange.net_assimilation,
                FT(ref_eq.carbon.net);
                rtol,
                atol,
            )
            site=LeafEnvironment(
                env.temperature,
                env.absorbed_par,
                equilibrium.exchange.biochemical_co2,
                env.oxygen,
            )
            @test fluorescence_inputs(p, site, excitation).psii_excitation===excitation.photons
            @test isapprox(
                photosynthesize(p, site, excitation).net_assimilation,
                equilibrium.exchange.net_assimilation;
                rtol,
                atol,
            )
            tendencies=@inferred leaf_tendencies(
                case.leaf,
                env,
                case.state,
                case.diffusion,
                excitation,
            )
            @test tendencies.gas_exchange==fixed
            fixed_site=LeafEnvironment(
                env.temperature,
                env.absorbed_par,
                fixed.biochemical_co2,
                env.oxygen,
            )
            @test tendencies.oxygen==oxygen_exchange(case.leaf, fixed_site, excitation)
            drivers=StomatalDrivers(
                fixed.net_assimilation,
                fixed.surface_co2,
                env.pressure,
                env.relative_humidity,
                env.vpd,
            )
            @test tendencies.conductance_tendency==stomatal_tendency(
                case.leaf,
                case.state,
                drivers,
                case.diffusion,
            )
            # Existing and explicit broadband paths agree, including native statuses.
            @test gas_exchange(
                case.leaf,
                env,
                case.state,
                case.diffusion,
                BroadbandExcitation(),
            )==gas_exchange(case.leaf, env, case.state, case.diffusion)
            @test equilibrium_gas_exchange(
                case.steady,
                env,
                case.diffusion,
                PrescribedLeafHumidity(), case.solver,
                BroadbandExcitation(),
            )==equilibrium_gas_exchange(
                case.steady, env, case.diffusion, PrescribedLeafHumidity(), case.solver,
            )
            @test leaf_tendencies(
                case.leaf,
                env,
                case.state,
                case.diffusion,
                BroadbandExcitation(),
            )==leaf_tendencies(case.leaf, env, case.state, case.diffusion)
        end
        env=GasExchangeEnvironment(
            base.temperature,
            inputs["sensitivity_light"],
            base.ambient_co2,
            base.oxygen,
            base.pressure,
            base.relative_humidity,
            base.vpd,
        )
        excitation=PrescribedPSIIExcitation(env.absorbed_par*inputs["sensitivity_fraction"])
        fixed=gas_exchange(p, env, case.state, case.diffusion, excitation)
        derivative=@inferred assimilation_sensitivity(
            p,
            env,
            case.state,
            case.diffusion,
            excitation,
        )
        @test derivative===assimilation_sensitivity(
            p,
            env,
            case.state,
            case.diffusion,
            excitation,
            fixed,
        )
        @test all(x->x isa FT, values(derivative))
        gs=BigFloat(case.state.conductance)
        h=gs*BigFloat(inputs["reference_difference_fraction"])
        plus=excitation_equilibrium_reference(
            p,
            case.steady.stomata.target,
            env,
            case.diffusion,
            excitation.photons;
            fixed_gs = gs+h,
        )
        minus=excitation_equilibrium_reference(
            p,
            case.steady.stomata.target,
            env,
            case.diffusion,
            excitation.photons;
            fixed_gs = gs-h,
        )
        @test isapprox(
            derivative.dnet_assimilation_dgs,
            FT((plus.carbon.net-minus.carbon.net)/(2h));
            rtol = tol["sensitivity_relative_tolerance"],
        )
        @test isapprox(
            derivative.dco2_dgs,
            FT((plus.co2-minus.co2)/(2h));
            rtol = tol["sensitivity_relative_tolerance"],
        )
        @test assimilation_sensitivity(
            p,
            env,
            case.state,
            case.diffusion,
            BroadbandExcitation(),
        )==assimilation_sensitivity(p, env, case.state, case.diffusion)
        old=gas_exchange(p, env, case.state, case.diffusion)
        @test assimilation_sensitivity(
            p,
            env,
            case.state,
            case.diffusion,
            BroadbandExcitation(),
            old,
        )==assimilation_sensitivity(p, env, case.state, case.diffusion, BroadbandExcitation())
        # An exchange with other air is not a solution for this one.
        other_air = GasExchangeEnvironment(map(fieldnames(typeof(env))) do name
            name === :ambient_co2 ? FT(1.5) * env.ambient_co2 : getfield(env, name)
        end...)
        @test all(isnan, values(assimilation_sensitivity(
            p, other_air, case.state, case.diffusion, BroadbandExcitation(), old)))
        # What a coarse solver has left between supply and uptake is no such sign.
        left = FT(0.1)
        coarse = merge(old, (; diffusion_residual = old.diffusion_residual + left))
        conversion = case.diffusion.mole_to_micromole / env.pressure
        air = GasExchangeEnvironment(map(fieldnames(typeof(env))) do name
            name === :ambient_co2 ? env.ambient_co2 + left / (old.conductance * conversion) :
            getfield(env, name)
        end...)
        @test all(isfinite, values(assimilation_sensitivity(
            p, air, case.state, case.diffusion, BroadbandExcitation(), coarse)))
    end
end

@testset "Invalid light, optional diagnostics and extension compatibility" begin
    for FT in (Float32, Float64)
        case=setup_excitation_test(FT)
        p, env=case.leaf.photosynthesis, case.environment
        site=LeafEnvironment(env.temperature, env.absorbed_par, env.ambient_co2, env.oxygen)
        exchange=gas_exchange(p, env, case.state, case.diffusion)
        disabled=LeafModel(; photosynthesis = p)
        for bad in (FT(-1), FT(NaN), FT(Inf), nextfloat(env.absorbed_par))
            input=PrescribedPSIIExcitation(bad)
            @test !valid_excitation(input, env.absorbed_par)
            @test isnan(
                electron_transport(p.electron_transport, env.absorbed_par, one(FT), input),
            )
            @test all(isnan, values(@inferred photosynthesize(case.leaf, site, input)))
            @test all(isnan, values(@inferred biochemical_turnover(case.leaf, site, input)))
            @test all(isnan, values(@inferred oxygen_exchange(case.leaf, site, input)))
            @test isnothing(oxygen_exchange(disabled, site, input))
            @test isnothing(fluorescence(NoFluorescence(), p, site, input))
            fixed=@inferred gas_exchange(case.leaf, env, case.state, case.diffusion, input)
            @test all(isnan, values(carbon_fluxes(fixed)))
            @test all(isnan, values(Base.structdiff(fixed, carbon_fluxes(fixed))))
            result=@inferred equilibrium_gas_exchange(
                case.steady,
                env,
                case.diffusion,
                PrescribedLeafHumidity(), case.solver,
                input,
            )
            @test result.status===EquilibriumInvalidInput
            @test !is_valid(result)
            @test result.iterations===0
            @test all(isnan, values(carbon_fluxes(result.exchange)))
            @test all(
                isnan,
                values(assimilation_sensitivity(p, env, case.state, case.diffusion, input)),
            )
            @test all(
                isnan,
                values(
                    assimilation_sensitivity(
                    p,
                    env,
                    case.state,
                    case.diffusion,
                    input,
                    exchange,
                ),
                ),
            )
            flux=@inferred fluorescence_inputs(p, site, input)
            @test isnan(flux.psii_excitation)&&isnan(flux.linear_electron_flow)
            @test fluorescence(case.fluorescence.regulated, flux).status===FluorescenceInvalidInput
        end
        Other=FT==Float32 ? Float64 : Float32
        mismatch=PrescribedPSIIExcitation(Other(env.absorbed_par/2))
        # Precision rule (R3a, M2): an excitation of another binary precision is a
        # MethodError of every entry point, not a NaN result.
        @test_throws MethodError valid_excitation(mismatch, env.absorbed_par)
        @test_throws MethodError electron_transport(
            p.electron_transport,
            env.absorbed_par,
            one(FT),
            mismatch,
        )
        @test_throws MethodError photosynthesize(case.leaf, site, mismatch)
        @test_throws MethodError biochemical_turnover(case.leaf, site, mismatch)
        @test_throws MethodError oxygen_exchange(case.leaf, site, mismatch)
        @test_throws MethodError assimilation_sensitivity(
            p,
            env,
            case.state,
            case.diffusion,
            mismatch,
            exchange,
        )
        @test_throws MethodError gas_exchange(
            case.leaf,
            env,
            case.state,
            case.diffusion,
            mismatch,
        )
        @test_throws MethodError equilibrium_gas_exchange(
            case.steady,
            env,
            case.diffusion,
            PrescribedLeafHumidity(), case.solver,
            mismatch,
        )
        @test_throws MethodError fluorescence_inputs(p, site, mismatch)
        @test !valid_excitation(PrescribedPSIIExcitation(one(FT)), zero(FT))
        @test valid_excitation(PrescribedPSIIExcitation(zero(FT)), zero(FT))
        broadband_only=BroadbandOnlyElectrons(
            p.electron_transport.psii_fraction*p.electron_transport.psii_yield,
            p.electron_transport.psii_fraction,
        )
        custom=with_test_electrons(p, broadband_only)
        @test photosynthesize(custom, site).electron_transport===electron_transport(
            broadband_only,
            site.absorbed_par,
            biochemical_rates(p.temperature, site.temperature, site.oxygen).jmax,
            BroadbandExcitation(),
        )
        @test photosynthesize(custom, site, BroadbandExcitation())==photosynthesize(
            custom,
            site,
        )
        @test_throws MethodError photosynthesize(
            custom,
            site,
            PrescribedPSIIExcitation(zero(FT)),
        )
        custom_leaf=LeafModel(;
            photosynthesis = BroadbandOnlyPhotosynthesis(one(FT)),
            oxygen = BroadbandOnlyOxygen(),
        )
        @test photosynthesize(custom_leaf, site, BroadbandExcitation())==photosynthesize(
            custom_leaf,
            site,
        )
        @test oxygen_exchange(custom_leaf, site, BroadbandExcitation())==oxygen_exchange(
            custom_leaf,
            site,
        )
        @test_throws MethodError photosynthesize(
            custom_leaf,
            site,
            PrescribedPSIIExcitation(zero(FT)),
        )
        extra=ExtraBandTestExcitation(
            env.absorbed_par*case.settings["inputs"]["extra_band_factor"],
        )
        @test valid_excitation(extra, env.absorbed_par)
        @test !valid_excitation(PrescribedPSIIExcitation(extra.photons), env.absorbed_par)
        @test all(isfinite, values(photosynthesize(p, site, extra)))
        @test fluorescence_inputs(p, site, extra).psii_excitation===extra.photons
        @test is_valid(equilibrium_gas_exchange(
            case.steady, env, case.diffusion, PrescribedLeafHumidity(), case.solver, extra,
        ))
        @test all(
            isfinite,
            values(assimilation_sensitivity(p, env, case.state, case.diffusion, extra)),
        )
    end
end

@testset "Excitation across carbon closures and stomatal targets" begin
    for FT in (Float32, Float64)
        case=setup_excitation_test(FT)
        base, env=case.leaf.photosynthesis, case.environment
        inputs=case.settings["inputs"]
        tol=case.settings[FT==Float32 ? "float32" : "float64"]
        rtol, atol=tol["relative_tolerance"], tol["flux_atol"]
        for limitation in
            (MinimumLimitation(), QuadraticLimitation(inputs["carbon_curvature"])),
            assimilation_sign in (SignedAssimilation(), NonnegativeAssimilation())

            p=C3Photosynthesis(;
                base.temperature,
                base.electron_transport,
                base.stoichiometry,
                limitation,
                assimilation_sign,
            )
            rates=biochemical_rates(p.temperature, env.temperature, env.oxygen)
            for fraction in inputs["psii_fractions"], factor in inputs["co2_gamma_factors"]
                input=PrescribedPSIIExcitation(env.absorbed_par*fraction)
                site=LeafEnvironment(
                    env.temperature,
                    env.absorbed_par,
                    rates.gamma_star*factor,
                    env.oxygen,
                )
                response=@inferred photosynthesize(p, site, input)
                reference=excitation_demand_reference(p, site, input.photons)(
                    BigFloat(site.biochemical_co2),
                )
                @test isapprox(response.net_assimilation, FT(reference.net); rtol, atol)
                if assimilation_sign isa SignedAssimilation
                    turnover=@inferred biochemical_turnover(p, site, input)
                    @test isapprox(
                        turnover.linear_electron_flow,
                        FT(reference.electrons);
                        rtol,
                        atol,
                    )
                    @test fluorescence_inputs(
                        p, site, input,
                    ).linear_electron_flow===turnover.linear_electron_flow
                else
                    @test_throws MethodError biochemical_turnover(p, site, input)
                end
                for target in (case.steady.stomata.target, case.medlyn)
                    reference_eq=excitation_equilibrium_reference(
                        p,
                        target,
                        env,
                        case.diffusion,
                        input.photons,
                    )
                    for solver in (case.solver, case.bisection)
                        result=@inferred equilibrium_gas_exchange(
                            p,
                            SteadyStateStomata(target),
                            env,
                            case.diffusion,
                            PrescribedLeafHumidity(), solver,
                            input,
                        )
                        @test is_valid(result)
                        @test result.status===EquilibriumConverged
                        @test isapprox(
                            result.exchange.biochemical_co2,
                            FT(reference_eq.co2);
                            rtol,
                            atol = 4solver.co2_atol,
                        )
                        @test isapprox(
                            result.exchange.net_assimilation,
                            FT(reference_eq.carbon.net);
                            rtol,
                            atol = 4solver.flux_atol,
                        )
                    end
                end
            end
        end
    end
end

@testset "Explicit excitation CPU batches" begin
    check_excitation_batches(identity, () -> nothing)
end
