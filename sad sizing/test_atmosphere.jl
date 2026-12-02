"""Focused atmosphere checks. Add --mission-smoke for one sizing/mission check."""

using Test
using TASOPT

include(joinpath(@__DIR__, "run_sad_sizing.jl"))
include(TASOPT.__TASOPTindices__)

# A feasible test fixture isolates the ceiling-search bounds from mission physics.
struct CeilingBoundsFixture
    queried_altitudes_ft::Vector{Float64}
end

function RadiusTrade.ceiling_trial(variant::CeilingBoundsFixture, payload, altitude,
        settings::RadiusTrade.Settings)
    push!(variant.queried_altitudes_ft, altitude)
    return (; feasible=true)
end

profile_path = normpath(joinpath(@__DIR__, "..", "data", "atmosphere", "15N",
    "tasopt_mean_atmosphere_15N.csv"))
WorkflowPaths.configure_case!(latitude="15N", scenario="mean", atmos_path=profile_path)
WorkflowPaths.ensure_directories()
profile = WorkflowPaths.atmos_profile()

@testset "15N mean atmosphere" begin
    for i in eachindex(profile.altitude_m)
        h = profile.altitude_m[i] / 1000.0
        T, p, ρ, a, μ = TASOPT.atmos(h; profile)
        @test T ≈ profile.temperature_K[i]
        @test p ≈ profile.pressure_Pa[i]
        @test ρ ≈ profile.density_kg_m3[i]
        @test a > 0.0 && μ > 0.0
        @test TASOPT.atmos(h, 50.0; profile) == (T, p, ρ, a, μ)
    end
    h = (profile.altitude_m[20] + profile.altitude_m[21]) / 2000.0
    expected = ((profile.temperature_K[20] + profile.temperature_K[21]) / 2,
        (profile.pressure_Pa[20] + profile.pressure_Pa[21]) / 2,
        (profile.density_kg_m3[20] + profile.density_kg_m3[21]) / 2)
    @test all(isapprox.(TASOPT.atmos(h; profile)[1:3], expected))
    @test_throws DomainError TASOPT.atmos(-0.001; profile)
    @test_throws DomainError TASOPT.atmos(last(profile.altitude_m) / 1000.0 + 0.001; profile)
    @test WorkflowPaths.atmos_profile() === profile
    @test TASOPT.find_altitude_from_density(TASOPT.atmos(8.0)[3]) ≈ 8.0
end

@testset "Case paths and cached profile" begin
    derived = WorkflowPaths.model_path(:hybrid)
    summary = ExportSummary.summary_output_path()
    @test occursin(joinpath("15N", "mean", "models"), derived)
    @test occursin(joinpath("15N", "mean", "models"), WorkflowPaths.model_path(:e175))
    @test occursin(joinpath("15N", "mean", "models"), WorkflowPaths.model_path(:b737))
    @test occursin(joinpath("ISA", "outputs"),
        WorkflowPaths.output_path("payload_range", "test.csv"; isa=true))
    WorkflowPaths.check_altitude_range(0.0, 70_000.0 * TASOPT.ft_to_m)
    @test WorkflowPaths.atmos_profile() === profile
    WorkflowPaths.configure_case!()
    @test WorkflowPaths.atmos_profile() === nothing
    @test WorkflowPaths.build_dependencies([:e175, :b737]) == [:e175, :b737]
    @test WorkflowPaths.build_dependencies(collect(WorkflowPaths.ISA_MODELS)) ==
        collect(WorkflowPaths.ISA_MODELS)
    @test WorkflowPaths.model_path(:hybrid) != derived
    @test ExportSummary.summary_output_path() != summary
    WorkflowPaths.configure_case!(latitude="15N", scenario="mean", atmos_path=profile_path)
end

@testset "Mission ambient setup" begin
    ac = TASOPT.quickload_aircraft(WorkflowPaths.require_model(:e175))
    old_takeoff = ac.parm[imT0TO, 1]
    ac.parm[imDeltaTatm, :] .= 40.0
    TASOPT.set_atmosphere!(ac, 2; atmos_profile=profile)
    @test ac.parm[imDeltaTatm, 2] == 0.0
    @test ac.parm[imDeltaTatm, 1] == 40.0
    @test ac.parm[imT0TO, 1] == old_takeoff
    @test ac.parm[imT0TO, 2] ≈ TASOPT.atmos(ac.parm[imaltTO, 2] / 1000.0, profile)[1]
    ac.para[iaalt, ipcruise1, 2] = 12_125.0
    ac.para[iaMach, ipcruise1, 2] = 0.78
    TASOPT.set_ambient_conditions!(ac, ipcruise1; im=2, atmos_profile=profile)
    expected = TASOPT.atmos(12.125, profile)
    @test ac.pare[ieT0, ipcruise1, 2] ≈ expected[1]
    @test ac.pare[iep0, ipcruise1, 2] ≈ expected[2]
    @test ac.pare[ierho0, ipcruise1, 2] ≈ expected[3]
    @test ac.pare[ieu0, ipcruise1, 2] ≈ 0.78 * expected[4]
    PayloadRangeStudy.configure_off_design_mission!(ac, 4_000.0 * TASOPT.lbf_to_N,
        500.0, 35_000.0, 0.78)
    @test ac.parm[imDeltaTatm, 2] == 0.0
    @test ac.pare[ieT0, ipcruise1, 2] ≈ TASOPT.atmos(35_000.0 * TASOPT.ft_to_m / 1000.0)[1]
end

@testset "Payload/Mach atmosphere for every model" begin
    models = (WorkflowPaths.ISA_MODELS..., :hybrid_reduced_radius_no_interior,
        :hybrid_reduced_radius_composite_no_interior, :wing_optimized)
    try
        for latitude in ("ISA", "15N")
            WorkflowPaths.configure_case!(; latitude,
                atmos_path=latitude == "ISA" ? nothing : profile_path)
            selected_profile = WorkflowPaths.atmos_profile()
            for model in models
                ac = TASOPT.quickload_aircraft(WorkflowPaths.model_path(model; isa=true))
                PayloadMachSweep.ensure_off_design_mission!(ac)
                ac.parm[imT0TO, 2] = 320.0
                ac.parm[imDeltaTatm, 2] = 40.0
                PayloadMachSweep.configure_mission!(ac, 4_000.0, 0.78, 35_000.0, 600.0)
                expected = TASOPT.atmos(35_000.0 * TASOPT.ft_to_m / 1000.0;
                    profile=selected_profile)
                @test ac.parm[imDeltaTatm, 2] == 0.0
                @test ac.parm[imT0TO, 2] ≈
                    TASOPT.atmos(ac.parm[imaltTO, 2] / 1000.0; profile=selected_profile)[1]
                @test ac.pare[ieT0, ipcruise1, 2] ≈ expected[1]
                @test ac.pare[iep0, ipcruise1, 2] ≈ expected[2]
                @test ac.pare[ierho0, ipcruise1, 2] ≈ expected[3]
                @test ac.pare[ieu0, ipcruise1, 2] ≈ 0.78 * expected[4]
            end
        end
    finally
        WorkflowPaths.configure_case!(latitude="15N", scenario="mean", atmos_path=profile_path)
    end
end

@testset "Missing prerequisites and isolated results" begin
    requested = [:hybrid, :hybrid_no_interior,
        :hybrid_reduced_radius_composite_no_interior, :wing_optimized]
    expected = [:hybrid_reduced_radius_no_interior,
        :hybrid_reduced_radius_composite_no_interior, :wing_optimized]
    try
        mktempdir() do results_dir
            WorkflowPaths.configure_case!(latitude="15N", scenario="mean",
                atmos_path=profile_path, results_dir=results_dir)
            @test WorkflowPaths.result_root() == abspath(results_dir)
            @test WorkflowPaths.build_dependencies(requested) == expected
            for model in WorkflowPaths.ISA_MODELS
                path = WorkflowPaths.require_model(model)
                source = WorkflowPaths.model_path(model; isa=true)
                @test dirname(path) == joinpath(results_dir, "models")
                @test read(path) == read(source)
            end
            @test isempty(WorkflowPaths.build_dependencies(collect(WorkflowPaths.ISA_MODELS)))
            @test WorkflowPaths.build_dependencies([WorkflowPaths.ISA_MODELS..., requested...]) == expected
            write(WorkflowPaths.model_path(:hybrid), "outdated test copy")
            WorkflowPaths.copy_isa_baselines!()
            @test read(WorkflowPaths.model_path(:hybrid)) ==
                read(WorkflowPaths.model_path(:hybrid; isa=true))
            # Only file presence is needed to test dependency selection.
            touch(WorkflowPaths.model_path(:hybrid_reduced_radius_no_interior))
            @test WorkflowPaths.build_dependencies(requested) ==
                [:hybrid_reduced_radius_composite_no_interior, :wing_optimized]
        end
    finally
        WorkflowPaths.configure_case!(latitude="15N", scenario="mean", atmos_path=profile_path)
    end
end

@testset "Configured wing altitude bounds" begin
    ac = TASOPT.quickload_aircraft(WorkflowPaths.require_model(:e175))
    lower = copy(WingOptimizer.LOWER_BOUNDS)
    upper = copy(WingOptimizer.UPPER_BOUNDS)
    lower[5], upper[5] = 40_000.0, 45_000.0
    original_altitude = ac.para[iaalt, ipcruise1, 1]
    initial = WingOptimizer.initial_design(ac, upper; lower_bounds=lower)
    @test lower[5] <= initial[5] <= upper[5]
    @test initial[5] ≈ 43_000.0
    @test ac.para[iaalt, ipcruise1, 1] == original_altitude
    restored = WingOptimizer.design_from_model(ac, ac, upper; lower_bounds=lower)
    @test lower[5] <= restored[5] <= upper[5]
end

@testset "Radius ceiling search stays within its limit" begin
    for reference_ft in (35_000.0, 45_000.0)
        variant = CeilingBoundsFixture(Float64[])
        settings = RadiusTrade.Settings(payload_reference_altitude_ft=reference_ft,
            ceiling_initial_upper_ft=70_000.0, ceiling_search_limit_ft=45_000.0)
        result = RadiusTrade.find_service_ceiling(variant, 0.0, settings)
        @test result.altitude_ft == 45_000.0
        @test all(altitude -> altitude <= 45_000.0, variant.queried_altitudes_ft)
    end
end

if "--mission-smoke" in ARGS
    @testset "One 15N sizing and mission smoke check" begin
        # Existing ISA geometry is an in-memory test fixture, not a CSV result.
        source = joinpath(WorkflowPaths.result_root(; isa=true), "models",
            WorkflowPaths.model_spec(:hybrid_composite_no_interior).file)
        ac = TASOPT.quickload_aircraft(source)
        WingOptimizer.install_fixed_cfm56!(ac)
        original_engine = deepcopy(ac)
        sizing = WingOptimizer.size_candidate!(ac; iter=35)
        @test sizing.exception === nothing
        @test isempty(sizing.failed_engine_points)
        for index in (igdfan, igdlcomp, igdhcomp, igA5, igA7, igWeng, igWebare,
                igWnace, CFM56Installation.HARDWARE_PARAMETERS...)
            if !isapprox(ac.parg[index], original_engine.parg[index]; rtol=1.0e-7, atol=1.0e-6)
                println("Engine geometry/weight changed at parg[$index]: ",
                    original_engine.parg[index], " -> ", ac.parg[index])
            end
        end
        for index in (WingOptimizer.FIXED_ENGINE_MAP..., (ieepsc1:ieepsc1+ncrowx-1)...)
            if ac.pare[index, ipstatic, 1] != original_engine.pare[index, ipstatic, 1]
                println("Engine map changed at pare[$index]: ",
                    original_engine.pare[index, ipstatic, 1], " -> ", ac.pare[index, ipstatic, 1])
            end
        end
        @test WingOptimizer.fixed_cfm56_intact(ac, original_engine)
        @test isfinite(ac.parg[igWMTO]) && ac.parg[igWMTO] > 0.0
        @test ac.pare[ieT0, ipcruise1, 1] ≈
            TASOPT.atmos(ac.para[iaalt, ipcruise1, 1] / 1000.0, profile)[1]

        PayloadMachSweep.configure_mission!(ac, 4_000.0, 0.78, 35_000.0, 600.0)
        TASOPT.fly_mission!(ac, 2; itermax=35, initializes_engine=false,
            opt_prescribed_cruise_parameter="altitude", atmos_path=profile_path)
        @test all(isfinite, ac.pare[:, :, 2])
        @test isfinite(ac.parm[imWfuel, 2]) && ac.parm[imWfuel, 2] > 0.0
        @test all(iszero, ac.pare[ieConvFail, :, 2])
        for ip in (ipstatic, ipclimbn, ipcruise1, ipcruisen, ipdescentn)
            expected = TASOPT.atmos(ac.para[iaalt, ip, 2] / 1000.0, profile)
            @test ac.pare[ieT0, ip, 2] ≈ expected[1]
            @test ac.pare[iep0, ip, 2] ≈ expected[2]
            @test ac.pare[ierho0, ip, 2] ≈ expected[3]
        end
    end
end
