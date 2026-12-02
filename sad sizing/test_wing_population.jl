using Test
using Random
using SHA
using TASOPT

for file in ("workflow_paths.jl", "so2_payload.jl", "optimization_common.jl",
        "airframe_changes.jl", "cfm56_installation.jl", "wing_optimizer.jl")
    include(joinpath(@__DIR__, "sizing code", file))
end

@testset "Wing population selection and mutation" begin
    lower, upper = WingOptimizer.LOWER_BOUNDS, WingOptimizer.UPPER_BOUNDS
    seed = (lower + upper) / 2
    original = copy(seed)
    population = WingOptimizer.make_population([seed], 4, Xoshiro(42), 2.0, lower, upper)
    @test population == WingOptimizer.make_population([seed], 4, Xoshiro(42), 2.0, lower, upper)
    @test seed == original
    @test length(unique(Tuple.(population))) == 4
    @test all(x -> all(lower .<= x .<= upper), population)
    fixed_indices = setdiff(eachindex(seed), WingOptimizer.MUTATION_VARIABLES)
    @test all(x -> x[fixed_indices] == seed[fixed_indices], population)
    next_generation = WingOptimizer.make_population(population[1:2], 2,
        Xoshiro(42), 1.0, lower, upper)
    @test first(next_generation) == seed
    @test all(x -> next_generation[2] != x, population[1:2])

    elites = WingOptimizer.SearchPoint[]
    feasible = fill(-1.0, 7)
    infeasible = copy(feasible)
    infeasible[1] = 0.1
    high = copy(seed)
    high[5] += 2000.0
    high[3] += WingOptimizer.INITIAL_STEP[3]
    WingOptimizer.retain_elites!(elites, high, infeasible)
    WingOptimizer.retain_elites!(elites, seed, feasible)
    @test first(elites).design == seed
    @test first(elites).violation == 0.0
    nearby = copy(seed)
    nearby[5] += 100.0
    WingOptimizer.retain_elites!(elites, nearby, feasible)
    @test first(elites).design == nearby
    @test length(elites) == 2
    @test all(point -> point.design != seed, elites)
end

# An optional small mission run writes only to a separate debug case directory.
if !isempty(ARGS)
    budget = parse(Int, only(ARGS))
    source = joinpath(@__DIR__, "results", "15N", "mean")
    destination = joinpath(source, "debug", "two_mission_$budget")
    profile_path = normpath(joinpath(@__DIR__, "..", "data", "atmosphere", "15N",
        "tasopt_mean_atmosphere_15N.csv"))
    WorkflowPaths.configure_case!(; latitude="15N", scenario="mean", atmos_path=profile_path,
        results_dir=destination)
    mkpath(joinpath(destination, "models"))
    for model in (WingOptimizer.BASELINE_MODEL, :wing_optimized)
        filename = WorkflowPaths.model_spec(model).file
        cp(joinpath(source, "models", filename), joinpath(destination, "models", filename); force=true)
    end
    checkpoint_path = joinpath(source, "models", WorkflowPaths.model_spec(:wing_optimized).file)
    checkpoint_hash = open(sha256, checkpoint_path)
    profile = WorkflowPaths.atmos_profile()
    dispersion = (tank=SO2Payload.TankSpec(), rate_kg_s=0.5)
    rating_lb = WingOptimizer.STRUCTURAL_PAYLOAD_LB
    baseline, _ = WingOptimizer.prepare_baseline(; structural_payload_lb=rating_lb)
    seed = WingOptimizer.initial_design(baseline)
    seed[1], seed[22] = 0.76, 0.72
    seed[18:19], seed[23:24] = [0.1, 0.2], [0.3, 0.4]
    WingOptimizer.apply_design!(baseline, seed)
    @testset "Independent mission configuration" begin
        @test size(baseline.parm, 2) >= 2
        @test baseline.parm[WingOptimizer.imWpay, 1] / TASOPT.lbf_to_N ≈ rating_lb
        @test baseline.parm[WingOptimizer.imRange, 1] / TASOPT.nmi_to_m ≈ 950.0
        @test baseline.para[WingOptimizer.iaalt, WingOptimizer.ipcruise1, 1] / TASOPT.ft_to_m ≈ 35000.0
        @test baseline.para[WingOptimizer.iaMach, WingOptimizer.ipcruise1, 1] ≈ seed[22]
        @test baseline.parg[WingOptimizer.igfTt4CL1] ≈ seed[23]
        @test baseline.parg[WingOptimizer.igfTt4CLn] ≈ seed[24]
    end
    output = WingOptimizer.run_workflow(; maxeval=budget, population_size=2,
        generations=2, random_seed=42, warm_start=true,
        structural_payload_lb=rating_lb, altitude_lower_ft=40_000.0,
        altitude_upper_ft=55_000.0, dispersion)
    @testset "Population mission check ($budget evaluations)" begin
        @test WorkflowPaths.atmos_profile() === profile
        @test open(sha256, checkpoint_path) == checkpoint_hash
        @test output !== nothing
        if output !== nothing
            baseline, _ = WingOptimizer.prepare_baseline(; structural_payload_lb=rating_lb)
            @test WingOptimizer.fixed_cfm56_intact(output, baseline)
            @test isfile(WorkflowPaths.model_path(:wing_optimized))
            @test output.parm[WingOptimizer.imWpay, 1] / TASOPT.lbf_to_N ≈ rating_lb
            @test output.parm[WingOptimizer.imRange, 1] / TASOPT.nmi_to_m ≈ 950.0
            @test output.para[WingOptimizer.iaalt, WingOptimizer.ipcruise1, 1] / TASOPT.ft_to_m ≈ 35000.0
            @test output.parm[WingOptimizer.imWpay, 2] < output.parm[WingOptimizer.imWpay, 1]
            @test all(output.parm[WingOptimizer.imWTO, 1:2] .<=
                output.parg[WingOptimizer.igWMTO] * (1 + WingOptimizer.MTOW_REPLAY_TOLERANCE))
            duration = output.para[WingOptimizer.iatime, WingOptimizer.ipcruisen, 2] -
                output.para[WingOptimizer.iatime, WingOptimizer.ipcruise1, 2]
            released_lb = duration * dispersion.rate_kg_s / SO2Payload.LB_TO_KG
            @test WingOptimizer.MINIMUM_MISSION_PAYLOAD_LB <= released_lb <= rating_lb
            start_weight = output.para[WingOptimizer.iafracW, WingOptimizer.ipcruise1, 2] * output.parg[WingOptimizer.igWMTO]
            end_weight = output.para[WingOptimizer.iafracW, WingOptimizer.ipcruisen, 2] * output.parg[WingOptimizer.igWMTO]
            fuel_flow = sum(output.pare[WingOptimizer.iemfuel, [WingOptimizer.ipcruise1, WingOptimizer.ipcruisen], 2]) / 2
            @test start_weight - end_weight ≈ fuel_flow * TASOPT.gee * duration +
                released_lb * TASOPT.lbf_to_N
            restored = WingOptimizer.design_from_model(baseline, output; dispersion)
            @test restored[WingOptimizer.MISSION_PAYLOAD_INDEX] ≈ released_lb
            @test restored[22] ≈ output.para[WingOptimizer.iaMach, WingOptimizer.ipcruise1, 1]
            @test all(isapprox.(restored[18:19], collect(TASOPT.climb_temperature_fractions(output, 2))))
            reference = deepcopy(output)
            reference.parm[:, 2] .= reference.parm[:, 1]
            reference.para[:, :, 2] .= reference.para[:, :, 1]
            reference.pare[:, :, 2] .= reference.pare[:, :, 1]
            redirect_stdout(devnull) do
                TASOPT.fly_mission!(reference, 2; atmos_profile=profile,
                    itermax=WingOptimizer.SIZING_ITERATIONS, initializes_engine=false,
                    require_convergence=true)
            end
            @test reference.parm[WingOptimizer.imWTO, 2] <= reference.parg[WingOptimizer.igWMTO] *
                (1 + WingOptimizer.MTOW_REPLAY_TOLERANCE)
            @test reference.parm[WingOptimizer.imWfuel, 2] <= reference.parg[WingOptimizer.igWfmax] *
                reference.parg[WingOptimizer.igrWfmax]
            @test all(iszero, reference.pare[WingOptimizer.ieConvFail, :, 2])
        end
    end
end
