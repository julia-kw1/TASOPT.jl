# Configure and run the SAD aircraft-sizing workflow.

import Pkg
project_file = normpath(joinpath(@__DIR__, "..", "Project.toml"))
Base.active_project() == project_file || Pkg.activate(dirname(project_file); io = devnull)
import TASOPT

BUILD_MODELS = Symbol[ # Listed models are rebuilt, except ISA copies in CSV cases.
    # :e175,
    # :b737,
    # :hybrid,
    # :hybrid_no_interior,
    # :hybrid_composite,
    # :hybrid_composite_no_interior,
    # :hybrid_reduced_radius_no_interior,
    # :hybrid_reduced_radius_composite_no_interior,
    # :wing_optimized,
    # :phase25,
    # :phase25_grob,
    # :phase3,
]

READABLE_MODELS = Symbol[
    # :phase3,
    # :wing_optimized,
    # :phase25,
    # :phase25_grob,
]

PAYLOAD_MACH_MODELS = Symbol[
    # :e175,
    # :hybrid,
    # :hybrid_no_interior,
    # :hybrid_composite,
    # :hybrid_composite_no_interior,
    # :hybrid_reduced_radius_no_interior,
    # :hybrid_reduced_radius_composite_no_interior,
    # :wing_optimized,
    # :phase25,
    # :phase25_grob,
    # :phase3,
]

STICKFIG_MODELS = Symbol[
    # :phase3,
    # :e175,
    # :hybrid,
    # :hybrid_no_interior,
    # :hybrid_composite,
    # :hybrid_composite_no_interior,
    # :hybrid_reduced_radius_no_interior,
    # :hybrid_reduced_radius_composite_no_interior,
    # :wing_optimized,
    # :phase25,
    # :phase25_grob,
    # :phase3,
]

PAYLOAD_RANGE_MODELS = Symbol[
    # :phase3,
    # :e175,
    # :b737,
    # :hybrid,
    # :hybrid_no_interior,
    # :hybrid_composite,
    # :hybrid_composite_no_interior,
    # :hybrid_reduced_radius_no_interior,
    # :hybrid_reduced_radius_composite_no_interior,
    # :wing_optimized,
]

SUMMARY_MODELS = Symbol[
    :e175,
    :hybrid,
    :hybrid_no_interior,
    :hybrid_composite,
    :hybrid_composite_no_interior,
    :hybrid_reduced_radius_no_interior,
    :hybrid_reduced_radius_composite_no_interior,
    :wing_optimized,
    :phase25,
    :phase25_grob,
    :phase3,
]

RUN_ENGINE_DECK = false
RUN_SUMMARY = true
RUN_STICKFIGURES = false

# One CSV is loaded per workflow. Reduced-radius, optimized, and Phase 2.5 builds use it.
# Payload/Mach uses the selected atmosphere for every model; payload/range uses ISA.
latitude = "15N"
scenario = "mean"
csv_path = "data/atmosphere/15N/tasopt_mean_atmosphere_15N.csv"
# latitude = "ISA"
# scenario = "mean"
# csv_path = ""


CONFIG = (
    composite_density_factor = 0.85,
    e175_maxeval = 605,
    b737_maxeval = 500,
    hybrid_mission_iterations = 100,
    phase25 = (
        maxeval = 1500,
        sizing_iterations = 80,
        dispersion_kg_s = 0.5,
        cruise_distance_factor = 1.5,
        engine_failure_penalty = 1.0e6,
    ),
    phase3 = (
        # input = joinpath(@__DIR__, "models", "phase3_input.toml"),
        input = :last_saved, # Last feasible Phase 3 quicksave for this atmosphere.
        minimum_altitude_ft = 65000.0,
        maximum_altitude_ft = 70000.0,
        maximum_height_ft = 25.0,
        minimum_roc_fpm = 500.0,
        minimum_static_margin = 0.02,
        payload_tolerance_lb = 25.0,
        maxeval = 5000,
        sizing_iterations = 80,
        dispersion_kg_s = 0.5,
        cruise_distance_factor = 1.5,
        engine_failure_penalty = 1.0e6,
        minimum_oei_gradient = 0.021,
        initial_wing_area_ft2 = nothing, # Preserve the working seed; set a number to try a different area.
        minimum_wing_height_ft = 9.5,
        prop_fuselage_clearance_ft = 1.8, # Minimum blade/fuselage lateral clearance; engine y is optimized.
        prop_hub_above_wing_ft = 0.5, # Fixed 6 in hub mount above the wing.
        engine_ahead_of_le_ft = 2.5, # Forward of the wing LE across the propeller disk.
        propeller_radius_ft = 9.0,
        prop_ground_clearance_ft = 2.0,
        minimum_gear_length_ft = 1.0,
        vtail_aft_allowance_ft = 0.0, # Root trailing edge cannot extend past the fuselage; tip is unrestricted.
        tofl_limit_ft = 5300.0,       # 600 ft margin within the 5900 ft runway.
        obstacle_height_ft = 35.0,
    ),
    wing_optimizer = (
        maxeval = 1500,
        tolerance = 1.0e-5,
        warm_start = true,
        population_size = 4,
        generations = 6,
        random_seed = 42,
        so2_dispersion = true,
        structural_payload_lb = 11_000.0,
        altitude_lower_ft = 41_000.0,
        altitude_upper_ft = 74_000.0,
    ),
    payload_mach = (
        payload_lb = collect(0.0:500.0:3000.0),
        mach = collect(0.40:0.025:0.50),
        dispersion_rate_kg_s = 0.5,
        fuel_reserve_fraction = 0.05,
        minimum_roc_fpm = 500.0,
        ps_altitude_ft = 35_000.0,
        altitude_lower_ft = 35_000.0,
        altitude_initial_upper_ft = 55_500.0,
        altitude_search_limit_ft = 74_000.0,
        altitude_tolerance_ft = 100.0,
        weight_tolerance_N = 10.0,
        mission_iterations = 75,
    ),
    payload_range = (
        altitude_ft = [35_000.0, 41_000.0],
        mach = [0.70],
        range_tolerance_nmi = 1.0,
        range_search_limit_nmi = 4_500.0,
        weight_tolerance_N = 5.0,
        fuel_target_tolerance_N = 250.0,
        enable_payload_recovery = true,
        payload_reduction_step_lb = 50.0,
        published_range_nmi = [0.0, 950.0, 1_980.0, 2_270.0],
        published_oew_plus_payload_lb = [69_887.0, 69_887.0, 61_955.0, 47_399.0],
        published_bow_lb = 48_758.0,
        published_oew_lb = 47_399.0,
    ),
    radius_trade = (
        # Two radii and one payload keep the debug trade small.
        radius_in = [41.0, 47.0],
        payload_lb = [10_000.0],
        design_so2_payload_lb = 10_000.0,
        baseline_radius_in = 59.0,
        cruise_mach = 0.78,
        range_nmi = 500.0,
        fuel_reserve_fraction = 0.05,
        payload_reference_altitude_ft = 35_000.0,
        payload_capacity_tolerance_lb = 500.0,
        reference_payload_lb = 2_000.0,
        mtow_closure_altitude_ft = 35_000.0,
        mtow_closure_tolerance_lb = 10.0,
        mtow_closure_max_iterations = 12,
        mtow_closure_relaxation = 1.0,
        mtow_closure_mission_iterations = 35,
        reference_payload_tolerance_lb = 250.0,
        service_ceiling_roc_fpm = 500.0,
        ceiling_lower_ft = 35_000.0,
        ceiling_initial_upper_ft = 42_500.0,
        ceiling_search_limit_ft = 45_000.0,
        ceiling_tolerance_ft = 500.0,
        mission_iterations = 75,
        tank = (
            temperature_K = 303.15,
            liquid_density_kg_m3 = 1_350.20,
            ullage_fraction = 0.04,
            minimum_aspect_ratio = 4.0,
            pressure_margin_Pa = 5.0e5,
            material_allowable_stress_Pa = 500.0e6 / 1.6,
            weld_efficiency = 1.0,
            material_density_kg_m3 = 3_000.0,
            radial_clearance_m = 0.1000,
        ),
    ),
    engine_deck = (
        altitude_step_ft = 5_000.0,
        mach_step = 0.10,
        throttle_step = 0.05,
    ),
)

const CODE_DIR = joinpath(@__DIR__, "sizing code")
const PLOTTING_DIR = joinpath(@__DIR__, "plotting code")
include(joinpath(CODE_DIR, "workflow_paths.jl"))
include(joinpath(CODE_DIR, "so2_payload.jl"))
include(joinpath(CODE_DIR, "optimization_common.jl"))
include(joinpath(CODE_DIR, "e175_sizing.jl"))
include(joinpath(CODE_DIR, "b737_sizing.jl"))
include(joinpath(CODE_DIR, "airframe_changes.jl"))
include(joinpath(CODE_DIR, "cfm56_installation.jl"))
include(joinpath(CODE_DIR, "grob_installation.jl"))
include(joinpath(CODE_DIR, "phase25_opt.jl"))
include(joinpath(CODE_DIR, "phase3_opt.jl"))
include(joinpath(CODE_DIR, "export_readable.jl"))
include(joinpath(CODE_DIR, "payload_mach_sweep.jl"))
include(joinpath(CODE_DIR, "payload_range.jl"))
include(joinpath(CODE_DIR, "wing_optimizer.jl"))
include(joinpath(CODE_DIR, "radius_trade.jl"))
include(joinpath(CODE_DIR, "engine_deck.jl"))
include(joinpath(PLOTTING_DIR, "export_summary.jl"))
include(joinpath(PLOTTING_DIR, "stickfig_data.jl"))

function run_selected_workflow()
    build_models = WorkflowPaths.build_dependencies(BUILD_MODELS)
    println("Models to rebuild, including missing prerequisites: $build_models")
    tank = SO2Payload.TankSpec(; CONFIG.radius_trade.tank...)

    :e175 in build_models && E175Sizing.run(maxeval = CONFIG.e175_maxeval)
    :b737 in build_models && B737Sizing.run(maxeval = CONFIG.b737_maxeval)

    recipes = (
        (name = :hybrid, composite = false, no_interior = false),
        (name = :hybrid_no_interior, composite = false, no_interior = true),
        (name = :hybrid_composite, composite = true, no_interior = false),
        (name = :hybrid_composite_no_interior, composite = true, no_interior = true),
    )
    for recipe in recipes
        recipe.name in build_models || continue
        CFM56Installation.run(
            recipe.name;
            composite = recipe.composite,
            no_interior = recipe.no_interior,
            density_factor = CONFIG.composite_density_factor,
            itermax = CONFIG.hybrid_mission_iterations,
        )
    end

    reduced_radius_models = (
        :hybrid_reduced_radius_no_interior,
        :hybrid_reduced_radius_composite_no_interior,
    )
    if any(model -> model in build_models, reduced_radius_models)
        radius_settings = RadiusTrade.Settings(
            design_so2_payload_lb = CONFIG.radius_trade.design_so2_payload_lb,
            baseline_radius_in = CONFIG.radius_trade.baseline_radius_in,
            cruise_mach = CONFIG.radius_trade.cruise_mach,
            range_nmi = CONFIG.radius_trade.range_nmi,
            fuel_reserve_fraction = CONFIG.radius_trade.fuel_reserve_fraction,
            payload_reference_altitude_ft = CONFIG.radius_trade.payload_reference_altitude_ft,
            payload_capacity_tolerance_lb = CONFIG.radius_trade.payload_capacity_tolerance_lb,
            reference_payload_lb = CONFIG.radius_trade.reference_payload_lb,
            mtow_closure_altitude_ft = CONFIG.radius_trade.mtow_closure_altitude_ft,
            mtow_closure_tolerance_lb = CONFIG.radius_trade.mtow_closure_tolerance_lb,
            mtow_closure_max_iterations = CONFIG.radius_trade.mtow_closure_max_iterations,
            mtow_closure_relaxation = CONFIG.radius_trade.mtow_closure_relaxation,
            mtow_closure_mission_iterations = CONFIG.radius_trade.mtow_closure_mission_iterations,
            reference_payload_tolerance_lb = CONFIG.radius_trade.reference_payload_tolerance_lb,
            service_ceiling_roc_fpm = CONFIG.radius_trade.service_ceiling_roc_fpm,
            ceiling_lower_ft = CONFIG.radius_trade.ceiling_lower_ft,
            ceiling_initial_upper_ft = CONFIG.radius_trade.ceiling_initial_upper_ft,
            ceiling_search_limit_ft = CONFIG.radius_trade.ceiling_search_limit_ft,
            ceiling_tolerance_ft = CONFIG.radius_trade.ceiling_tolerance_ft,
            mission_iterations = CONFIG.radius_trade.mission_iterations,
            tank = tank,
        )
        if :hybrid_reduced_radius_no_interior in build_models
            RadiusTrade.run(
                radius_values_in = CONFIG.radius_trade.radius_in,
                payload_values_lb = CONFIG.radius_trade.payload_lb,
                settings = radius_settings,
            )
        end
        if :hybrid_reduced_radius_composite_no_interior in build_models
            RadiusTrade.build_at_selected_radius(
                :hybrid_composite_no_interior,
                :hybrid_reduced_radius_composite_no_interior;
                settings = radius_settings,
            )
        end
    end

    wing_optimized_model = nothing
    stickfig_models = copy(STICKFIG_MODELS)
    payload_mach_models = copy(PAYLOAD_MACH_MODELS)
    payload_range_models = copy(PAYLOAD_RANGE_MODELS)
    summary_models = copy(SUMMARY_MODELS)
    if :wing_optimized in build_models
        try
            wing_optimized_model = WingOptimizer.run_workflow(
                maxeval = CONFIG.wing_optimizer.maxeval,
                tolerance = CONFIG.wing_optimizer.tolerance,
                warm_start = CONFIG.wing_optimizer.warm_start,
                population_size = CONFIG.wing_optimizer.population_size,
                generations = CONFIG.wing_optimizer.generations,
                random_seed = CONFIG.wing_optimizer.random_seed,
                structural_payload_lb = CONFIG.wing_optimizer.structural_payload_lb,
                altitude_lower_ft = CONFIG.wing_optimizer.altitude_lower_ft,
                altitude_upper_ft = CONFIG.wing_optimizer.altitude_upper_ft,
                dispersion = CONFIG.wing_optimizer.so2_dispersion ?
                    (; tank, rate_kg_s = CONFIG.payload_mach.dispersion_rate_kg_s) : nothing,
            )
        catch err
            println("Wing optimization stopped: $(sprint(showerror, err))")
        end
        if wing_optimized_model === nothing
            println("Skipping wing-optimized outputs because no feasible model was saved.")
            for models in (stickfig_models, payload_mach_models,
                           payload_range_models, summary_models)
                filter!(model -> model != :wing_optimized, models)
            end
        end
    end

    phase25_model = :phase25 in build_models ? Phase25Optimizer.run(; CONFIG.phase25...) : nothing
    if :phase25_grob in build_models
        if :phase25 in build_models && phase25_model === nothing
            println("Skipping CSV engine installation: no feasible Phase 2.5 model was saved.")
        else
            GrobInstallation.run(; cruise_distance_factor=CONFIG.phase25.cruise_distance_factor,
                dispersion_kg_s=CONFIG.phase25.dispersion_kg_s, iterations=CONFIG.phase25.sizing_iterations)
        end
    end
    if :phase3 in build_models
        phase3_model = Phase3Optimizer.run(; CONFIG.phase3...)
        if phase3_model === nothing
            for models in (stickfig_models,payload_mach_models,payload_range_models,summary_models)
                filter!(model -> model != :phase3, models)
            end
        end
    end
    for model in READABLE_MODELS
        ReadableModels.run(model)
    end

    if RUN_STICKFIGURES
        for model in stickfig_models
            StickfigData.run(model)
        end
    end

    payload_values_lb = copy(CONFIG.payload_mach.payload_lb)
    mach_values = copy(CONFIG.payload_mach.mach)
    payload_mach_settings = PayloadMachSweep.Settings(
        payload_min_lb = minimum(payload_values_lb),
        payload_max_lb = maximum(payload_values_lb),
        mach_min = minimum(mach_values),
        mach_max = maximum(mach_values),
        dispersion_rate_kg_s = CONFIG.payload_mach.dispersion_rate_kg_s,
        fuel_reserve_fraction = CONFIG.payload_mach.fuel_reserve_fraction,
        minimum_roc_fpm = CONFIG.payload_mach.minimum_roc_fpm,
        ps_altitude_ft = CONFIG.payload_mach.ps_altitude_ft,
        altitude_lower_ft = CONFIG.payload_mach.altitude_lower_ft,
        altitude_initial_upper_ft = CONFIG.payload_mach.altitude_initial_upper_ft,
        altitude_search_limit_ft = CONFIG.payload_mach.altitude_search_limit_ft,
        altitude_tolerance_ft = CONFIG.payload_mach.altitude_tolerance_ft,
        weight_tolerance_N = CONFIG.payload_mach.weight_tolerance_N,
        mission_itermax = CONFIG.payload_mach.mission_iterations,
        tank = tank,
    )
    PayloadMachSweep.run_all(
        payload_mach_models;
        payload_values_lb = payload_values_lb,
        mach_values = mach_values,
        settings = payload_mach_settings,
    )

    payload_range_settings = PayloadRangeStudy.StudySettings(
        altitude_ft = copy(CONFIG.payload_range.altitude_ft),
        mach = copy(CONFIG.payload_range.mach),
        range_tolerance_nmi = CONFIG.payload_range.range_tolerance_nmi,
        range_search_limit_nmi = CONFIG.payload_range.range_search_limit_nmi,
        weight_tolerance_N = CONFIG.payload_range.weight_tolerance_N,
        fuel_target_tolerance_N = CONFIG.payload_range.fuel_target_tolerance_N,
        enable_payload_recovery = CONFIG.payload_range.enable_payload_recovery,
        payload_reduction_step_lb = CONFIG.payload_range.payload_reduction_step_lb,
        pub_ranges_nmi = copy(CONFIG.payload_range.published_range_nmi),
        pub_oew_plus_payload_lb = copy(CONFIG.payload_range.published_oew_plus_payload_lb),
        pub_bow_lb = CONFIG.payload_range.published_bow_lb,
        pub_oew_lb = CONFIG.payload_range.published_oew_lb,
    )
    for model in payload_range_models
        PayloadRangeStudy.run(model; study = payload_range_settings)
    end

    if RUN_ENGINE_DECK
        GenerateE175CFM56EngineDeck.generate_deck(
            GenerateE175CFM56EngineDeck.deck_output_path();
            altitude_step_ft = CONFIG.engine_deck.altitude_step_ft,
            mach_step = CONFIG.engine_deck.mach_step,
            throttle_step = CONFIG.engine_deck.throttle_step,
        )
    end

    for model in copy(summary_models)
        if !isfile(WorkflowPaths.model_path(model))
            println("Skipping summary for $model: no model was built for this case.")
            filter!(!=(model), summary_models)
        end
    end
    RUN_SUMMARY && !isempty(summary_models) && ExportSummary.run(
        summary_models;
        composite_density_factor = CONFIG.composite_density_factor,
        tank = tank,
    )
    return nothing
end

function main(; results_dir=nothing)
    atmos_path = latitude == "ISA" ? nothing :
        normpath(joinpath(@__DIR__, "..", csv_path))
    WorkflowPaths.configure_case!(; latitude, scenario, atmos_path, results_dir)
    WorkflowPaths.ensure_directories()
    if :wing_optimized in BUILD_MODELS
        WorkflowPaths.check_altitude_range(0.0, CONFIG.wing_optimizer.altitude_upper_ft * TASOPT.ft_to_m)
    end
    log_file = joinpath(WorkflowPaths.result_root(), "logs", "workflow.log")
    println("SAD results: $(WorkflowPaths.result_root())")
    println("Workflow log: $log_file")
    terminal = stdout
    open(log_file, "w") do io
        output = Pipe()
        Base.link_pipe!(output;
            reader_supports_async=true, writer_supports_async=true)

        copier = @async begin
            while !eof(output.out)
                data = readavailable(output.out)
                write(terminal, data)
                write(io, data)
                flush(terminal)
                flush(io)
            end
        end

        try
            redirect_stdout(output) do
                redirect_stderr(output) do
                    println("Atmosphere: $latitude, $scenario")
                    println("CSV: $atmos_path")
                    println("Configuration: $CONFIG")
                    try
                        run_selected_workflow()
                    catch err
                        showerror(stderr, err, catch_backtrace())
                        println(stderr)
                        rethrow()
                    end
                end
            end
        finally
            close(output.in)
            try
                wait(copier)
            finally
                close(output.out)
            end
        end
    end
    println("Finished SAD sizing. Results: $(WorkflowPaths.result_root())")
    return nothing
end

if abspath(PROGRAM_FILE) == (@__FILE__) || isinteractive()
    main()
end
