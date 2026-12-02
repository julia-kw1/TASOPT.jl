module WingOptimizer

using TASOPT
using NLopt
using Logging
using Random

using ..CFM56Installation
using ..OptimizationCommon
using ..SO2Payload
using ..WorkflowPaths

include(TASOPT.__TASOPTindices__)

# x = [
#     mach,
#     AR,
#     Sref,
#     sweep,
#     altitude_ft,
#     wing_box_x_m,
#     horizontal_tail_area_m2,
#     inboard_taper,
#     outboard_taper,
#     root_thickness_to_chord,
#     spanbreak_thickness_to_chord,
#     spanbreak_section_lift_ratio,
#     tip_section_lift_ratio,
#     vertical_tail_area_ratio,
#     vertical_tail_aspect_ratio_ratio,
#     horizontal_tail_x_offset_m,
#     vertical_tail_x_offset_m,
#     bottom_of_climb_power_mix,
#     top_of_climb_power_mix,
#     horizontal_tail_aspect_ratio_ratio,
#     mission_payload_lb,
#     structural_mission_mach,
#     structural_bottom_of_climb_power_mix,
#     structural_top_of_climb_power_mix,
#     ]

STRUCTURAL_PAYLOAD_LB = 22_487.0
STRUCTURAL_MISSION_RANGE_NMI = 300.0
STRUCTURAL_MISSION_ALTITUDE_FT = 41_000.0
INITIAL_MISSION_PAYLOAD_LB = 6_000.0
MINIMUM_MISSION_PAYLOAD_LB = 2_000.0
PAYLOAD_BONUS_CAP_LB = 7_000.0
# Set to 0 to hold INITIAL_MISSION_PAYLOAD_LB fixed and optimize altitude alone.
PAYLOAD_SCORE_WEIGHT = 0.30
MISSION_PAYLOAD_INDEX = 21

LOWER_BOUNDS = [0.65, 7.5, 55.0, 10.0, 45_000.0, 11.0, 8.0, 0.35, 0.10, 0.08, 0.07, 0.8, 0.4, 0.5, 0.5, -1.5, -1.5, 0.0, 0.0, 0.5, MINIMUM_MISSION_PAYLOAD_LB, 0.65, 0.0, 0.0]
UPPER_BOUNDS = [0.89, 18.0, 175.0, 45.0, 70_000.0, 17.0, 60.0, 1.0, 0.65, 0.17, 0.15, 1.6, 1.4, 2.0, 2.0, 1.5, 1.5, 1.0, 1.0, 2.0, STRUCTURAL_PAYLOAD_LB, 0.89, 1.0, 1.0]
INITIAL_STEP = [0.01, 0.5, 2.0, 1.0, 500.0, 0.3, 3.0, 0.05, 0.05, 0.01, 0.01, 0.1, 0.1, 0.1, 0.1, 0.3, 0.3, 0.1, 0.1, 0.1, 500.0, 0.01, 0.1, 0.1]
CORE_VARIABLES = [1, 2, 3, 5, 6, 7, 14, 18, 19, 20, MISSION_PAYLOAD_INDEX, 22, 23, 24]
const MUTATION_VARIABLES = [2, 3, 4, 6, 7, 8, 9, 10, 11, 14, 15, 16, 17, 20]

struct SearchPoint
    design::Vector{Float64}
    score::Float64
    violation::Float64
end

function retain_elites!(elites, design, constraints)
    point = SearchPoint(copy(design), design_score(design), sum(max.(constraints, 0.0)))
    candidates = sort([elites; point]; by = p -> (p.violation > 0.0, p.violation, -p.score))
    empty!(elites)
    for candidate in candidates
        # Keep different designs, rather than several nearby steps from one local search.
        all(p -> maximum(abs.((candidate.design[MUTATION_VARIABLES] -
            p.design[MUTATION_VARIABLES]) ./ INITIAL_STEP[MUTATION_VARIABLES])) >= 0.5,
            elites) || continue
        push!(elites, candidate)
        length(elites) == 2 && break
    end
    return elites
end

function make_population(parents, count, rng, scale, lower_bounds, upper_bounds)
    retained = min(length(parents), max(1, div(count, 2)))
    population = [copy(x) for x in parents[1:retained]]
    while length(population) < count
        parent = parents[mod1(length(population), length(parents))]
        child = copy(parent)
        indices = shuffle(rng, MUTATION_VARIABLES)[1:4]
        for i in indices
            child[i] = clamp(parent[i] + scale * INITIAL_STEP[i] * randn(rng),
                lower_bounds[i], upper_bounds[i])
        end
        push!(population, child)
    end
    return population
end

BASELINE_MODEL = :hybrid_reduced_radius_composite_no_interior
INITIAL_CL_LIMIT = 0.80
DESIGN_MISSION_RANGE_NMI = 750.0
MINIMUM_ROC_FPM = 500.0
MINIMUM_AFT_STATIC_MARGIN = 0.05
SIZING_ITERATIONS = 100
MTOW_REPLAY_TOLERANCE = 1.0e-3

const FIXED_ENGINE_MAP = (
    ieA2, ieA25, ieA5, ieA7,
    ieNbfD, ieNblcD, ieNbhcD, ieNbhtD, ieNbltD,
    iembfD, iemblcD, iembhcD, iembhtD, iembltD,
    iepifD, iepilcD, iepihcD, iepihtD, iepiltD,
    ieTt4,
)

struct FixedInstalledCFM56Map end

function (calculator::FixedInstalledCFM56Map)(
    ac,
    case::String,
    imission::Int64,
    ip::Int64,
    initializes_engine::Bool,
    iterw::Int64 = 0,
)
    # The installed engine's map and turbine cooling must not be resized.
    fixed_case = case == "design" || case == "cooling_sizing" ? "off_design" : case
    TASOPT.engine.tfwrap!(ac, fixed_case, imission, ip, initializes_engine, iterw)
    return nothing
end

function install_fixed_cfm56!(ac)
    old_model = ac.engine.model
    installed = (
        engine_weight = ac.parg[igWeng],
        bare_engine_weight = ac.parg[igWebare],
        nacelle_weight = ac.parg[igWnace],
        nacelle_area_fraction = ac.parg[igfSnace],
        nacelle_length = ac.parg[iglnace],
    )
    fixed_weight! = function (trial)
        trial.parg[igWeng] = installed.engine_weight
        trial.parg[igWebare] = installed.bare_engine_weight
        trial.parg[igWnace] = installed.nacelle_weight
        trial.parg[igfSnace] = installed.nacelle_area_fraction
        trial.parg[iglnace] = installed.nacelle_length
        return nothing
    end
    ac.engine = TASOPT.engine.Engine(
        TASOPT.engine.TurbofanModel(
            old_model.model_name,
            FixedInstalledCFM56Map(),
            old_model.weight_model_name,
            fixed_weight!,
            old_model.has_BLI_cores,
        ),
        ac.engine.data,
        ac.engine.heat_exchangers,
    )
    return ac
end

function prepare_baseline(; structural_payload_lb=STRUCTURAL_PAYLOAD_LB)
    ac = TASOPT.quickload_aircraft(WorkflowPaths.require_model(BASELINE_MODEL))
    target_fan_diameter_m = CFM56Installation.CFM56.fan_diameter_in * in_to_m
    if !isapprox(ac.parg[igdfan], target_fan_diameter_m; rtol = 1.0e-3)
        donor = TASOPT.quickload_aircraft(WorkflowPaths.require_model(:b737))
        CFM56Installation.install_donor_map!(ac, donor)
        CFM56Installation.calibrate_rated_turbine_temperature!(ac)
    end

    ac.parg[igWpaymax] = structural_payload_lb * lbf_to_N
    ac.parm[imWpay, 1] = ac.parg[igWpaymax]
    ac.parm[imRange, 1] = STRUCTURAL_MISSION_RANGE_NMI * nmi_to_m
    ac.para[iaalt, ipclimbn:ipcruise1, 1] .= STRUCTURAL_MISSION_ALTITUDE_FT * ft_to_m
    ac.parg[igWpay] = ac.parm[imWpay, 1]
    ac.parg[igRange] = ac.parm[imRange, 1]
    ensure_ceiling_mission!(ac)
    installed_engine = deepcopy(ac.engine)
    install_fixed_cfm56!(ac)
    return ac, installed_engine
end

function ensure_ceiling_mission!(ac)
    size(ac.parm, 2) >= 2 && return ac
    ac.parm = cat(ac.parm[:, 1], ac.parm[:, 1], dims = 2)
    ac.para = cat(ac.para[:, :, 1], ac.para[:, :, 1], dims = 3)
    ac.pare = cat(ac.pare[:, :, 1], ac.pare[:, :, 1], dims = 3)
    for hx in ac.engine.heat_exchangers
        hx.HXgas_mission = cat(hx.HXgas_mission[:, 1], hx.HXgas_mission[:, 1], dims = 2)
    end
    return ac
end

function configure_ceiling_mission!(ac, x)
    ac.parm[imWpay, 2] = x[MISSION_PAYLOAD_INDEX] * lbf_to_N
    ac.parm[imRange, 2] = DESIGN_MISSION_RANGE_NMI * nmi_to_m
    ac.para[iaMach, ipclimbn:ipdescent1, 2] .= x[1]
    ac.para[iaalt, ipclimbn:ipcruise1, 2] .= x[5] * ft_to_m
    TASOPT.set_ambient_conditions!(ac, ipclimbn;
        atmos_profile = WorkflowPaths.atmos_profile(), im = 2)
    TASOPT.set_ambient_conditions!(ac, ipcruise1;
        atmos_profile = WorkflowPaths.atmos_profile(), im = 2)
    return ac
end

function set_wing_planform!(ac, area_m2, aspect_ratio, sweep_deg)
    wing = ac.wing
    wing.layout.S = area_m2
    wing.layout.AR = aspect_ratio
    wing.layout.sweep = sweep_deg
    wing.layout.span = sqrt(area_m2 * aspect_ratio)
    wing.layout.ηs = max(wing.layout.ηs, wing.layout.ηo)

    ηo = wing.layout.ηo
    ηs = wing.layout.ηs
    λs = wing.inboard.λ
    λt = wing.outboard.λ
    Kc = ηo + 0.5 * (1.0 + λs) * (ηs - ηo) +
        0.5 * (λs + λt) * (1.0 - ηs)
    wing.layout.root_chord = area_m2 / (Kc * wing.layout.span)
    wing.inboard.co = wing.layout.root_chord
    wing.outboard.co = wing.inboard.co * λs
    TASOPT.structures.calculate_centroid_offset!(wing; calc_cma = true)
    return ac
end

function set_design_cl!(ac)
    TASOPT.set_ambient_conditions!(ac, ipcruise1; atmos_profile = WorkflowPaths.atmos_profile())
    weight_N = ac.parg[igWMTO] * ac.para[iafracW, ipcruise1, 1]
    dynamic_pressure_Pa = 0.5 * ac.pare[ierho0, ipcruise1, 1] *
        ac.pare[ieu0, ipcruise1, 1]^2
    cruise_cl = weight_N / (dynamic_pressure_Pa * ac.wing.layout.S)
    ac.para[iaCL, ipclimb1+1:ipdescentn-1, 1] .= cruise_cl
    return cruise_cl
end

function size_candidate!(ac; iter = SIZING_ITERATIONS)
    warnings = IOBuffer()
    exception = nothing
    try
        set_design_cl!(ac)
        with_logger(SimpleLogger(warnings, Logging.Warn)) do
            TASOPT.size_aircraft!(
                ac; atmos_profile = WorkflowPaths.atmos_profile(),
                iter,
                initwgt = true,
                printiter = false,
                fixed_geometry = true,
                size_floor = false,
            )
        end
    catch err
        exception = err
    end
    weight_limit = occursin("Reached max iterations in weight sizing loop!",
        String(take!(warnings)))
    failed_engine_points = findall(!iszero, ac.pare[ieConvFail, :, 1])
    return (; weight_limit, failed_engine_points, exception)
end

function fixed_cfm56_intact(ac, base)
    all(i -> isapprox(ac.parg[i], base.parg[i]; rtol = 1.0e-7, atol = 1.0e-6),
        (igdfan, igdlcomp, igdhcomp, igA5, igA7, igWeng, igWebare, igWnace,
         CFM56Installation.HARDWARE_PARAMETERS...)) &&
        all(i -> ac.pare[i, ipstatic, 1] == base.pare[i, ipstatic, 1],
            FIXED_ENGINE_MAP) &&
        all(i -> ac.pare[i, ipstatic, 1] == base.pare[i, ipstatic, 1],
            ieepsc1:ieepsc1+ncrowx-1)
end

function apply_design!(ac, x)
    ac.para[iaMach, ipclimbn:ipdescent1, 1] .= x[22]
    ac.parg[igfTt4CL1] = x[23]
    ac.parg[igfTt4CLn] = x[24]
    ac.para[iarcls, ipclimb1+1:ipdescentn-1, :] .= x[12]
    ac.para[iarclt, ipclimb1+1:ipdescentn-1, :] .= x[13]
    ac.wing.inboard.λ = x[8]
    ac.wing.outboard.λ = x[9]
    ac.wing.inboard.cross_section.thickness_to_chord = x[10]
    ac.wing.outboard.cross_section.thickness_to_chord = x[11]
    set_wing_planform!(ac, x[3], x[2], x[4])
    ac.wing.layout.box_x = x[6]
    ac.parg[igdxeng2wbox] = x[6] - ac.parg[igxeng]
    TASOPT.structures.calculate_centroid_offset!(ac.wing; calc_cma = true)
    ac.htail.layout.S = x[7]
    ac.htail.layout.AR *= x[20]
    ac.htail.layout.span = sqrt(x[7] * ac.htail.layout.AR)
    ac.vtail.layout.S *= x[14]
    ac.vtail.layout.AR *= x[15]
    ac.vtail.layout.span = sqrt(ac.vtail.layout.S * ac.vtail.layout.AR / ac.vtail.ntails)
    ac.htail.layout.box_x += x[16]
    ac.vtail.layout.box_x += x[17]
    return ac
end

function initial_design(ac, upper_bounds=UPPER_BOUNDS; lower_bounds=LOWER_BOUNDS)
    trial = deepcopy(ac)
    # Seed the wing at a high-altitude cruise condition so sizing starts near a flyable design.
    initial_altitude_ft = lower_bounds[5] + 0.6 * (upper_bounds[5] - lower_bounds[5])
    trial.para[iaalt, ipcruise1, 1] = initial_altitude_ft * ft_to_m
    TASOPT.set_ambient_conditions!(trial, ipcruise1; atmos_profile = WorkflowPaths.atmos_profile())
    weight_N = trial.parg[igWMTO] * trial.para[iafracW, ipcruise1, 1]
    dynamic_pressure_Pa = 0.5 * trial.pare[ierho0, ipcruise1, 1] *
        trial.pare[ieu0, ipcruise1, 1]^2
    required_area_m2 = 1.08 * weight_N /
        (dynamic_pressure_Pa * INITIAL_CL_LIMIT)

    initial_area_m2 = clamp(required_area_m2, lower_bounds[3], upper_bounds[3])
    initial = [
        ac.para[iaMach, ipcruise1, 1],
        ac.wing.layout.AR * 1.2,
        initial_area_m2,
        ac.wing.layout.sweep,
        initial_altitude_ft,
        ac.wing.layout.box_x + 1.2,
        ac.htail.layout.S * 1.6,
        ac.wing.inboard.λ * 1.08,
        ac.wing.outboard.λ * 0.62,
        ac.wing.inboard.cross_section.thickness_to_chord,
        ac.wing.outboard.cross_section.thickness_to_chord,
        ac.para[iarcls, ipcruise1, 1],
        ac.para[iarclt, ipcruise1, 1],
        1.0,
        1.0,
        0.0,
        0.0,
        0.0,
        0.0,
        1.0,
        INITIAL_MISSION_PAYLOAD_LB,
        ac.para[iaMach, ipcruise1, 1],
        ac.parg[igfTt4CL1],
        ac.parg[igfTt4CLn],
    ]
    return OptimizationCommon.clamp_initial!(initial, lower_bounds, upper_bounds)
end

function design_from_model(base, saved, upper_bounds=UPPER_BOUNDS;
        lower_bounds=LOWER_BOUNDS, dispersion=nothing)
    ceiling_mission = min(size(saved.parm, 2), 2)
    payload_lb = saved.parm[imWpay, ceiling_mission] / lbf_to_N
    if dispersion !== nothing || ceiling_mission == 1
        # Recover the released payload from cruise weight loss and fuel flow.
        time_s = saved.para[iatime, ipcruisen, ceiling_mission] - saved.para[iatime, ipcruise1, ceiling_mission]
        weight_loss = saved.parg[igWMTO] *
            (saved.para[iafracW, ipcruise1, ceiling_mission] - saved.para[iafracW, ipcruisen, ceiling_mission])
        fuel_flow = 0.5 * (saved.pare[iemfuel, ipcruise1, ceiling_mission] + saved.pare[iemfuel, ipcruisen, ceiling_mission])
        released_lb = (weight_loss - fuel_flow * gee * time_s) / lbf_to_N
        MINIMUM_MISSION_PAYLOAD_LB <= released_lb <= payload_lb && (payload_lb = released_lb)
    end
    reference = ceiling_mission == 1 ? base : saved
    power = ceiling_mission == 1 ? (saved.parg[igfTt4CL1], saved.parg[igfTt4CLn]) :
        TASOPT.climb_temperature_fractions(saved, ceiling_mission)
    initial = [
        saved.para[iaMach, ipcruise1, ceiling_mission],
        saved.wing.layout.AR,
        saved.wing.layout.S,
        saved.wing.layout.sweep,
        saved.para[iaalt, ipcruise1, ceiling_mission] / ft_to_m,
        saved.wing.layout.box_x,
        saved.htail.layout.S,
        saved.wing.inboard.λ,
        saved.wing.outboard.λ,
        saved.wing.inboard.cross_section.thickness_to_chord,
        saved.wing.outboard.cross_section.thickness_to_chord,
        saved.para[iarcls, ipcruise1, 1],
        saved.para[iarclt, ipcruise1, 1],
        saved.vtail.layout.S / base.vtail.layout.S,
        saved.vtail.layout.AR / base.vtail.layout.AR,
        saved.htail.layout.box_x - base.htail.layout.box_x,
        saved.vtail.layout.box_x - base.vtail.layout.box_x,
        power...,
        saved.htail.layout.AR / base.htail.layout.AR,
        PAYLOAD_SCORE_WEIGHT == 0.0 ? INITIAL_MISSION_PAYLOAD_LB :
            payload_lb,
        reference.para[iaMach, ipcruise1, 1],
        reference.parg[igfTt4CL1],
        reference.parg[igfTt4CLn],
    ]
    return OptimizationCommon.clamp_initial!(initial, lower_bounds, upper_bounds)
end

function design_score(design)
    altitude_ft = design[5]
    PAYLOAD_SCORE_WEIGHT == 0.0 && return altitude_ft
    payload_fraction = clamp(
        (design[MISSION_PAYLOAD_INDEX] - MINIMUM_MISSION_PAYLOAD_LB) /
        (PAYLOAD_BONUS_CAP_LB - MINIMUM_MISSION_PAYLOAD_LB), 0.0, 1.0)
    return altitude_ft + PAYLOAD_SCORE_WEIGHT *
        (UPPER_BOUNDS[5] - LOWER_BOUNDS[5]) * payload_fraction
end

function evaluate_candidate(base, design; dispersion=nothing)
    trial = deepcopy(base)
    # The final constraint flags sizing validity; physical margins need valid outputs.
    constraints = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0]
    roc_fpm = NaN
    fuel_lb = NaN
    aft_static_margin = NaN
    stage = :exception
    reason = ""
    failed_engine_points = Int[]
    weight_limit = false
    active_mission = 1
    try
        apply_design!(trial, design)
        payload_release = tank = nothing
        if dispersion !== nothing
            payload_lb = design[MISSION_PAYLOAD_INDEX]
            usable_inner_diameter_m = max(0.0,
                2.0 * (trial.fuselage.layout.radius - trial.fuselage.skin.thickness))
            tank = SO2Payload.size_tank(payload_lb, dispersion.tank; usable_inner_diameter_m)
            payload_release = (weight_N = payload_lb * lbf_to_N,
                duration_s = payload_lb * SO2Payload.LB_TO_KG / dispersion.rate_kg_s)
        end
        sizing = size_candidate!(trial)
        failed_engine_points = sizing.failed_engine_points
        weight_limit = sizing.weight_limit
        if sizing.exception !== nothing
            reason = "Capability mission (1): $(typeof(sizing.exception)): " *
                first(split(sprint(showerror, sizing.exception), '\n'))
        elseif weight_limit
            stage = :weight_sizing
            reason = "Capability mission weight sizing did not converge in $SIZING_ITERATIONS iterations"
        elseif !isempty(failed_engine_points)
            stage = :engine_convergence
            reason = "Capability mission engine failed at points $(join(failed_engine_points, ", "))"
        elseif tank !== nothing && !SO2Payload.fuselage_fit(trial, tank, dispersion.tank).feasible
            stage = :tank_fit
            reason = "SO2 tank does not fit the sized fuselage"
        elseif fixed_cfm56_intact(trial, base)
            # Mission 1 sizes the aircraft; mission 2 uses the same structure and MTOW.
            replay = trial
            im = active_mission = 2
            replay.para[:, :, im] .= replay.para[:, :, 1]
            replay.pare[:, :, im] .= replay.pare[:, :, 1]
            configure_ceiling_mission!(replay, design)
            tank === nothing || (replay.parm[imWpay, im] = tank.total_payload_lb * lbf_to_N)
            redirect_stdout(devnull) do
                with_logger(SimpleLogger(IOBuffer(), Logging.Error)) do
                    TASOPT.fly_mission!(replay, im;
                        atmos_profile = WorkflowPaths.atmos_profile(), itermax = SIZING_ITERATIONS,
                        initializes_engine = false,
                        opt_prescribed_cruise_parameter = "altitude",
                        payload_release, climb_power=(design[18], design[19]),
                        require_convergence=true)
                end
            end
            failed_engine_points = findall(!iszero, replay.pare[ieConvFail, :, im])
            if !isempty(failed_engine_points)
                stage = :engine_convergence
                reason = "High-altitude mission (2) engine failed at points " *
                    join(failed_engine_points, ", ")
            elseif !fixed_cfm56_intact(replay, base)
                stage = :fixed_engine_changed
                reason = "Fixed CFM56 hardware changed during mission 2"
            else
                roc_fpm = replay.para[iaROC, ipclimbn, im]
                fuel_N = replay.parm[imWfuel, im]
                sizing_fuel_N = replay.parm[imWfuel, 1]
                capacity_N = trial.parg[igWfmax] * trial.parg[igrWfmax]
                fuel_lb = fuel_N / lbf_to_N
                takeoff_weight_N = replay.parm[imWTO, im]
                sizing_takeoff_weight_N = replay.parm[imWTO, 1]
                mtow_N = trial.parg[igWMTO]
                rated_Tt4_K = base.pare[ieTt4, ipstatic, 1]
                peak_Tt4_K = maximum(replay.pare[ieTt4, iptakeoff:ipcruisen, 1:2])
                points = vcat(collect(ipclimb1:ipclimbn), [ipcruise1, ipcruisen],
                    collect(ipdescent1:ipdescentn))
                flight_margin = minimum(replay.para[iaxNP, points, 1:2] -
                    replay.para[iaxCG, points, 1:2]) / trial.wing.mean_aero_chord
                aft_static_margin = min(flight_margin,
                    (trial.parg[igxNP] - trial.parg[igxCGaft]) / trial.wing.mean_aero_chord)
                reference_roc_fpm = minimum(@view replay.para[iaROC, ipclimb1:ipclimbn, 1])
                cruise_distance_m = minimum(replay.para[iaRange, ipcruisen, 1:2] -
                    replay.para[iaRange, ipcruise1, 1:2])
                oei_cl = trial.parg[igCLveout]
                oei_limit = trial.vtail.CL_max
                if all(isfinite, (roc_fpm, fuel_N, sizing_fuel_N, capacity_N,
                        takeoff_weight_N, sizing_takeoff_weight_N,
                        mtow_N, rated_Tt4_K, peak_Tt4_K, aft_static_margin,
                        oei_cl, oei_limit, reference_roc_fpm, cruise_distance_m)) &&
                   min(fuel_N, sizing_fuel_N) >= 0.0 && cruise_distance_m > 0.0 &&
                   capacity_N > 0.0 && mtow_N > 0.0 &&
                   rated_Tt4_K > 0.0 && oei_limit > 0.0
                    constraints = [
                        max((MINIMUM_ROC_FPM - roc_fpm) / MINIMUM_ROC_FPM,
                            -reference_roc_fpm / MINIMUM_ROC_FPM),
                        (max(fuel_N, sizing_fuel_N) - capacity_N) / capacity_N,
                        (MINIMUM_AFT_STATIC_MARGIN - aft_static_margin) /
                            MINIMUM_AFT_STATIC_MARGIN,
                        (oei_cl - oei_limit) / oei_limit,
                        (max(takeoff_weight_N, sizing_takeoff_weight_N) - mtow_N) / mtow_N -
                            MTOW_REPLAY_TOLERANCE,
                        (peak_Tt4_K - rated_Tt4_K) / rated_Tt4_K,
                        -1.0,
                    ]
                    stage = :completed
                    trial = replay
                else
                    stage = :nonfinite_result
                    reason = "Nonfinite or nonphysical mission/stability result"
                end
            end
        else
            stage = :fixed_engine_changed
            reason = "Fixed CFM56 hardware changed"
        end
    catch err
        stage = err isa ErrorException && occursin("Mission fuel sizing did not converge", err.msg) ?
            :mission_convergence : :exception
        reason = "Mission $active_mission: $(typeof(err)): " * first(split(sprint(showerror, err), '\n'))
        failed_engine_points = findall(!iszero, trial.pare[ieConvFail, :, active_mission])
    end

    return (trial = trial, constraints = constraints, roc_fpm = roc_fpm,
        fuel_lb = fuel_lb, aft_static_margin = aft_static_margin,
        stage = stage, reason = reason, weight_limit = weight_limit,
        failed_engine_points = failed_engine_points,
        feasible = stage == :completed && all(x -> x <= 0.0, constraints))
end

function run(;
    maxeval::Int = 500,
    tolerance::Float64 = 1.0e-5,
    initial = nothing,
    warm_start::Bool = false,
    dispersion = nothing,
    structural_payload_lb = STRUCTURAL_PAYLOAD_LB,
    altitude_lower_ft = LOWER_BOUNDS[5],
    altitude_upper_ft = UPPER_BOUNDS[5],
    population_size::Int = 1,
    generations::Int = 1,
    random_seed::Int = 42,
)
    population_size > 0 && generations > 0 ||
        error("Population size and generations must be positive")
    maxeval >= population_size * generations + 2 ||
        error("Evaluation budget must cover every population member and final refinement")
    PAYLOAD_SCORE_WEIGHT >= 0.0 || error("Payload score weight must be nonnegative")
    isfinite(structural_payload_lb) &&
        MINIMUM_MISSION_PAYLOAD_LB <= INITIAL_MISSION_PAYLOAD_LB <= structural_payload_lb ||
        error("Structural payload rating must cover the initial mission payload")
    PAYLOAD_SCORE_WEIGHT == 0.0 ||
        MINIMUM_MISSION_PAYLOAD_LB < PAYLOAD_BONUS_CAP_LB <= structural_payload_lb ||
        error("Payload bonus cap must be within the mission-payload bounds")
    altitude_lower_ft < altitude_upper_ft || error("Wing altitude bounds must be increasing.")
    WorkflowPaths.check_altitude_range(0.0, altitude_upper_ft * ft_to_m)
    lower_bounds = copy(LOWER_BOUNDS)
    upper_bounds = copy(UPPER_BOUNDS)
    lower_bounds[5] = altitude_lower_ft
    upper_bounds[5] = altitude_upper_ft
    upper_bounds[MISSION_PAYLOAD_INDEX] = structural_payload_lb
    mode = dispersion === nothing ? "standard missions" : "SO2 dispersion"
    println("Wing sizing: $mode, structural payload $structural_payload_lb lb")
    WorkflowPaths.ensure_directories()
    baseline, installed_engine = prepare_baseline(; structural_payload_lb)
    saved_path = WorkflowPaths.model_path(:wing_optimized)
    saved = warm_start && isfile(saved_path) ? TASOPT.quickload_aircraft(saved_path) : nothing
    base = baseline
    checkpoint_design = nothing
    if warm_start && saved !== nothing && fixed_cfm56_intact(saved, baseline)
        checkpoint_design = design_from_model(baseline, saved, upper_bounds; lower_bounds, dispersion)
    end
    start = if !isnothing(initial)
        length(initial) == length(LOWER_BOUNDS) ||
            error("Expected $(length(LOWER_BOUNDS)) initial design variables")
        OptimizationCommon.clamp_initial!(copy(initial), lower_bounds, upper_bounds)
    elseif checkpoint_design !== nothing
        checkpoint_design
    else
        initial_design(base, upper_bounds; lower_bounds)
    end
    PAYLOAD_SCORE_WEIGHT == 0.0 &&
        (start[MISSION_PAYLOAD_INDEX] = INITIAL_MISSION_PAYLOAD_LB)
    iteration = Ref(0)
    best = Ref{Any}(nothing)
    elites = SearchPoint[]
    cache = Dict{typeof(Tuple(lower_bounds)),Tuple{Vector{Float64},Float64}}()

    function evaluate_design(full)
        key = Tuple(full)
        if haskey(cache, key)
            constraints, objective = cache[key]
            return (; constraints, objective)
        end
        result = evaluate_candidate(base, full; dispersion)
        result.stage == :completed && retain_elites!(elites, full, result.constraints)
        if result.feasible &&
           (best[] === nothing || design_score(full) > design_score(best[].design))
            best[] = (design = copy(full), aircraft = result.trial,
                roc_fpm = result.roc_fpm,
                aft_static_margin = result.aft_static_margin)
        end
        iteration[] += 1
        diagnostics = (
            "Altitude" => full[5],
            "Range" => result.trial.parm[imRange, 2] / nmi_to_m,
            "ROC" => result.roc_fpm,
            "Fuel" => result.fuel_lb,
            "Payload" => full[MISSION_PAYLOAD_INDEX],
            "PayloadMax" => result.trial.parg[igWpaymax] / lbf_to_N,
            "MTOW" => result.stage == :completed ? result.trial.parg[igWMTO] / lbf_to_N : NaN,
            "Sref" => result.trial.wing.layout.S / 0.092903,
            "AR" => result.trial.wing.layout.AR,
            "Mach" => full[1],
            "Score" => result.stage == :completed ? design_score(full) : NaN,
        )
        names = ("ROC", "Fuel capacity", "Aft margin", "Engine out",
            "MTOW", "Engine temperature", "Sizing validity")
        violations = [
            OptimizationCommon.Constraint(names[i], result.constraints[i], 0.0,
                max(result.constraints[i], 0.0))
            for i in eachindex(result.constraints) if result.constraints[i] > 0.0
        ]
        OptimizationCommon.print_progress(iteration[], diagnostics, violations)
        if result.stage != :completed
            println("  Candidate stage: $(result.stage); $(result.reason)")
            !isempty(result.failed_engine_points) && result.stage != :engine_convergence &&
                println("  Failed engine mission points: $(join(result.failed_engine_points, ", "))")
        end
        result.weight_limit &&
            println("  Weight sizing reached its $(SIZING_ITERATIONS)-iteration limit " *
                    "(final convergence not reported)")
        objective = result.stage == :completed ?
            (design_score(full) - lower_bounds[5]) /
            (upper_bounds[5] - lower_bounds[5]) : -1.0
        cache[key] = (result.constraints, objective)
        return (; constraints = result.constraints, objective)
    end

    if checkpoint_design !== nothing
        checkpoint = evaluate_design(checkpoint_design)
        if all(<=(0.0), checkpoint.constraints)
            println("Validated saved wing checkpoint at $(checkpoint_design[5]) ft")
        else
            println("Saved wing checkpoint is infeasible with the current atmosphere and mission")
            initial === nothing && (start = initial_design(base, upper_bounds; lower_bounds))
        end
    end

    function run_stage(indices, seed, budget, name)
        println("Optimizing $name")
        function evaluate_at(y)
            full = copy(seed)
            full[indices] = y
            return evaluate_design(full)
        end

        optimizer = NLopt.Opt(:LN_COBYLA, length(indices))
        optimizer.lower_bounds = lower_bounds[indices]
        optimizer.upper_bounds = upper_bounds[indices]
        optimizer.initial_step = min.(INITIAL_STEP[indices],
            0.25 .* (upper_bounds[indices] - lower_bounds[indices]))
        optimizer.xtol_rel = tolerance
        optimizer.maxeval = budget
        optimizer.max_objective = (y, _) -> evaluate_at(y).objective
        # Objective and constraint callbacks share the same cached sizing result.
        for index in 1:7
            let constraint_index = index
                NLopt.inequality_constraint!(optimizer,
                    (y, _) -> evaluate_at(y).constraints[constraint_index], 1.0e-6)
            end
        end
        stage_start = seed[indices]
        OptimizationCommon.print_setup(optimizer, stage_start,
            lower_bounds[indices], upper_bounds[indices], tolerance, budget)
        try
            _, _, status = NLopt.optimize(optimizer, stage_start)
            return status
        catch err
            println("Optimizer stopped: $(sprint(showerror, err))")
            return :FAILED
        end
    end

    core_indices = PAYLOAD_SCORE_WEIGHT == 0.0 ?
        filter(!=(MISSION_PAYLOAD_INDEX), CORE_VARIABLES) : CORE_VARIABLES
    full_indices = PAYLOAD_SCORE_WEIGHT == 0.0 ?
        filter(!=(MISSION_PAYLOAD_INDEX), collect(eachindex(start))) : collect(eachindex(start))
    rng = Xoshiro(random_seed)
    local_runs = population_size * generations
    remaining = maxeval - iteration[]
    exploration_budget = min(remaining - 1, max(local_runs, floor(Int, 0.65 * remaining)))
    budgets = [div(exploration_budget, local_runs) + (i <= rem(exploration_budget, local_runs))
        for i in 1:local_runs]
    results = Symbol[]
    println("Population search: $population_size designs × $generations generations; random seed $random_seed")
    for generation in 1:generations
        parents = generation == 1 || isempty(elites) ? [start] : [point.design for point in elites]
        population = make_population(parents, population_size, rng,
            2.0 / sqrt(generation), lower_bounds, upper_bounds)
        for (member, seed) in enumerate(population)
            budget = budgets[(generation - 1) * population_size + member]
            push!(results, run_stage(core_indices, seed, budget,
                "generation $generation/$generations, design $member/$population_size"))
        end
        best[] === nothing || println("Generation $generation best feasible altitude: $(best[].design[5]) ft")
    end
    seed = best[] === nothing ? (isempty(elites) ? start : first(elites).design) : best[].design
    remaining = maxeval - iteration[]
    indices = remaining >= length(full_indices) + 2 ? full_indices : core_indices
    push!(results, run_stage(indices, seed, remaining, "best-design refinement"))

    if best[] === nothing
        println("No feasible optimized design was found; no wing model was saved.")
        println("NLopt results: $results")
        return nothing
    end

    output = deepcopy(best[].aircraft)
    output.engine = installed_engine
    try
        TASOPT.weight_buildup(output)
        TASOPT.geometry(output)
        output_file = WorkflowPaths.model_path(:wing_optimized)
        TASOPT.quicksave_aircraft(output, output_file)
        println("Saved optimized wing model to: $output_file")
    catch err
        println("Could not save the feasible wing design: $(sprint(showerror, err))")
        return nothing
    end
    println("Selected altitude: $(best[].design[5]) ft")
    println("Structural-payload sizing mission: $structural_payload_lb lb, $STRUCTURAL_MISSION_RANGE_NMI nmi, $STRUCTURAL_MISSION_ALTITUDE_FT ft")
    println("Structural mission Mach: $(best[].design[22])")
    if dispersion === nothing
        println("Ceiling mission: $(best[].design[MISSION_PAYLOAD_INDEX]) lb, $DESIGN_MISSION_RANGE_NMI nmi")
    else
        println("Dispersion mission: $(best[].design[MISSION_PAYLOAD_INDEX]) lb SO2, $(output.parm[imRange, 2] / nmi_to_m) nmi total")
    end
    println("Rate of climb: $(best[].roc_fpm) ft/min")
    println("Structural payload limit: $(output.parg[igWpaymax] / lbf_to_N) lb")
    println("Aft static margin: $(best[].aft_static_margin)")
    println("NLopt results: $results")
    println("Unique candidate evaluations: $(iteration[]) / $maxeval")
    return output
end

function run_workflow(; maxeval::Int = 500, tolerance::Float64 = 1.0e-5,
    warm_start::Bool = true, dispersion=nothing, structural_payload_lb=STRUCTURAL_PAYLOAD_LB,
    altitude_lower_ft=LOWER_BOUNDS[5], altitude_upper_ft=UPPER_BOUNDS[5],
    population_size::Int=4, generations::Int=2, random_seed::Int=42)
    maxeval >= 10 || error("Wing workflow requires at least 10 evaluations")
    return run(; maxeval, tolerance, warm_start, dispersion, structural_payload_lb,
        altitude_lower_ft, altitude_upper_ft, population_size, generations, random_seed)
end

end
