# Compare saved Phase 1/2 aircraft and replay their best sampled ceiling missions.
import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "..", "..")); io=devnull)

module ResultComparisons
using TASOPT, CSV, DataFrames, TOML, Logging
include(TASOPT.__TASOPTindices__)
include(joinpath(@__DIR__, "..", "sizing code", "workflow_paths.jl"))
include(joinpath(@__DIR__, "..", "sizing code", "so2_payload.jl"))
include(joinpath(@__DIR__, "..", "sizing code", "payload_mach_sweep.jl"))

const SCENARIOS = ("hot", "cold", "max_pressure", "min_pressure", "mean")
const PHASES = ("phase1" => :hybrid_no_interior, "phase2" => :wing_optimized)
const OUTPUT = joinpath(@__DIR__, "..", "results", "comparisons", "aircraft_comparison.csv")
const COLUMNS = (:ceiling_ft, :so2_payload_lb, :total_payload_lb, :mach,
    :mission_takeoff_weight_lb, :mission_fuel_lb, :mission_range_nmi, :dispersion_time_s,
    :cruise_lift_to_drag, :cruise_thrust_available_lbf, :cruise_thrust_required_lbf,
    :cruise_drag_lbf, :roc_at_ceiling_fpm, :cl_at_ceiling, :ceiling_replay_verified,
    :design_mtow_lb, :max_verified_takeoff_weight_lb, :max_fuel_payload_lb,
    :max_fuel_takeoff_distance_ft, :max_fuel_balanced_field_length_ft,
    :max_balanced_field_length_ft, :max_fuel_takeoff_verified, :max_static_thrust_to_mtow,
    :fuel_at_max_takeoff_weight_lb,
    :max_payload_capacity_lb, :max_fuel_capacity_lb, :usable_fuel_capacity_lb,
    :wing_area_ft2, :wing_span_ft, :wing_aspect_ratio, :design_wing_loading_lb_ft2,
    :verified_wing_loading_lb_ft2, :engine_ground_clearance_ft,
    :horizontal_tail_area_ratio, :vertical_tail_area_ratio, :sweep_predates_model)

function takeoff_trial(base, weight_N, fuel_N)
    ac = deepcopy(base)
    empty_N = base.parg[igWMTO] - base.parg[igWpay] - base.parg[igWfuel]
    ac.parm[imWTO, 1], ac.parm[imWfuel, 1] = weight_N, fuel_N
    ac.parm[imWpay, 1] = weight_N - empty_N - fuel_N
    TASOPT.set_atmosphere!(ac, 1; atmos_profile=WorkflowPaths.atmos_profile())
    _, _, density, sound, _ = TASOPT.atmos(ac.parm[imaltTO, 1] / 1000.0;
        profile=WorkflowPaths.atmos_profile())
    clmax = ac.para[iaclpmax, iprotate, 1] * cosd(ac.wing.layout.sweep)^2
    stall_speed = sqrt(2.0 * weight_N / (density * ac.wing.layout.S * clmax))
    for ip in (ipstatic, iprotate, iptakeoff, ipclimb1)
        speed = ip == ipstatic ? 0.0 : ip == iprotate ? stall_speed : 1.2 * stall_speed
        ac.para[iaalt, ip, 1] = ac.parm[imaltTO, 1]
        ac.para[iaMach, ip, 1] = speed / sound
        TASOPT.set_ambient_conditions!(ac, ip; atmos_profile=WorkflowPaths.atmos_profile())
        ac.pare[ieTt4, ip, 1] = base.pare[ieTt4, ipstatic, 1]
        ac.engine.enginecalc!(ac, "off_design", 1, ip, false)
    end
    ac.para[iaCL, ipclimb1, 1] = clmax / 1.2^2
    TASOPT.balance_aircraft!(ac, 1, ipclimb1, fuel_N / base.parg[igWfuel],
        ac.parm[imWpay, 1] / base.parg[igWpay], 0.0, "CL_htail"; Ldebug=false)
    TASOPT.aircraft_drag!(ac, 1, ipclimb1, false)
    # Check engine-out climb before takeoff! clamps its reported climb angle.
    thrust = ac.pare[ieFe, [ipstatic, iprotate], 1]
    thrust_v2 = sum(thrust) / 2 - (thrust[1] - thrust[2]) * 1.2^2 / 2
    engine_drag = ac.parg[igcdefan] * pi * ac.parg[igdfan]^2 / (4 * ac.wing.layout.S)
    drag_coefficient = ac.para[iaCD, ipclimb1, 1] + ac.parg[igCDgear] + engine_drag
    thrust_v2 * (ac.parg[igneng] - 1) > 0.5 * density * (1.2 * stall_speed)^2 *
        ac.wing.layout.S * drag_coefficient || return nothing
    ac.parm[[imlTO, imlBF], 1] .= NaN
    TASOPT.takeoff!(ac; printTO=false)
    distances = ac.parm[[imlTO, imlBF], 1]
    fuel_N >= ac.parg[igWMTO] * (ac.para[iafracW, ipstatic, 1] - ac.para[iafracW, iptakeoff, 1]) || return nothing
    all(iszero, ac.pare[ieConvFail, [ipstatic, iprotate, iptakeoff, ipclimb1], 1]) &&
        all(x -> isfinite(x) && x > 0.0, distances) &&
        ac.parm[imlBF, 1] <= base.parg[iglBFmax] || return nothing
    return ac
end

function full_fuel_limit(base)
    capacity = base.parg[igWfmax] * base.parg[igrWfmax]
    empty = base.parg[igWMTO] - base.parg[igWpay] - base.parg[igWfuel]
    low = empty + min(capacity, base.parg[igWfuel])
    high = min(base.parg[igWMTO], empty + capacity + base.parg[igWpaymax])
    low <= high || return (;)
    trial(weight) = try
        takeoff_trial(base, weight, min(capacity, weight - empty))
    catch err
        err isa InterruptException && rethrow()
        nothing
    end
    best = trial(high)
    if best === nothing
        best = trial(low)
        best === nothing && return (;)
        while high - low > 50.0 * lbf_to_N
            midpoint = (low + high) / 2.0
            candidate = trial(midpoint)
            if candidate === nothing
                high = midpoint
            else
                low, best = midpoint, candidate
            end
        end
    end
    weight = best.parm[imWTO, 1]
    fuel = best.parm[imWfuel, 1]
    return (; max_verified_takeoff_weight_lb=weight / lbf_to_N,
        max_fuel_payload_lb=max(0.0, weight - empty - fuel) / lbf_to_N,
        fuel_at_max_takeoff_weight_lb=fuel / lbf_to_N,
        max_fuel_takeoff_distance_ft=best.parm[imlTO, 1] / ft_to_m,
        max_fuel_balanced_field_length_ft=best.parm[imlBF, 1] / ft_to_m,
        max_fuel_takeoff_verified=true, verified_wing_loading_lb_ft2=weight / lbf_to_N /
            (base.wing.layout.S / ft_to_m^2),
        max_static_thrust_to_mtow=best.parg[igneng] * best.pare[ieFe, ipstatic, 1] / weight)
end

function fly_checked!(ac, duration, settings)
    PayloadMachSweep.fly_dispersion_mission!(ac, duration, settings) || error("Cruise duration")
    TASOPT.fly_mission!(ac, 2; atmos_profile=WorkflowPaths.atmos_profile(),
        itermax=settings.mission_itermax, initializes_engine=false, require_convergence=true)
    all(iszero, ac.pare[ieConvFail, ipstatic:ipcruisen, 2]) || error("Engine convergence")
end

function ceiling_metrics(base, point)
    tank_keys = fieldnames(SO2Payload.TankSpec)
    tank_values = (point.so2_temperature_K, point.so2_liquid_density_kg_m3,
        point.tank_ullage_fraction, point.tank_minimum_aspect_ratio, point.tank_pressure_margin_Pa,
        point.tank_material_allowable_stress_Pa, point.tank_weld_efficiency,
        point.tank_material_density_kg_m3, point.tank_radial_clearance_m)
    tank = SO2Payload.TankSpec(; NamedTuple{tank_keys}(tank_values)...)
    settings = PayloadMachSweep.Settings(; dispersion_rate_kg_s=0.5,
        fuel_reserve_fraction=point.fuel_reserve_fraction, tank)
    package = PayloadMachSweep.payload_package(base, point.payload_lb, settings)
    package.feasible || return (;)
    ac = PayloadMachSweep.ensure_off_design_mission!(deepcopy(base))
    ac.parg[igfTt4CL1], ac.parg[igfTt4CLn] = TASOPT.climb_temperature_fractions(base, min(2, size(base.pare, 3)))
    ac.parg[igfreserve] = settings.fuel_reserve_fraction
    duration = PayloadMachSweep.dispersion_time_s(point.payload_lb, settings)
    PayloadMachSweep.configure_mission!(ac, package.tank.total_payload_lb, point.mach, point.ceiling_ft, duration)
    fly_checked!(ac, duration, settings)
    average = deepcopy(ac)
    average.parm[imWpay, 2] = (package.tank.tank_mass_lb + 0.5 * point.payload_lb) * lbf_to_N
    fly_checked!(average, duration, settings)
    fuel = ac.parm[imWfuel, 2] + (PayloadMachSweep.cruise_fuel_N(average) -
        PayloadMachSweep.cruise_fuel_N(ac)) * (1.0 + settings.fuel_reserve_fraction)
    empty = base.parg[igWMTO] - base.parg[igWpay] - base.parg[igWfuel]
    weight = empty + package.tank.total_payload_lb * lbf_to_N + fuel
    roc = ac.para[iaROC, ipclimbn, 2]
    fuel >= 0.0 && fuel <= base.parg[igWfmax] * base.parg[igrWfmax] + 10.0 &&
        weight <= base.parg[igWMTO] + 10.0 && roc >= point.service_ceiling_roc_fpm || return (;)
    ip = ipcruise1
    drag = 0.5 * average.pare[ierho0, ip, 2] * average.pare[ieu0, ip, 2]^2 *
        average.wing.layout.S * average.para[iaCD, ip, 2]
    return (; mission_takeoff_weight_lb=weight / lbf_to_N, mission_fuel_lb=fuel / lbf_to_N,
        mission_range_nmi=(ac.parm[imRange, 2] +
            (average.para[iaRange, ipcruisen, 2] - average.para[iaRange, ipcruise1, 2]) -
            (ac.para[iaRange, ipcruisen, 2] - ac.para[iaRange, ipcruise1, 2])) / nmi_to_m,
        dispersion_time_s=duration,
        cruise_lift_to_drag=average.para[iaCL, ip, 2] / average.para[iaCD, ip, 2],
        cruise_thrust_available_lbf=ac.parg[igneng] * ac.pare[ieFe, ipclimbn, 2] / lbf_to_N,
        cruise_thrust_required_lbf=average.parg[igneng] * average.pare[ieFe, ip, 2] / lbf_to_N,
        cruise_drag_lbf=drag / lbf_to_N, roc_at_ceiling_fpm=roc,
        cl_at_ceiling=average.para[iaCL, ip, 2], ceiling_replay_verified=true)
end

function main()
    rows = Dict{Symbol,Any}[]
    for latitude in ("15N", "60N"), (phase, model) in PHASES, scenario in SCENARIOS
        row = Dict{Symbol,Any}(:comparison => "$(latitude)_$(phase)", :scenario => scenario)
        merge!(row, Dict(column => missing for column in COLUMNS))
        push!(rows, row)
        root = joinpath(@__DIR__, "..", "results", latitude, scenario)
        model_path = joinpath(root, "models", WorkflowPaths.model_spec(model).file)
        isfile(model_path) || continue
        metadata = TOML.parsefile(joinpath(root, "atmosphere.toml"))
        WorkflowPaths.configure_case!(; latitude, scenario, atmos_path=metadata["csv_path"])
        ac = TASOPT.quickload_aircraft(model_path)
        ac.is_sized[1] || continue
        area = ac.wing.layout.S / ft_to_m^2
        gear = ac.landing_gear
        clearance = gear.nose_gear.length + ac.wing.layout.ηs * ac.wing.layout.span / 2 *
            tan(gear.wing_dihedral_angle) - ac.parg[igdfan]
        merge!(row, Dict(pairs((; design_mtow_lb=ac.parg[igWMTO] / lbf_to_N,
            max_payload_capacity_lb=ac.parg[igWpaymax] / lbf_to_N,
            max_fuel_capacity_lb=ac.parg[igWfmax] / lbf_to_N,
            usable_fuel_capacity_lb=ac.parg[igWfmax] * ac.parg[igrWfmax] / lbf_to_N,
            wing_area_ft2=area, wing_span_ft=ac.wing.layout.span / ft_to_m,
            wing_aspect_ratio=ac.wing.layout.span^2 / ac.wing.layout.S,
            design_wing_loading_lb_ft2=ac.parg[igWMTO] / lbf_to_N / area,
            engine_ground_clearance_ft=clearance / ft_to_m,
            horizontal_tail_area_ratio=ac.htail.layout.S / ac.wing.layout.S,
            vertical_tail_area_ratio=ac.vtail.layout.S / ac.wing.layout.S,
            max_balanced_field_length_ft=ac.parg[iglBFmax] / ft_to_m))))
        println("Collecting $(latitude)_$(phase), $scenario")
        redirect_stdout(devnull) do
            with_logger(NullLogger()) do
                merge!(row, Dict(pairs(full_fuel_limit(ac))))
                sweep_path = joinpath(root, "outputs", "payload_mach", WorkflowPaths.payload_mach_file(model))
                isfile(sweep_path) || return
                points = filter(p -> !ismissing(p.ceiling_ft) && isfinite(p.ceiling_ft), collect(CSV.File(sweep_path)))
                isempty(points) && return
                point = points[argmax(getproperty.(points, :ceiling_ft))]
                merge!(row, Dict(pairs((; ceiling_ft=point.ceiling_ft, so2_payload_lb=point.payload_lb,
                    total_payload_lb=point.total_payload_lb, mach=point.mach,
                    sweep_predates_model=mtime(sweep_path) < mtime(model_path)))))
                try
                    merge!(row, Dict(pairs(ceiling_metrics(ac, point))))
                catch err
                    err isa InterruptException && rethrow()
                end
            end
        end
    end
    mkpath(dirname(OUTPUT))
    table = select!(DataFrame(rows), :comparison, :scenario, COLUMNS...)
    CSV.write(OUTPUT * ".tmp", table)
    mv(OUTPUT * ".tmp", OUTPUT; force=true)
    println("Saved comparison CSV: $OUTPUT")
    return table
end
end

if abspath(PROGRAM_FILE) == (@__FILE__) || isinteractive()
    ResultComparisons.main()
end
