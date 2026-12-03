"""Payload/Mach service-ceiling sweep for selectable E175 quicksaves."""

module PayloadMachSweep

using TASOPT
using Printf
using CSV
using SHA
using NLsolve: IsFiniteException

using ..SO2Payload
using ..WorkflowPaths

include(TASOPT.__TASOPTindices__)

Base.@kwdef struct Settings
    payload_min_lb::Float64 = 0.0
    payload_max_lb::Float64 = 10_000.0
    mach_min::Float64 = 0.70
    mach_max::Float64 = 0.80
    dispersion_rate_kg_s::Float64 = 0.5
    fuel_reserve_fraction::Float64 = 0.05
    minimum_roc_fpm::Float64 = 500.0
    ps_altitude_ft::Float64 = 35_000.0
    altitude_lower_ft::Float64 = 35_000.0
    altitude_initial_upper_ft::Float64 = 65_000.0
    altitude_search_limit_ft::Float64 = 70_000.0
    altitude_tolerance_ft::Float64 = 100.0
    weight_tolerance_N::Float64 = 10.0
    mission_itermax::Int = 75
    ceiling_requires_mission_feasibility::Bool = true
    climb_power::Union{Nothing,NTuple{2,Float64}} = nothing
    tank::SO2Payload.TankSpec = SO2Payload.TankSpec()
end

"""Save only state changed by fixed-geometry mission calculations."""
mission_state(ac) = (;
    parg=copy(ac.parg), parm=copy(ac.parm), para=copy(ac.para), pare=copy(ac.pare),
    fuselage=(; volume=ac.fuselage.volume),
    engine=(; heat_exchangers=deepcopy(ac.engine.heat_exchangers)),
)

function restore_mission!(ac, state)
    copyto!(ac.parg, state.parg)
    copyto!(ac.parm, state.parm)
    copyto!(ac.para, state.para)
    copyto!(ac.pare, state.pare)
    ac.fuselage.volume = state.fuselage.volume
    if !isempty(state.engine.heat_exchangers)
        ac.engine.heat_exchangers = deepcopy(state.engine.heat_exchangers)
    end
    return ac
end

function mission_workspace(base, payload_lb, mach, settings;
        package=payload_package(base, payload_lb, settings), climb_power=settings.climb_power)
    ac = deepcopy(base)
    ac.parg[igfTt4CL1], ac.parg[igfTt4CLn] =
        TASOPT.climb_temperature_fractions(base, min(size(base.pare, 3), 2))
    ac.parg[igfreserve] = settings.fuel_reserve_fraction
    @views ac.pare[:, :, 2] .= ac.pare[:, :, 1]
    initial = mission_state(ac)
    return (; base, payload_lb, mach, settings, package, climb_power, ac, initial,
        warm_starts=Dict{Float64,typeof(initial)}())
end

function mission_feasible(result, base, settings, minimum_roc_fpm)
    return result.mission_completed && result.engine_converged &&
        all(isfinite, (result.fuel_lb, result.toc_roc_fpm, result.cruise_cl,
            result.mtow_margin_lb, result.cruise_range_m)) &&
        result.cruise_range_m > 0.0 && result.fuel_lb >= 0.0 &&
        result.fuel_lb <= weight_lb(base.parg[igWfmax] * base.parg[igrWfmax]) +
            weight_lb(settings.weight_tolerance_N) &&
        result.mtow_margin_lb >= -weight_lb(settings.weight_tolerance_N) &&
        result.toc_roc_fpm >= minimum_roc_fpm
end

weight_lb(weight_N) = weight_N / lbf_to_N
dispersion_time_s(payload_lb, settings::Settings) =
    payload_lb * SO2Payload.LB_TO_KG / settings.dispersion_rate_kg_s

cruise_fuel_N(ac) = ac.parg[igWMTO] *
    (ac.para[iafracW, ipcruise1, 2] - ac.para[iafracW, ipcruisen, 2])

function mission_numerical_failure(err)
    return err isa DomainError || err isa IsFiniteException ||
        (err isa UndefVarError && err.var === :To) ||
        (err isa ErrorException &&
            (occursin("NaN", err.msg) || occursin("convergence failed", err.msg))) ||
        (err isa MethodError && any(isnothing, err.args))
end

function payload_package(base, so2_payload_lb, settings::Settings)
    spec = settings.tank
    usable_inner_diameter_m = max(
        0.0,
        2.0 * (base.fuselage.layout.radius - base.fuselage.skin.thickness),
    )
    tank = SO2Payload.size_tank(so2_payload_lb, spec; usable_inner_diameter_m)
    fit = SO2Payload.fuselage_fit(base, tank, spec)
    structural_payload_limit_lb = weight_lb(base.parg[igWpaymax])
    structural_fit = tank.total_payload_lb <= structural_payload_limit_lb
    feasible = fit.feasible && structural_fit

    reasons = String[]
    fit.radial_fit || push!(reasons, "tank diameter plus radial clearance exceeds cabin diameter")
    fit.longitudinal_fit || push!(reasons, "tank length exceeds cylindrical cabin length")
    structural_fit || push!(reasons, "SO2 plus tank exceeds structural payload capacity")
    return (;
        feasible,
        reason = join(reasons, "; "),
        tank,
        fit,
        structural_fit,
        structural_payload_limit_lb,
    )
end

function active_configuration(configuration::Symbol; model_directory=nothing)
    spec = WorkflowPaths.model_spec(configuration)
    isnothing(spec.result_stem) && error("Model $configuration does not support payload analysis.")
    return (
        model = configuration,
        title = spec.title,
        data_output = WorkflowPaths.payload_mach_file(configuration),
        show_radius = spec.show_radius,
        input_file = model_directory === nothing ? WorkflowPaths.require_model(configuration) :
            joinpath(model_directory, spec.file),
    )
end

"""Replace the radius-title marker with the radius stored in the quicksave."""
function resolve_configuration_title(config, ac::TASOPT.aircraft)
    config.show_radius || return config
    radius_in = ac.fuselage.layout.radius / in_to_m
    title = @sprintf("%s (radius %.0f in.)", config.title, radius_in)
    return merge(config, (; title))
end

function save_sweep_data_csv(
    configuration::Symbol,
    config,
    payload_lb,
    mach,
    ceiling_ft,
    cruise_cl,
    cruise_cd,
    cruise_tsfc_lb_lbf_hr,
    specific_excess_power_fpm,
    ceiling_takeoff_weight_lb,
    ceiling_fuel_lb,
    ceiling_mtow_margin_lb,
    ceiling_toc_roc_fpm,
    ceiling_total_range_nmi,
    ceiling_cruise_range_nmi,
    ceiling_mission_duration_s,
    ceiling_cruise_duration_s,
    ceiling_thrust_lbf,
    ceiling_drag_lbf,
    payload_packages;
    model_sha256::String,
    structural_payload_limit_lb::Float64,
    settings::Settings,
    payload_grid_mode::String,
    mach_grid_mode::String,
    data_file::String = WorkflowPaths.output_path("payload_mach", config.data_output),
)
    rows = NamedTuple[]
    for (j, current_mach) in pairs(mach), (i, payload) in pairs(payload_lb)
        package = payload_packages[i]
        tank = package.tank
        fit = package.fit
        push!(rows, (
            schema_version = 9,
            configuration = String(configuration),
            input_file = basename(config.input_file),
            model_sha256,
            atmosphere_sha256 = WorkflowPaths.ACTIVE_CASE[].fingerprint,
            title = String(config.title),
            engine_deck_lookup = config.model in (:phase25_grob,:phase3) ?
                "interpolation; nearest valid row for gaps; thrust capped at available" : "native engine model",
            payload_definition = "SO2 mass; tank mass is added to mission payload",
            cruise_payload_model = "half SO2 plus full tank; full-payload climb and ceiling check",
            dispersion_rate_kg_s = settings.dispersion_rate_kg_s,
            dispersion_time_s = dispersion_time_s(payload, settings),
            average_cruise_payload_lb = tank.tank_mass_lb + 0.5 * payload,
            payload_grid_mode,
            mach_grid_mode,
            configured_payload_min_lb = settings.payload_min_lb,
            configured_payload_max_lb = settings.payload_max_lb,
            configured_mach_min = settings.mach_min,
            configured_mach_max = settings.mach_max,
            range_nmi = ceiling_total_range_nmi[j, i],
            cruise_range_nmi = ceiling_cruise_range_nmi[j, i],
            mission_duration_s_at_ceiling = ceiling_mission_duration_s[j, i],
            cruise_duration_s_at_ceiling = ceiling_cruise_duration_s[j, i],
            fuel_reserve_fraction = settings.fuel_reserve_fraction,
            service_ceiling_roc_fpm = settings.minimum_roc_fpm,
            altitude_tolerance_ft = settings.altitude_tolerance_ft,
            ps_reference_altitude_ft = settings.ps_altitude_ft,
            so2_temperature_K = settings.tank.temperature_K,
            so2_liquid_density_kg_m3 = settings.tank.liquid_density_kg_m3,
            tank_ullage_fraction = settings.tank.ullage_fraction,
            tank_count = 1,
            tank_minimum_aspect_ratio = settings.tank.minimum_aspect_ratio,
            tank_pressure_margin_Pa = settings.tank.pressure_margin_Pa,
            tank_material_allowable_stress_Pa =
                settings.tank.material_allowable_stress_Pa,
            tank_weld_efficiency = settings.tank.weld_efficiency,
            tank_material_density_kg_m3 = settings.tank.material_density_kg_m3,
            tank_radial_clearance_m = settings.tank.radial_clearance_m,
            payload_lb = payload,
            so2_payload_lb = payload,
            tank_mass_lb = tank.tank_mass_lb,
            total_payload_lb = tank.total_payload_lb,
            tank_saturation_pressure_Pa = tank.saturation_pressure_Pa,
            tank_design_pressure_Pa = tank.design_pressure_Pa,
            tank_aspect_ratio = tank.aspect_ratio,
            tank_cylinder_wall_thickness_m = tank.cylinder_wall_thickness_m,
            tank_head_wall_thickness_m = tank.head_wall_thickness_m,
            tank_installed_diameter_m = tank.installed_diameter_m,
            tank_installed_length_m = tank.installed_length_m,
            tank_radial_fit = fit.radial_fit,
            tank_longitudinal_fit = fit.longitudinal_fit,
            structural_payload_fit = package.structural_fit,
            payload_package_feasible = package.feasible,
            structural_payload_limit_lb,
            mach = current_mach,
            ceiling_ft = ceiling_ft[j, i],
            cruise_cl = cruise_cl[j, i],
            cruise_cd = cruise_cd[j, i],
            cruise_tsfc_lb_lbf_hr = cruise_tsfc_lb_lbf_hr[j, i],
            specific_excess_power_fpm = specific_excess_power_fpm[j, i],
            takeoff_weight_lb_at_ceiling = ceiling_takeoff_weight_lb[j, i],
            fuel_lb_at_ceiling = ceiling_fuel_lb[j, i],
            mtow_margin_lb_at_ceiling = ceiling_mtow_margin_lb[j, i],
            toc_roc_fpm_at_ceiling = ceiling_toc_roc_fpm[j, i],
            total_thrust_available_lbf_at_ceiling = ceiling_thrust_lbf[j, i],
            drag_lbf_at_ceiling = ceiling_drag_lbf[j, i],
        ))
    end
    mkpath(dirname(data_file))
    CSV.write(data_file, rows)
    return data_file
end

"""Add mission 2 when the quicksave supplies only its sized design mission."""
function ensure_off_design_mission!(ac::TASOPT.aircraft)
    size(ac.parm, 2) >= 2 && return ac
    ac.parm = cat(ac.parm[:, 1], ac.parm[:, 1], dims = 2)
    ac.para = cat(ac.para[:, :, 1], ac.para[:, :, 1], dims = 3)
    ac.pare = cat(ac.pare[:, :, 1], ac.pare[:, :, 1], dims = 3)
    for hx in ac.engine.heat_exchangers
        hx.HXgas_mission = cat(hx.HXgas_mission[:, 1], hx.HXgas_mission[:, 1], dims = 2)
    end
    return ac
end

"""Configure mission 2 for one payload/Mach/altitude point."""
function configure_mission!(ac, total_payload_lb, mach, altitude_ft, duration_s)
    im = 2
    ac.parm[imWpay, im] = total_payload_lb * lbf_to_N
    ac.para[iaMach, ipclimbn:ipdescent1, im] .= mach
    ac.para[iaalt, ipclimbn:ipcruise1, im] .= altitude_ft * ft_to_m
    ac.para[iaCL, :, im] .= ac.para[iaCL, :, 1]
    profile = WorkflowPaths.atmos_profile()
    if profile === nothing
        ac.parm[imT0TO, im] = TASOPT.atmos(ac.parm[imaltTO, im] / 1000.0)[1]
    end
    TASOPT.set_atmosphere!(ac, im; atmos_profile = profile)
    TASOPT.set_ambient_conditions!(ac, ipclimbn; atmos_profile = profile, im)
    TASOPT.set_ambient_conditions!(ac, ipcruise1; atmos_profile = profile, im)

    # Estimate climb and descent distance from the sized reference mission.
    reference_cruise_m = ac.para[iaRange, ipcruisen, 1] - ac.para[iaRange, ipcruise1, 1]
    reference_noncruise_m = max(0.0, ac.parm[imRange, 1] - reference_cruise_m)
    reference_altitude_m = ac.para[iaalt, ipcruise1, 1] - ac.para[iaalt, ipclimb1, 1]
    climb_altitude_m = ac.para[iaalt, ipcruise1, im] - ac.para[iaalt, ipclimb1, 1]
    altitude_scale = reference_altitude_m > 0.0 ? max(1.0, climb_altitude_m / reference_altitude_m) : 1.0
    ac.parm[imRange, im] = reference_noncruise_m * altitude_scale +
        ac.pare[ieu0, ipcruise1, im] * (duration_s + 1.0)
    return ac
end

"""Adjust total range to fit dispersion in cruise, including climb/descent distance.

One second of padding gives the solver a positive cruise segment even at zero
payload. Failure returns false so the sweep can mark the point unavailable.
"""
function fly_dispersion_mission!(ac, duration_s, settings::Settings;
        match_cruise=true, climb_power=settings.climb_power)
    isfinite(duration_s) && duration_s >= 0.0 || return false
    for adjustment in 1:(match_cruise ? 5 : 1)
        range_m = ac.parm[imRange, 2]
        isfinite(range_m) && range_m > 0.0 || return false
        redirect_stdout(devnull) do
            redirect_stderr(devnull) do
                TASOPT.fly_mission!(ac, 2; atmos_profile = WorkflowPaths.atmos_profile(),
                    itermax = settings.mission_itermax,
                    initializes_engine = false,
                    opt_prescribed_cruise_parameter = "altitude",
                    climb_power)
            end
        end
        match_cruise || return true
        distance_m = ac.para[iaRange, ipcruisen, 2] - ac.para[iaRange, ipcruise1, 2]
        time_s = ac.para[iatime, ipcruisen, 2] - ac.para[iatime, ipcruise1, 2]
        all(isfinite, (distance_m, time_s)) || return false
        speed_m_s = time_s != 0.0 ? abs(distance_m / time_s) : ac.pare[ieu0, ipcruise1, 2]
        isfinite(speed_m_s) && speed_m_s > 0.0 || return false
        range_error_m = speed_m_s * duration_s - distance_m
        if abs(range_error_m) <= nmi_to_m && time_s >= duration_s && distance_m > 0.0
            return true
        end
        adjustment == 5 && return false
        # One second of padding prevents roundoff from undershooting dispersion time.
        ac.parm[imRange, 2] = range_m + range_error_m + speed_m_s
    end
    return false
end

"""Return the total available thrust and aerodynamic drag at top of climb."""
function ceiling_performance(ac::TASOPT.aircraft, im::Int = 2)
    ip = ipclimbn
    total_thrust_available_lbf =
        ac.pare[ieFe, ip, im] * ac.parg[igneng] / lbf_to_N
    dynamic_pressure_Pa =
        0.5 * ac.pare[ierho0, ip, im] * ac.pare[ieu0, ip, im]^2
    drag_lbf =
        dynamic_pressure_Pa * ac.wing.layout.S * ac.para[iaCD, ip, im] / lbf_to_N
    return (; total_thrust_available_lbf, drag_lbf)
end

"""Evaluate all service-ceiling feasibility constraints at one altitude."""
function evaluate_mission(
    base::TASOPT.aircraft,
    so2_payload_lb::Float64,
    mach::Float64,
    altitude_ft::Float64;
    settings::Settings,
    minimum_roc_fpm::Float64 = settings.minimum_roc_fpm,
)
    workspace = mission_workspace(base, so2_payload_lb, mach, settings)
    return evaluate_mission(workspace, altitude_ft; minimum_roc_fpm)
end

function evaluate_mission(workspace, altitude_ft;
        minimum_roc_fpm=workspace.settings.minimum_roc_fpm, use_warm_start=true)
    (; base, mach, settings, package, climb_power) = workspace
    so2_payload_lb = workspace.payload_lb
    duration_s = dispersion_time_s(so2_payload_lb, settings)
    if !package.feasible
        return (; feasible = false, payload_feasible = false, reason = package.reason,
            fuel_lb = NaN, toc_roc_fpm = NaN, cruise_cl = NaN, cruise_cd = NaN,
            cruise_tsfc_lb_lbf_hr = NaN,
            mtow_margin_lb = -Inf, total_thrust_available_lbf = NaN,
            drag_lbf = NaN, cruise_range_m = 0.0, fuel_N = Inf,
            takeoff_weight_N = Inf, total_range_nmi = NaN,
            mission_duration_s = NaN, cruise_duration_s = NaN,
            reached_altitude_ft = 0.0,
            mission_completed = false, engine_converged = false, package)
    end

    ac = restore_mission!(workspace.ac, workspace.initial)

    reached_altitude_ft = 0.0
    mission_completed = false
    engine_converged = true
    reason = ""
    bow_N = base.parg[igWMTO] - base.parg[igWfuel] - base.parg[igWpay]
    fuel_N = Inf
    wto_N = Inf
    fuel_lb = Inf
    toc_roc_fpm = 0.0
    cruise_cl = 0.0
    cruise_cd = 0.0
    cruise_tsfc_lb_lbf_hr = NaN
    mtow_margin_lb = -Inf
    cruise_range_m = 0.0
    total_range_nmi = NaN
    mission_duration_s = NaN
    cruise_duration_s = NaN
    total_thrust_available_lbf = NaN
    drag_lbf = NaN
    warm_start_ft = min(altitude_ft, max(settings.altitude_lower_ft, 55_000.0))
    altitude_steps_ft = use_warm_start ? sort!(unique(filter(
        altitude -> altitude <= altitude_ft,
        [warm_start_ft, 60_000.0, 62_000.0, 64_000.0, altitude_ft],
    ))) : [altitude_ft]

    at_target = false
    for step_altitude_ft in altitude_steps_ft
        at_target = step_altitude_ft == altitude_ft
        try
            if !at_target && haskey(workspace.warm_starts, step_altitude_ft)
                restore_mission!(ac, workspace.warm_starts[step_altitude_ft])
            else
                configure_mission!(
                    ac, package.tank.total_payload_lb, mach, step_altitude_ft, duration_s,
                )
                weight_N = base.parg[igWMTO] * ac.para[iafracW, ipcruise1, 2]
                dynamic_pressure_Pa = 0.5 * ac.pare[ierho0, ipcruise1, 2] *
                    ac.pare[ieu0, ipcruise1, 2]^2
                ac.para[iaCL, ipclimb1+1:ipdescentn-1, 2] .=
                    weight_N / (dynamic_pressure_Pa * ac.wing.layout.S)

                if !fly_dispersion_mission!(ac, duration_s, settings;
                    match_cruise = at_target, climb_power)
                    reason = "dispersion cruise duration/range did not converge at $step_altitude_ft ft"
                    break
                end
            end
        catch err
            if mission_numerical_failure(err)
                engine_converged = false
                detail = first(split(sprint(showerror, err), '\n'))
                reason = "mission numerical failure at $step_altitude_ft ft: $detail"
                break
            end
            rethrow()
        end

        # Idle descent convergence does not determine climb or cruise feasibility.
        engine_converged = sum(ac.pare[ieConvFail, 1:ipcruisen, 2]) == 0.0
        if !engine_converged
            failed_points = findall(!iszero, ac.pare[ieConvFail, :, 2])
            reason = "engine convergence constraint at $step_altitude_ft ft, points $failed_points"
            break
        end
        if !at_target && !haskey(workspace.warm_starts, step_altitude_ft)
            workspace.warm_starts[step_altitude_ft] = mission_state(ac)
        end
        reached_altitude_ft = step_altitude_ft
        mission_completed = at_target
        fuel_N = ac.parm[imWfuel, 2]
        wto_N = bow_N + package.tank.total_payload_lb * lbf_to_N + fuel_N
        fuel_lb = weight_lb(fuel_N)
        toc_roc_fpm = ac.para[iaROC, ipclimbn, 2]
        cruise_cl = ac.para[iaCL, ipcruise1, 2]
        cruise_cd = ac.para[iaCD, ipcruise1, 2]
        cruise_tsfc_lb_lbf_hr = ac.pare[ieTSFC, ipcruise1, 2] * 3600.0
        mtow_margin_lb = weight_lb(base.parg[igWMTO] - wto_N)
        cruise_range_m = ac.para[iaRange, ipcruisen, 2] -
            ac.para[iaRange, ipcruise1, 2]
        total_range_nmi = ac.parm[imRange, 2] / nmi_to_m
        mission_duration_s = ac.para[iatime, ipdescentn, 2]
        cruise_duration_s = ac.para[iatime, ipcruisen, 2] - ac.para[iatime, ipcruise1, 2]
        performance = ceiling_performance(ac)
        total_thrust_available_lbf = performance.total_thrust_available_lbf
        drag_lbf = performance.drag_lbf
    end

    if !at_target && !isempty(reason)
        # Retry the requested altitude from the initial mission state.
        direct = evaluate_mission(workspace, altitude_ft; minimum_roc_fpm, use_warm_start=false)
        return direct.feasible ? direct :
            merge(direct, (; reason = "warm start failed: $reason; direct solve: $(direct.reason)"))
    end

    if mission_completed && so2_payload_lb > 0.0
        try
            # This auxiliary mission supplies cruise burn, CL/CD, and TSFC.
            # Keep full-payload climb/descent burn and full-payload ROC/thrust.
            # The full-payload mission's fuel load is retained for that check.
            full_cruise_fuel_N = cruise_fuel_N(ac)
            # Full-payload metrics are already saved; reuse this aircraft for cruise.
            average = ac
            average.parm[imWpay, 2] =
                (package.tank.tank_mass_lb + 0.5 * so2_payload_lb) * lbf_to_N
            matched = fly_dispersion_mission!(average, duration_s, settings; climb_power)
            engine_converged = sum(average.pare[ieConvFail, 1:ipcruisen, 2]) == 0.0
            average_cruise_fuel_N = cruise_fuel_N(average)
            if !matched || !engine_converged ||
                    !all(isfinite, (full_cruise_fuel_N, average_cruise_fuel_N)) ||
                    min(full_cruise_fuel_N, average_cruise_fuel_N) < 0.0
                mission_completed = false
                reason = "average-payload cruise calculation did not converge"
            else
                # TASOPT reserves are a fraction of total mission burn.
                fuel_N += (average_cruise_fuel_N - full_cruise_fuel_N) *
                    (1.0 + settings.fuel_reserve_fraction)
                fuel_lb = weight_lb(fuel_N)
                wto_N = bow_N + package.tank.total_payload_lb * lbf_to_N + fuel_N
                mtow_margin_lb = weight_lb(base.parg[igWMTO] - wto_N)
                average_range_m = average.para[iaRange, ipcruisen, 2] -
                    average.para[iaRange, ipcruise1, 2]
                total_range_nmi += (average_range_m - cruise_range_m) / nmi_to_m
                cruise_range_m = average_range_m
                average_cruise_duration_s = average.para[iatime, ipcruisen, 2] -
                    average.para[iatime, ipcruise1, 2]
                mission_duration_s += average_cruise_duration_s - cruise_duration_s
                cruise_duration_s = average_cruise_duration_s
                cruise_cl = average.para[iaCL, ipcruise1, 2]
                cruise_cd = average.para[iaCD, ipcruise1, 2]
                cruise_tsfc_lb_lbf_hr = average.pare[ieTSFC, ipcruise1, 2] * 3600.0
            end
        catch err
            if mission_numerical_failure(err)
                mission_completed = false
                reason = "average-payload cruise numerical failure: " *
                    first(split(sprint(showerror, err), '\n'))
            else
                rethrow()
            end
        end
    end

    feasible = mission_feasible((; mission_completed, engine_converged, fuel_lb,
        toc_roc_fpm, cruise_cl, mtow_margin_lb, cruise_range_m), base, settings, minimum_roc_fpm)

    return (; feasible, payload_feasible = true,
        reason = feasible ? "" : isempty(reason) ?
            "fuel, MTOW, ROC, or engine convergence constraint" : reason,
        fuel_lb, toc_roc_fpm, cruise_cl, cruise_cd, cruise_tsfc_lb_lbf_hr, mtow_margin_lb,
        total_thrust_available_lbf, drag_lbf,
        cruise_range_m, fuel_N, takeoff_weight_N = wto_N,
        total_range_nmi, mission_duration_s, cruise_duration_s, reached_altitude_ft,
        mission_completed, engine_converged, package)
end

"""Own all cached states/results for exactly one aircraft, payload, Mach, and case."""
function mission_evaluator(base, payload_lb, mach, settings;
        package=payload_package(base, payload_lb, settings), climb_power=settings.climb_power)
    workspace = mission_workspace(base, payload_lb, mach, settings; package, climb_power)
    first_result = evaluate_mission(workspace, settings.altitude_lower_ft)
    results = Dict(settings.altitude_lower_ft => first_result)
    function evaluate(altitude_ft; minimum_roc_fpm=settings.minimum_roc_fpm)
        result = get!(results, altitude_ft) do
            evaluate_mission(workspace, altitude_ft)
        end
        minimum_roc_fpm == settings.minimum_roc_fpm && return result
        feasible = mission_feasible(result, base, settings, minimum_roc_fpm)
        return merge(result, (; feasible, reason=feasible ? "" : result.reason))
    end
    return evaluate
end

"""Evaluate specific excess power at the common fixed-altitude reference condition."""
function evaluate_specific_excess_power(base, payload_lb, mach, settings::Settings)
    result = evaluate_mission(
        base,
        payload_lb,
        mach,
        settings.ps_altitude_ft;
        settings,
        minimum_roc_fpm = -Inf,
    )
    # TASOPT reports specific excess power here as climb rate in ft/min.
    return (; feasible = result.feasible, ps_fpm = result.toc_roc_fpm, result)
end

function evaluate_specific_excess_power(evaluate, settings::Settings)
    result = evaluate(settings.ps_altitude_ft; minimum_roc_fpm=-Inf)
    return (; feasible=result.feasible, ps_fpm=result.toc_roc_fpm, result)
end

"""Probe from the search limit down, then refine the highest feasible bracket."""
function find_service_ceiling(base, payload_lb, mach, settings::Settings)
    return find_service_ceiling(mission_evaluator(base, payload_lb, mach, settings), settings)
end

function find_service_ceiling(evaluate, settings::Settings)
    ceiling_feasible(result) = settings.ceiling_requires_mission_feasibility ?
        result.feasible :
        result.payload_feasible && result.mission_completed &&
        result.engine_converged && isfinite(result.toc_roc_fpm) &&
        result.toc_roc_fpm >= settings.minimum_roc_fpm

    lower = settings.altitude_lower_ft
    limit = settings.altitude_search_limit_ft
    initial_upper = clamp(settings.altitude_initial_upper_ft, lower, limit)
    probes = sort!(union(lower:5_000.0:limit, [initial_upper, limit]); rev=true)

    low = high = limit
    best = limit_result = evaluate(limit)
    for altitude_ft in Iterators.drop(probes, 1)
        ceiling_feasible(best) && break
        high, low = low, altitude_ft
        best = evaluate(low)
    end
    ceiling_feasible(best) || return (; altitude_ft = NaN, result = limit_result)

    while high - low > settings.altitude_tolerance_ft
        altitude_ft = 0.5 * (low + high)
        trial = evaluate(altitude_ft)
        if ceiling_feasible(trial)
            low, best = altitude_ft, trial
        else
            high = altitude_ft
        end
    end
    return (; altitude_ft = low, result = best)
end

function prepare_sweep(
    configuration::Symbol;
    payload_values_lb = nothing,
    mach_values = nothing,
    settings::Settings = Settings(),
    model_directory = nothing,
)
    isnothing(payload_values_lb) && error("Provide a payload grid in run_sad_sizing.jl.")
    isnothing(mach_values) && error("Provide a Mach grid in run_sad_sizing.jl.")
    WorkflowPaths.check_altitude_range(0.0, settings.altitude_search_limit_ft * ft_to_m)
    config = active_configuration(configuration; model_directory)
    climb_power = settings.climb_power
    if isnothing(climb_power) && configuration === :wing_optimized
        climb_power = (1.0, 0.0)
    end
    model_sha256 = bytes2hex(open(sha256, config.input_file))
    base = ensure_off_design_mission!(TASOPT.quickload_aircraft(config.input_file))
    config = resolve_configuration_title(config, base)
    base.is_sized[1] ||
        error("$(config.input_file) is not sized; this sweep intentionally performs no sizing.")
    base.parg[igfreserve] = settings.fuel_reserve_fraction

    payload_lb = Float64.(collect(payload_values_lb))
    mach = Float64.(collect(mach_values))
    isempty(payload_lb) && error("Provide at least one payload value.")
    isempty(mach) && error("Provide at least one Mach value.")
    issorted(payload_lb) || error("payload_values_lb must be in ascending order.")
    all((settings.payload_min_lb .<= payload_lb) .& (payload_lb .<= settings.payload_max_lb)) ||
        error("payload_values_lb lies outside the configured payload limits.")
    all((settings.mach_min .<= mach) .& (mach .<= settings.mach_max)) ||
        error("mach_values lies outside the configured Mach limits.")
    payload_packages = [payload_package(base, payload, settings) for payload in payload_lb]
    println("$(config.title) SO2 payload / Mach service-ceiling sweep")
    @printf("  SO2 payload: %.0f to %.0f lb\n", first(payload_lb), last(payload_lb))
    @printf("  Mach: M%.2f to M%.2f\n", first(mach), last(mach))
    @printf("  Mission: SO2 dispersion at %.2f kg/s, %.0f%% fuel reserve, ROC >= %.0f ft/min\n",
        settings.dispersion_rate_kg_s, 100 * settings.fuel_reserve_fraction,
        settings.minimum_roc_fpm)
    println("  Full-payload climb/ceiling; half SO2 plus full tank for cruise fuel")
    if !isnothing(climb_power)
        println("  Climb turbine-temperature fractions (bottom, top) = $climb_power")
    end
    config.model in (:phase25_grob,:phase3) &&
        println("  CSV approximation: nearest valid thrust/fuel for gaps; unavailable thrust is capped.")
    @printf("  Specific-excess-power reference altitude: %.0f ft\n",
        settings.ps_altitude_ft)

    return (; config, model_sha256, base, settings, climb_power, payload_lb, mach, payload_packages,
        atmosphere=WorkflowPaths.ACTIVE_CASE[], results_dir=WorkflowPaths.RESULTS_DIRECTORY[],
        root=WorkflowPaths.result_root())
end

function activate_sweep!(sweep)
    WorkflowPaths.ACTIVE_CASE[] = sweep.atmosphere
    WorkflowPaths.RESULTS_DIRECTORY[] = sweep.results_dir
    return nothing
end

function try_point(f, sweep, mach, payload_lb, quantity)
    try
        return f()
    catch err
        err isa Union{InterruptException,OutOfMemoryError,StackOverflowError} && rethrow()
        location = "$(sweep.atmosphere.latitude)/$(sweep.atmosphere.scenario), $(sweep.config.model)"
        @warn "Payload/Mach $quantity failed; leaving NaN" location mach payload_lb error=sprint(showerror, err)
        return nothing
    end
end

"""Compute one Mach column without writing any files."""
function run_column(sweep, current_mach)
    activate_sweep!(sweep)
    (; config, base, settings, climb_power, payload_lb, payload_packages, atmosphere) = sweep
    @printf("  [%s/%s, %s] Mach %.2f\n", atmosphere.latitude,
        atmosphere.scenario, config.model, current_mach)
    rejected = findfirst(package -> !package.feasible, payload_packages)
    last_payload = isnothing(rejected) ? length(payload_lb) : rejected - 1
    column = map(1:last_payload) do i
        payload, package = payload_lb[i], payload_packages[i]
        ceiling = try_point(sweep, current_mach, payload, "ceiling") do
            evaluate = mission_evaluator(base, payload, current_mach, settings; package, climb_power)
            return (; evaluate, outcome=find_service_ceiling(evaluate, settings))
        end
        isnothing(ceiling) && return nothing
        outcome = ceiling.outcome
        if isfinite(outcome.altitude_ft)
            @printf("  M%.2f, SO2 %6.0f lb + tank %6.1f lb -> %6.0f ft, CL %.3f\n",
                current_mach, payload, package.tank.tank_mass_lb,
                outcome.altitude_ft, outcome.result.cruise_cl)
        else
            @printf("  M%.2f, SO2 %6.0f lb -> ceiling unavailable: %s\n",
                current_mach, payload, outcome.result.reason)
        end
        ps_outcome = try_point(sweep, current_mach, payload, "Ps") do
            evaluate_specific_excess_power(ceiling.evaluate, settings)
        end
        if !isnothing(ps_outcome) && ps_outcome.feasible
            @printf("      Ps at %.0f ft: %7.1f ft/min\n", settings.ps_altitude_ft, ps_outcome.ps_fpm)
        else
            @printf("      Ps at %.0f ft: infeasible\n", settings.ps_altitude_ft)
        end
        return (; outcome, ps_outcome)
    end
    if !isnothing(rejected)
        @printf("  M%.2f, SO2 %6.0f lb -> rejected: %s\n", current_mach,
            payload_lb[rejected], payload_packages[rejected].reason)
    end
    return column
end

"""Assemble Mach columns in grid order and write one complete sweep CSV."""
function finish_sweep(sweep, columns)
    activate_sweep!(sweep)
    (; config, model_sha256, base, settings, payload_lb, mach, payload_packages) = sweep
    structural_payload_limit_lb = weight_lb(base.parg[igWpaymax])
    tank_mass_lb = [package.tank.tank_mass_lb for package in payload_packages]
    total_payload_lb = [package.tank.total_payload_lb for package in payload_packages]
    tank_installed_diameter_m = [package.tank.installed_diameter_m for package in payload_packages]
    tank_installed_length_m = [package.tank.installed_length_m for package in payload_packages]
    payload_package_feasible = [package.feasible for package in payload_packages]
    ceiling_ft = fill(NaN, length(mach), length(payload_lb))
    cruise_cl = fill(NaN, length(mach), length(payload_lb))
    cruise_cd = fill(NaN, length(mach), length(payload_lb))
    cruise_tsfc_lb_lbf_hr = fill(NaN, length(mach), length(payload_lb))
    specific_excess_power_fpm = fill(NaN, length(mach), length(payload_lb))
    ceiling_takeoff_weight_lb = fill(NaN, length(mach), length(payload_lb))
    ceiling_fuel_lb = fill(NaN, length(mach), length(payload_lb))
    ceiling_mtow_margin_lb = fill(NaN, length(mach), length(payload_lb))
    ceiling_toc_roc_fpm = fill(NaN, length(mach), length(payload_lb))
    ceiling_total_range_nmi = fill(NaN, length(mach), length(payload_lb))
    ceiling_cruise_range_nmi = fill(NaN, length(mach), length(payload_lb))
    ceiling_mission_duration_s = fill(NaN, length(mach), length(payload_lb))
    ceiling_cruise_duration_s = fill(NaN, length(mach), length(payload_lb))
    ceiling_thrust_lbf = fill(NaN, length(mach), length(payload_lb))
    ceiling_drag_lbf = fill(NaN, length(mach), length(payload_lb))
    for (j, column) in pairs(columns)
        for (i, point) in pairs(column)
            isnothing(point) && continue
            (; outcome, ps_outcome) = point
            ceiling_ft[j, i] = outcome.altitude_ft
            if isfinite(outcome.altitude_ft)
                cruise_cl[j, i] = outcome.result.cruise_cl
                cruise_cd[j, i] = outcome.result.cruise_cd
                cruise_tsfc_lb_lbf_hr[j, i] = outcome.result.cruise_tsfc_lb_lbf_hr
                ceiling_takeoff_weight_lb[j, i] = weight_lb(outcome.result.takeoff_weight_N)
                ceiling_fuel_lb[j, i] = outcome.result.fuel_lb
                ceiling_mtow_margin_lb[j, i] = outcome.result.mtow_margin_lb
                ceiling_toc_roc_fpm[j, i] = outcome.result.toc_roc_fpm
                ceiling_total_range_nmi[j, i] = outcome.result.total_range_nmi
                ceiling_cruise_range_nmi[j, i] = outcome.result.cruise_range_m / nmi_to_m
                ceiling_mission_duration_s[j, i] = outcome.result.mission_duration_s
                ceiling_cruise_duration_s[j, i] = outcome.result.cruise_duration_s
                ceiling_thrust_lbf[j, i] = outcome.result.total_thrust_available_lbf
                ceiling_drag_lbf[j, i] = outcome.result.drag_lbf
            end
            if !isnothing(ps_outcome) && ps_outcome.feasible
                specific_excess_power_fpm[j, i] = ps_outcome.ps_fpm
            end
        end
    end

    data_path = save_sweep_data_csv(
        config.model,
        config,
        payload_lb,
        mach,
        ceiling_ft,
        cruise_cl,
        cruise_cd,
        cruise_tsfc_lb_lbf_hr,
        specific_excess_power_fpm,
        ceiling_takeoff_weight_lb,
        ceiling_fuel_lb,
        ceiling_mtow_margin_lb,
        ceiling_toc_roc_fpm,
        ceiling_total_range_nmi,
        ceiling_cruise_range_nmi,
        ceiling_mission_duration_s,
        ceiling_cruise_duration_s,
        ceiling_thrust_lbf,
        ceiling_drag_lbf,
        payload_packages;
        model_sha256,
        structural_payload_limit_lb,
        settings,
        payload_grid_mode = "configured",
        mach_grid_mode = "configured",
    )
    println("Saved sweep data to: $data_path")
    return (; payload_lb, so2_payload_lb = payload_lb, mach, ceiling_ft, cruise_cl, cruise_cd,
        cruise_tsfc_lb_lbf_hr,
        specific_excess_power_fpm, ceiling_takeoff_weight_lb, ceiling_fuel_lb, ceiling_mtow_margin_lb,
        ceiling_toc_roc_fpm, ceiling_total_range_nmi, ceiling_cruise_range_nmi,
        ceiling_mission_duration_s, ceiling_cruise_duration_s,
        ceiling_thrust_lbf, ceiling_drag_lbf,
        tank_mass_lb, total_payload_lb,
        tank_installed_diameter_m, tank_installed_length_m,
        payload_package_feasible, data_path)
end

function run(configuration::Symbol; payload_values_lb=nothing, mach_values=nothing,
        settings::Settings=Settings())
    sweep = prepare_sweep(configuration; payload_values_lb, mach_values, settings)
    columns = map(current_mach -> run_column(sweep, current_mach), sweep.mach)
    return finish_sweep(sweep, columns)
end

"""Run the common grid for every presentation configuration."""
function run_all(
    configurations;
    payload_values_lb = nothing,
    mach_values = nothing,
    settings::Settings = Settings(),
)
    results = Dict{Symbol,Any}()
    for configuration in configurations
        results[configuration] = run(
            configuration;
            payload_values_lb,
            mach_values,
            settings,
        )
    end
    return results
end

end
