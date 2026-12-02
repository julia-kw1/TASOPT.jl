module Phase25Optimizer

using TASOPT, NLopt, Printf, Logging, CSV, TOML
using ..WorkflowPaths
using ..SO2Payload
using ..AirframeChanges: structural_materials
import ..GrobInstallation
import ..GrobInstallation.CSVEngine
include(TASOPT.__TASOPTindices__)
export run, save_design_input

function merge_fields!(data, values)
    for (key, value) in values
        if value isa AbstractDict && haskey(data, key) && data[key] isa AbstractDict
            merge_fields!(data[key], value)
        else
            data[key] = value
        end
    end
    return data
end

function save_design_input(ac, x, template, path, lpc_pr, m2, m25)
    data = TOML.parsefile(template)
    donor_weight_model = data["Propulsion"]["Weight"]["weight_model"]
    save_aircraft_model(ac, path)
    merge_fields!(data, TOML.parsefile(path))
    # Operating cruise values differ from the nominal cycle after payload release.
    cruise = data["Mission"]["Cruise"]
    cruise["cruise_CL"], cruise["cruise_alt"], cruise["cruise_mach"] = x[1], x[4]*ft_to_m, x[18]
    data["Mission"]["payload"] = SO2Payload.size_tank(x[24]).total_payload_lb*lbf_to_N
    data["Mission"]["max_payload"] = data["Mission"]["payload"]
    data["Sizing"]["initial_mtow_lb"] = ac.parg[igWMTO] / lbf_to_N
    data["Wing"]["Aero"]["Climb"]["cls_clo"] = x[9]
    data["Wing"]["Aero"]["Climb"]["clt_clo"] = x[10]
    propulsion = data["Propulsion"]
    propulsion["Weight"]["weight_model"] = donor_weight_model
    propulsion["Tt4_cruise"], propulsion["Tt4_takeoff"] = x[19], x[20]
    propulsion["Tt4_frac_bottom_of_climb"] = (x[20]-x[25])/(x[20]-x[19])
    propulsion["Tt4_frac_top_of_climb"] = (x[20]-x[26])/(x[20]-x[19])
    turbo = propulsion["Turbomachinery"]
    turbo["OPR"], turbo["Fan_PR"], turbo["BPR"] = lpc_pr*x[21], x[22], x[23]
    turbo["LPC_PR"], turbo["M2"], turbo["M25"] = lpc_pr, m2, m25
    if haskey(data, "Landing_gear")
        merge!(data["LandingGear"], pop!(data, "Landing_gear"))
    end
    data["Aircraft Description"]["is_sized"] = [false]
    open(path, "w") do io
        println(io, "# Nominal Phase 2.5 design input; operating performance is in the quicksave.")
        TOML.print(io, data; sorted=true)
    end
    return path
end

function run(; maxeval=500, sizing_iterations=80, dispersion_kg_s=0.5, cruise_distance_factor=1.5, engine_failure_penalty=1.0e6,
        input=WorkflowPaths.require_model(:phase25_input))
    atmosphere = WorkflowPaths.atmos_profile()
    output_dir = dirname(WorkflowPaths.model_path(:phase25))
    ac_base = read_aircraft_model(input; templatefile=input)
    deck = CSVEngine.load_deck(GrobInstallation.DECK)
    hardware = GrobInstallation.installed_hardware(ac_base)
    base_model = ac_base.engine.model
    empty!(ac_base.engine.heat_exchangers)
    ac_base.parg[igWHXs] = 0.0
    ac_base.engine = TASOPT.engine.Engine(TASOPT.engine.TurbofanModel(base_model.model_name,
        base_model.enginecalc!, "fixed_installed", hardware, base_model.has_BLI_cores),
        ac_base.engine.data, ac_base.engine.heat_exchangers)
    sizing = TOML.parsefile(input)["Sizing"]
    initial_mtow_N = sizing["initial_mtow_lb"] * lbf_to_N
    for material in unique(structural_materials(ac_base))
        material.ρ *= sizing["structural_density_factor"]
    end
    if atmosphere === nothing
        for im in axes(ac_base.parm, 2)
            ac_base.parm[imT0TO, im] = TASOPT.atmos(ac_base.parm[imaltTO, im] / 1000, 0.0)[1]
        end
    end
    base_length = ac_base.fuselage.layout.x_end
    design_lpc_pr = ac_base.pare[iepilc, ipcruise1, 1]
    design_M2 = ac_base.pare[ieM2, ipcruise1, 1]
    design_M25 = ac_base.pare[ieM25, ipcruise1, 1]

    history = NamedTuple[]
    best = nothing
    best_score = Inf
    iter = 0

    # Objective: copy the baseline, apply x, size the aircraft, then add penalties.
    function obj(x, grad)
        best !== nothing && x == best.x && return best_score
        iter += 1
        ac = deepcopy(ac_base)
        wing, ht, vt, fuse = ac.wing, ac.htail, ac.vtail, ac.fuselage
        altitude_ft, payload_lb = x[4], x[24]
        release_s = payload_lb * SO2Payload.LB_TO_KG / dispersion_kg_s
        # Existing half-SO2 approximation covers symmetric transit + release.
        cruise_s = cruise_distance_factor * release_s
        tank = SO2Payload.size_tank(payload_lb)
        carried_N = tank.total_payload_lb * lbf_to_N
        ac.parm[imWpay, 1] = ac.parg[igWpay] = ac.parg[igWpaymax] = carried_N

        # Fuselage: scale longitudinal stations; width is an exterior diameter.
        layout = fuse.layout
        length_scale = x[11] * ft_to_m / base_length
        for field in (:x_pressure_shell_fwd, :x_pressure_shell_aft, :x_start_cylinder,
                :x_end_cylinder, :x_cone_end, :x_end)
            setfield!(layout, field, getfield(layout, field) * length_scale)
        end
        layout.l_cabin_cylinder = layout.x_end_cylinder - layout.x_start_cylinder
        layout.cross_section.radius = x[12] * ft_to_m / 2
        for weight in (fuse.fixed, fuse.APU, fuse.HPE_sys, ac.landing_gear.nose_gear.weight)
            weight.r = [weight.r[1] * length_scale, weight.r[2], weight.r[3]]
        end

        # As in v3, optimize CL and AR; TASOPT sizes area, span and chords.
        wing.layout.AR, wing.layout.sweep = x[2], x[3]
        wing.layout.root_span = x[12] * ft_to_m
        wing.layout.z = layout.radius
        wing.layout.box_x = x[13] * layout.x_end
        wing.inboard.λ, wing.outboard.λ = x[5], x[6]
        wing.inboard.cross_section.thickness_to_chord = x[7]
        wing.outboard.cross_section.thickness_to_chord = x[8]
        ac.parg[igxeng] = wing.layout.box_x - 1.0
        ac.parg[igdxeng2wbox] = wing.layout.box_x - ac.parg[igxeng]
        ac.parg[igyeng] = layout.radius + 1.5
        ac.parg[igCMVf1] *= length_scale * (layout.radius / ac_base.fuselage.layout.radius)^2

        # T-tail: keep the horizontal tail attached to the fin tip.
        ht.volume, ht.layout.AR = x[14], x[15]
        vt.volume, vt.layout.AR = x[16], x[17]
        vt.layout.sweep = 0.0 # Straight fin keeps the tail attachment x fixed as it sizes.
        vt.layout.box_x = 0.87layout.x_end
        ht.layout.box_x = vt.layout.box_x
        for tail in (ht, vt)
            tail.layout.root_span = 0.0
        end

        # Flight conditions and cycle variables, in the same order as e175_opt_v3.
        ac.para[iaalt, ipclimbn:ipcruisen, 1] .= altitude_ft * ft_to_m
        ac.para[iaMach, ipclimbn:ipdescent1, 1] .= x[18]
        ac.para[iaCL, ipclimb2:ipdescent4, 1] .= x[1]
        ac.para[iarcls, ipclimb2:ipdescent4, 1] .= x[9]
        ac.para[iarclt, ipclimb2:ipdescent4, 1] .= x[10]
        ac.pare[ieTt4, :, 1] .= x[19]
        ac.pare[ieTt4, ipstatic:ipclimbn, 1] .= x[20]
        ac.pare[iepihc, :, 1] .= x[21]
        ac.pare[iepif, :, 1] .= x[22]
        ac.pare[ieBPR, :, 1] .= x[23]
        # Flat-rated takeoff and altitude climb have separate temperature settings.
        ac.pare[ieConvFail, :, 1] .= 0.0

        # Catch engine failures at the call itself, before another call resets its flag.
        engine_failed = Ref(false)
        model = ac.engine.model
        calculate! = function (trial, case, im, ip, initialize, iteration=0)
            body = trial.fuselage.layout
            # Local upper surface, using TASOPT's aft-fuselage contour.
            tail_fraction = clamp((trial.vtail.layout.box_x - body.x_end_cylinder) /
                (body.x_end - body.x_end_cylinder), 0.0, 1.0)
            trial.vtail.layout.z = body.radius * (1 - tail_fraction^body.tail_radius)
            trial.htail.layout.z = trial.vtail.layout.z + trial.vtail.layout.span
            if case == "design"
                trial.pare[ieTt4, ip, im] = x[19]
                trial.pare[iepihc, ip, im] = x[21]
                trial.pare[iepif, ip, im] = x[22]
                trial.pare[ieBPR, ip, im] = x[23]
                trial.pare[iepilc, ip, im] = design_lpc_pr
                trial.pare[ieM2, ip, im] = design_M2
                trial.pare[ieM25, ip, im] = design_M25
            end
            # Start each solve from the nearest available operating point.
            reference = case == "cooling_sizing" ? ipclimb1 : ip == ipstatic ? iprotate : ip-1
            if case == "cooling_sizing" || (case == "off_design" && ip != ipclimb1)
                for state in (ieM2, ieM25, iemcore, iembf, iemblc, iembhc, iepif, iepilc, iepihc, iept5)
                    trial.pare[state, ip, im] = trial.pare[state, reference, im]
                end
                ip > ipclimbn && (trial.pare[ieTt4, ip, im] = trial.pare[ieTt4, ip-1, im])
                initialize = false
            end
            try
                if case == "cooling_sizing"
                    # Size cooling for both the takeoff and high-altitude ratings.
                    TASOPT.engine.tfwrap!(trial, case, im, ip, initialize, iteration)
                    trial.pare[ieConvFail,ip,im] == 0 || error("Takeoff cooling calculation did not converge")
                    rows = ieepsc1:ieepsc1+TASOPT.ncrowx-1
                    takeoff_cooling = copy(trial.pare[rows, ip, im])
                    trial.pare[ieTmet1:ieTmet1+TASOPT.ncrowx-1, ipclimbn, im] .= trial.parg[igTmetal]
                    TASOPT.engine.tfwrap!(trial, case, im, ipclimbn, false, iteration)
                    trial.pare[ieConvFail,ipclimbn,im] == 0 || error("Climb cooling calculation did not converge")
                    cooling = max.(takeoff_cooling, trial.pare[rows, ipclimbn, im])
                    trial.pare[rows, :, im] .= cooling
                    return nothing
                end
                continue_thrust = case == "off_design" && ip >= ipcruise1
                if continue_thrust
                    flight = [ieM0,ieT0,iep0,ierho0,iea0,iemu0,ieu0,ieFe]
                    previous = trial.pare[flight,ip-1,im]
                    target = trial.pare[flight,ip,im]
                end
                for fraction in (continue_thrust ? range(0.,1.;length=12) : (1.,))
                    if continue_thrust
                        trial.pare[flight,ip,im] .= (1-fraction).*previous .+ fraction.*target
                    end
                    TASOPT.engine.tfwrap!(trial,case,im,ip,initialize,iteration)
                    trial.pare[ieConvFail,ip,im] == 0 || error("Engine did not converge at mission point $ip")
                end
            catch err
                err isa InterruptException && rethrow()
                engine_failed[] = true
                rethrow()
            end
        end
        ac.engine = TASOPT.engine.Engine(TASOPT.engine.TurbofanModel(model.model_name,
            calculate!, model.weight_model_name, model.engineweight!, model.has_BLI_cores),
            ac.engine.data, ac.engine.heat_exchangers)

        warnings = IOBuffer()
        failure = ""
        installed = nothing
        try
            abs(x[20]-x[19]) > 1.0 || error("Takeoff/cruise temperature basis is singular")
            ac.parg[igfTt4CL1] = (x[20] - x[25]) / (x[20] - x[19])
            ac.parg[igfTt4CLn] = (x[20] - x[26]) / (x[20] - x[19])
            redirect_stdout(devnull) do
                with_logger(SimpleLogger(warnings, Logging.Warn)) do
                    TASOPT.size_aircraft!(ac; iter=sizing_iterations,
                        printiter=false, atmos_profile=atmosphere, initial_mtow_N,
                        payload_release=(weight_N=payload_lb * lbf_to_N, duration_s=cruise_s))
                    installed = deepcopy(ac)
                    GrobInstallation.evaluate!(installed, deck; so2_lb=payload_lb,
                        cruise_distance_factor, dispersion_kg_s, iterations=sizing_iterations, atmosphere)
                end
            end
        catch err
            err isa InterruptException && rethrow()
            failure = sprint(showerror, err, catch_backtrace())
        end
        warning_text = String(take!(warnings))
        engine_failed[] |= any(!iszero, ac.pare[ieConvFail, :, 1])
        engine_failed[] |= installed !== nothing && any(!iszero, installed.pare[ieConvFail,:,:])
        roc = ac.para[iaROC, ipclimbn, 1]
        fuel = ac.parg[igWfuel]
        capacity = ac.parg[igWfmax] * ac.parg[igrWfmax]
        takeoff_thrust_lb_per_engine = ac.pare[ieFe, iptakeoff, 1] / lbf_to_N
        raw = -payload_lb / 1_000
        metal_max = maximum(ac.pare[ieTmet1:ieTmet1+TASOPT.ncrowx-1, :, 1])
        csv_completed = installed !== nothing && all(installed.is_sized)
        csv_roc = csv_completed ? installed.para[iaROC,ipclimbn,1] : NaN
        tank_fit = SO2Payload.fuselage_fit(ac,tank)

        # Zero means satisfied; positive values are normalized constraint errors.
        # 3,700 lbf/engine applies ONLY at takeoff. Climb/cruise limits use the CSV.
        violations = Dict(
            "TASOPT climb rate"  => max(0.0, (500 - roc) / 500),                 # fpm
            "Maximum span"       => max(0.0, wing.layout.span / (170ft_to_m) - 1),
            "Fuel capacity"      => max(0.0, fuel / capacity - 1),
            "SO2 tank length"    => max(0.0, tank.installed_length_m / tank_fit.cabin_length_m - 1),
            "SO2 tank diameter"  => max(0.0, tank_fit.required_diameter_m / tank_fit.usable_inner_diameter_m - 1),
            "Takeoff thrust"     => max(0.0, takeoff_thrust_lb_per_engine / 3700 - 1),
            "TASOPT metal temp"  => max(0.0, metal_max / ac.parg[igTmetal] - 1),
            "CSV climb rate"     => max(0.0, (500 - csv_roc) / 500),
        )
        sizing_finished = isempty(failure) && !occursin("Reached max iterations", warning_text) && !occursin("Error:", warning_text)
        finite_results = all(isfinite, (roc, csv_roc, fuel, capacity, ac.parg[igWMTO], metal_max))
        physical_weights = capacity > 0 && fuel >= 0 && ac.parg[igWMTO] > carried_N + fuel
        valid = sizing_finished && finite_results && physical_weights && takeoff_thrust_lb_per_engine > 0
        feasible = valid && !engine_failed[] && tank_fit.feasible && maximum(values(violations)) <= 1e-6
        score = if engine_failed[]
            engine_failure_penalty
        elseif !valid
            1.0e6
        elseif !feasible
            1 + 100sum(abs2, values(violations))
        else
            raw
        end
        if feasible && score < best_score
            # NLopt reads tolerances at startup; resume once with ftol enabled.
            best === nothing && iter < maxeval && NLopt.force_stop!(opt)
            best_score = score
            ac.engine = TASOPT.engine.Engine(model, ac.engine.data, ac.engine.heat_exchangers)
            best = (x=copy(x), ac=ac)
        end
        push!(history, (evaluation=iter, altitude_ft=altitude_ft,
            so2_lb=payload_lb, roc_fpm=roc, span_ft=wing.layout.span / ft_to_m,
            fto_lb_per_engine=takeoff_thrust_lb_per_engine, sref_ft2=wing.layout.S / ft_to_m^2,
            mach=x[18], parameters=join(x, ';'), warnings=warning_text,
            metal_max_K=metal_max, engine_weight_lb=ac.parg[igWeng]/lbf_to_N,
            csv_roc_fpm=csv_roc,
            csv_mtow_lb=csv_completed ? installed.parg[igWMTO]/lbf_to_N : NaN,
            csv_fuel_lb=csv_completed ? installed.parg[igWfuel]/lbf_to_N : NaN,
            csv_fto_lb_per_engine=csv_completed ? installed.pare[ieFe,iptakeoff,1]/lbf_to_N : NaN,
            empty_lb=(ac.parg[igWMTO]-fuel-carried_N)/lbf_to_N,
            mtow_lb=ac.parg[igWMTO] / lbf_to_N, fuel_lb=fuel / lbf_to_N,
            release_min=release_s / 60, cruise_min=cruise_s / 60,
            tank_length_ft=tank.installed_length_m/ft_to_m,cabin_length_ft=tank_fit.cabin_length_m/ft_to_m,
            tank_required_diameter_ft=tank_fit.required_diameter_m/ft_to_m,
            cabin_inner_diameter_ft=tank_fit.usable_inner_diameter_m/ft_to_m,
            tank_longitudinal_fit=tank_fit.longitudinal_fit,tank_radial_fit=tank_fit.radial_fit,
            engine_failed=engine_failed[], feasible=feasible, score=score, failure=failure))
        diags_to_print = Dict(
            "Ceiling[ft]" => altitude_ft,
            "FTO[lb/eng]" => ac.pare[ieFe, iptakeoff, 1] / lbf_to_N,
            "MTOW[lb]" => ac.parg[igWMTO] / lbf_to_N,
            "AR" => wing.layout.AR,
            "Sref[ft2]" => wing.layout.S / ft_to_m^2,
            "TSFC[1/hr]" => ac.pare[ieTSFC, ipcruise1, 1] * 3600,
            "SO2[lb]" => payload_lb,
            "CSV ROC[fpm]" => csv_roc,
            "Range[nmi]" => ac.parm[imRange, 1] / nmi_to_m,
        )
        if iter == 1 || iter % 10 == 0
            @printf("%-5s", "Iter")
            for key in keys(diags_to_print)
                @printf("│ %14s", key)
            end
            println()
        end
        @printf("%-5d", iter)
        for (key, val) in diags_to_print
            if key in ("AR", "Sref[ft2]")
                @printf("│ %14.3f", val)
            elseif key == "TSFC[1/hr]"
                @printf("│ %14.4f", val)
            else
                @printf("│ %14.0f", val)
            end
        end
        for (name, value) in violations
            value > 1e-6 && @printf("│ %14s", name * "⚠️")
        end
        engine_failed[] && @printf("│ %14s", "Engine convergence⚠️")
        !valid && !engine_failed[] && @printf("│ %14s", "Sizing validity⚠️")
        println()
        flush(stdout)
        return score
    end

    # Bounds and initial values. Body dimensions/altitude: ft; SO2: lb.
    #       CL   AR sweep altitude λi   λo  t/c_r t/c_s rcls rclt Lfus Dfus xwing
    #       Vh  ARh   Vv ARv Mach Tt4_CR Tt4_TO HPC_PR FPR BPR SO2 climb_Tt4_start/end
    lower = [.30, 8., 0., 66000., .35, .08, .09, .07, .7, .3, 40., 6., .32,
             .5, 3., .03, 1.2, .05, 1200., 1000., 8., 1.25, 1., 1000., 1100., 1550.]
    upper = [1.0, 20., 25., 66000., .95, .65, .18, .16, 1.5, 1.2, 100., 12., .60,
             2., 7., .2, 3., .50, 1650., 1800., 35., 2., 12., 20000., 1500., 2100.]
    # Start from the input aircraft, including its matched geometry and engine cycle.
    wing, ht, vt = ac_base.wing, ac_base.htail, ac_base.vtail
    initial = [ac_base.para[iaCL, ipcruise1, 1], wing.layout.AR, wing.layout.sweep,
        ac_base.para[iaalt, ipcruise1, 1] / ft_to_m, wing.inboard.λ, wing.outboard.λ,
        wing.inboard.cross_section.thickness_to_chord, wing.outboard.cross_section.thickness_to_chord,
        ac_base.para[iarcls, ipclimb2, 1], ac_base.para[iarclt, ipclimb2, 1],
        base_length / ft_to_m, 2ac_base.fuselage.layout.radius / ft_to_m,
        wing.layout.box_x / base_length, ht.volume, ht.layout.AR, vt.volume, vt.layout.AR,
        ac_base.para[iaMach, ipcruise1, 1], ac_base.pare[ieTt4, ipcruise1, 1],
        ac_base.pare[ieTt4, iptakeoff, 1], ac_base.pare[iepihc, ipcruise1, 1],
        ac_base.pare[iepif, ipcruise1, 1], ac_base.pare[ieBPR, ipcruise1, 1],
        ac_base.parm[imWpay, 1] / lbf_to_N / SO2Payload.size_tank(1.0).total_payload_lb,
        ac_base.pare[ieTt4, iptakeoff, 1] * (1-ac_base.parg[igfTt4CL1]) +
            ac_base.pare[ieTt4, ipcruise1, 1] * ac_base.parg[igfTt4CL1],
        ac_base.pare[ieTt4, iptakeoff, 1] * (1-ac_base.parg[igfTt4CLn]) +
            ac_base.pare[ieTt4, ipcruise1, 1] * ac_base.parg[igfTt4CLn]]
    initial_dx = [.03, 1., 1., 150., .03, .03, .005, .005, .05, .05, 2., .2, .02,
                  .1, .3, .01, .15, .015, 30., 30., .5, .03, .3, 250., 30., 30.]
    initial = clamp.(initial, lower, upper)

    # One payload-maximizing search, with altitude enforced as a constraint.
    opt = NLopt.Opt(:LN_NELDERMEAD, length(initial))
    opt.lower_bounds, opt.upper_bounds = lower, upper
    opt.initial_step = initial_dx
    # Search without ftol until a feasible aircraft is found.
    opt.ftol_rel, opt.maxeval = 0.0, maxeval
    opt.min_objective = obj
    println("\nPhase 2.5: maximize SO2 above 66,000 ft; $maxeval evaluations")
    for i in eachindex(initial)
        @printf("x[%2d] = %10.3f [%10.3f, %10.3f]\n", i, initial[i], lower[i], upper[i])
    end
    optf, optx, status = NLopt.optimize(opt, initial)
    if status == :FORCED_STOP && best !== nothing && iter < maxeval
        opt.ftol_rel = 1e-5
        opt.maxeval = maxeval - iter
        optf, optx, status = NLopt.optimize(opt, best.x)
    end
    println("NLopt: $status; objective $optf")

    # Save history and the best FEASIBLE aircraft, without another sizing run.
    mkpath(output_dir)
    history_file = WorkflowPaths.output_path("optimization", "phase25_optimization_history.csv")
    mkpath(dirname(history_file))
    CSV.write(history_file, history)
    if best !== nothing
        save_design_input(best.ac, best.x, input, joinpath(output_dir, "phase25_readable.toml"),
            design_lpc_pr, design_M2, design_M25)
        quicksave_aircraft(best.ac, WorkflowPaths.model_path(:phase25))
        println("Saved feasible Phase 2.5 aircraft to $output_dir")
    else
        println("No feasible aircraft found; history saved, no aircraft exported.")
    end
    return best === nothing ? nothing : best.ac
end

end
