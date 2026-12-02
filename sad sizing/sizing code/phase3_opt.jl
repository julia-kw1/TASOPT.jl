module Phase3Optimizer

using TASOPT, NLopt, Printf, Logging, CSV, TOML
using ..WorkflowPaths
using ..SO2Payload
using ..AirframeChanges: structural_materials
import ..GrobInstallation
import ..GrobInstallation.CSVEngine
include(joinpath(@__DIR__,"phase3_feasibility.jl"))
include(TASOPT.__TASOPTindices__)
export run

function place_engines_ahead_of_wing!(ac, prop_radius_m, clearance_m)
    wing = ac.wing
    layout = wing.layout
    hub_y = abs(ac.parg[igyeng])
    root_y, tip_y = layout.root_span/2, layout.span/2
    inner_y = clamp(hub_y-prop_radius_m,root_y,tip_y)
    outer_y = clamp(hub_y+prop_radius_m,root_y,tip_y)
    break_y = clamp(layout.break_span/2,inner_y,outer_y)
    # The leading edge is linear on each panel and uses the plot's 40%-chord axis.
    offsets = map((inner_y,break_y,outer_y)) do y
        chord = layout.root_chord*TASOPT.structures.normalized_chord(y/tip_y;
            λs=wing.inboard.λ,λt=wing.outboard.λ,ηo=layout.ηo,ηs=layout.ηs)
        (y-root_y)*tand(layout.sweep)-0.4chord
    end
    ac.parg[igdxeng2wbox] = clearance_m-minimum(offsets)
    ac.parg[igxeng] = layout.box_x-ac.parg[igdxeng2wbox]
    return nothing
end

function resolve_input(input)
    input === :last_saved || return input
    saved = WorkflowPaths.model_path(:phase3)
    return isfile(saved) ? saved : WorkflowPaths.require_model(:phase3_input)
end

function load_input(input, atmosphere)
    if endswith(lowercase(input), ".jld2")
        base = TASOPT.quickload_aircraft(input)
        base.is_sized[1] || error("Phase 3 seed is not a sized aircraft: $input")
        ht = base.htail
        return base, base.parg[igWMTO], ht.layout.root_chord*ht.outboard.λ
    end
    base = TASOPT.read_aircraft_model(input; templatefile=input)
    data = TOML.parsefile(input)
    sizing = data["Sizing"]
    initial_mtow_N = sizing["initial_mtow_lb"]*lbf_to_N
    for material in unique(structural_materials(base))
        material.ρ *= sizing["structural_density_factor"]
    end
    TASOPT.set_atmosphere!(base,1; atmos_profile=atmosphere)
    TASOPT.set_ambient_conditions!(base,ipcruise1; atmos_profile=atmosphere)
    q = 0.5base.pare[ierho0,ipcruise1,1]*base.pare[ieu0,ipcruise1,1]^2
    wing, ht, vt = base.wing, base.htail, base.vtail
    TASOPT.set_wing_geometry!(initial_mtow_N,base.para[iaCL,ipcruise1,1],q,wing)
    TASOPT.calculate_centroid_offset!(wing; calc_cma=true)
    ht.layout.S = ht.volume*wing.layout.S*wing.mean_aero_chord/(ht.layout.box_x-wing.layout.x)
    vt.layout.S = vt.volume*wing.layout.S*wing.layout.span/(vt.layout.box_x-wing.layout.x)
    _, double_span = TASOPT.tail_loading!(vt,2vt.layout.S/vt.ntails,1.0; t_fac=2.0)
    vt.layout.span = double_span/2
    tip_chord_m = TASOPT.Distance(data["Stabilizers"]["Htail"]["tip_chord"])
    base.is_sized .= false
    return base, initial_mtow_N, tip_chord_m
end

function run(; maxeval=500, sizing_iterations=80, dispersion_kg_s=0.5,
        cruise_distance_factor=1.5, engine_failure_penalty=1.0e6,
        minimum_altitude_ft=65000.0, maximum_altitude_ft=70000.0,
        maximum_height_ft=27.0,
        minimum_roc_fpm=500.0, minimum_static_margin=0.02, payload_tolerance_lb=25.0,
        minimum_oei_gradient=0.024, tofl_limit_ft=5300.0, obstacle_height_ft=35.0,
        initial_wing_area_ft2=nothing,
        minimum_wing_height_ft=10.0, prop_fuselage_clearance_ft=1.0,
        prop_hub_above_wing_ft=0.5, propeller_radius_ft=9.0,
        engine_ahead_of_le_ft=1.0,
        prop_ground_clearance_ft=1.0, minimum_gear_length_ft=1.0,
        vtail_aft_allowance_ft=0.0,
        input=WorkflowPaths.model_path(:phase3_input))
    atmosphere = WorkflowPaths.atmos_profile()
    input = resolve_input(input)
    base, initial_mtow_N, tip_chord_m = load_input(input,atmosphere)
    println("Phase 3 input: ",input)
    deck = CSVEngine.load_deck(GrobInstallation.DECK)
    GrobInstallation.install!(base, deck; preserve_mtow=false)
    base.parg[ighobst] = obstacle_height_ft*ft_to_m
    base.parg[iglBFmax] = tofl_limit_ft*ft_to_m
    base.htail.SM_min = minimum_static_margin
    base.htail.opt_sizing, base.vtail.opt_sizing = "fixed_Vh", "fixed_Vv"
    # Use TASOPT's gear-weight correlations; the old mass-fraction seed has no counts.
    gear = base.landing_gear
    gear.model = "historical_correlations"
    gear.nose_gear.number_struts, gear.nose_gear.wheels_per_strut = 1, 2
    gear.main_gear.number_struts, gear.main_gear.wheels_per_strut = 2, 2
    gear.main_gear.y_offset_halfspan_fraction = 0.2
    gear.tailstrike_angle, gear.wing_dihedral_angle = deg2rad(10.0), deg2rad(6.0)
    gear.engine_ground_clearance = prop_ground_clearance_ft*ft_to_m
    base_length = base.fuselage.layout.x_end
    hardware = base.engine.model.engineweight!
    history = NamedTuple[]
    best, best_score, iter = nothing, Inf, 0
    place_engines! = ac -> place_engines_ahead_of_wing!(ac,
        propeller_radius_ft*ft_to_m,engine_ahead_of_le_ft*ft_to_m)

    # Copy the seed, apply geometry, size with the FIXED CSV engines, then penalize.
    function objective(x, grad)
        best !== nothing && x == best.x && return best_score
        iter += 1
        ac = deepcopy(base)
        wing, ht, vt, body = ac.wing, ac.htail, ac.vtail, ac.fuselage
        altitude_ft, mach, so2_lb = x[4], x[17], x[1]
        release_s = so2_lb * SO2Payload.LB_TO_KG / dispersion_kg_s
        cruise_s = cruise_distance_factor * release_s
        tank = SO2Payload.size_tank(so2_lb)
        payload_N = tank.total_payload_lb * lbf_to_N
        ac.parm[imWpay,1] = ac.parg[igWpay] = ac.parg[igWpaymax] = payload_N

        # Fuselage length and exterior diameter; scale all longitudinal stations.
        layout = body.layout
        length_scale = x[11]*ft_to_m / base_length
        for field in (:x_pressure_shell_fwd,:x_pressure_shell_aft,:x_start_cylinder,
                :x_end_cylinder,:x_cone_end,:x_end)
            setfield!(layout, field, getfield(layout,field)*length_scale)
        end
        layout.l_cabin_cylinder = layout.x_end_cylinder-layout.x_start_cylinder
        layout.cross_section.radius = x[12]*ft_to_m/2
        for weight in (body.fixed,body.APU,body.HPE_sys,ac.landing_gear.nose_gear.weight)
            weight.r = [weight.r[1]*length_scale,weight.r[2],weight.r[3]]
        end
        ac.parg[igCMVf1] *= length_scale*(layout.radius/base.fuselage.layout.radius)^2

        # Nearly joined roots; retain a 0.12 in gap for TASOPT's root aero panels.
        wing.layout.AR, wing.layout.sweep = x[2], x[3]
        wing.layout.ηs = x[20]
        wing.inboard.λ, wing.outboard.λ = x[5], x[6]
        wing.inboard.cross_section.thickness_to_chord = x[7]
        wing.outboard.cross_section.thickness_to_chord = x[8]
        wing.layout.root_span = 0.01ft_to_m
        wing.layout.z = layout.radius
        wing.layout.box_x = x[13]*layout.x_end
        # Optimize each hub's lateral distance from the aircraft centerline.
        ac.parg[igyeng] = x[23]*ft_to_m
        place_engines!(ac)

        # HT root follows VT tip; HT tip is x[21]. Sizing derives HT taper and AR.
        ht.volume = x[14]
        vt.volume, vt.layout.AR = x[15], x[16]
        vt.outboard.λ = x[22]
        ht.layout.sweep, vt.layout.sweep = x[24], x[25]
        vt.layout.box_x = x[19]*layout.x_end
        # Attach the fin to the upper tailcone surface at its box station.
        fraction = clamp((vt.layout.box_x-layout.x_end_cylinder) /
            (layout.x_end-layout.x_end_cylinder),0.0,1.0)
        tail_taper = layout.opt_tapers_to == "point" ? 1.0 : 0.2
        vt.layout.z = layout.radius*(1-tail_taper*fraction^layout.tail_radius)
        ht.layout.z = vt.layout.z+vt.layout.span
        ht.layout.box_x = vt.layout.box_x+vt.layout.span*tand(vt.layout.sweep)
        ht.layout.root_span = vt.layout.root_span = 0.0
        ac.para[iaalt,ipclimbn:ipcruisen,1] .= altitude_ft*ft_to_m
        ac.para[iaMach,ipclimbn:ipdescent1,1] .= mach
        ac.para[iaCL,ipclimb2:ipdescent4,1] .= x[18]
        ac.para[iarcls,ipclimb2:ipdescent4,1] .= x[9]
        ac.para[iarclt,ipclimb2:ipdescent4,1] .= x[10]
        ac.parg[igfreserve] = 0.05
        ac.pare[ieConvFail,:,:] .= 0.0

        # Only the callback supplies thrust/fuel. No turbofan calculation or sizing.
        model = ac.engine.model
        engine_failed = Ref(false)
        requested_thrust = zeros(iptotal)
        calculate! = function (trial, case, im, ip, initialize, iteration=0)
            fuselage = trial.fuselage.layout
            fraction = clamp((trial.vtail.layout.box_x-fuselage.x_end_cylinder) /
                (fuselage.x_end-fuselage.x_end_cylinder),0.0,1.0)
            tail_taper = fuselage.opt_tapers_to == "point" ? 1.0 : 0.2
            trial.vtail.layout.z = fuselage.radius*(1-tail_taper*fraction^fuselage.tail_radius)
            trial.htail.layout.z = trial.vtail.layout.z+trial.vtail.layout.span
            trial.htail.layout.box_x = trial.vtail.layout.box_x+
                trial.vtail.layout.span*tand(trial.vtail.layout.sweep)
            if case == "design" || (case == "off_design" && ipcruise1 <= ip <= ipcruisen)
                requested_thrust[ip] = trial.pare[ieFe,ip,im]
            end
            try
                model.enginecalc!(trial,case,im,ip,initialize,iteration)
                trial.pare[ieConvFail,ip,im] == 0 || error("CSV engine failed at point $ip")
            catch err
                err isa InterruptException && rethrow()
                engine_failed[] = true
                rethrow()
            end
        end
        ac.engine = TASOPT.engine.Engine(TASOPT.engine.TurbofanModel(model.model_name,
            calculate!,model.weight_model_name,hardware,false),ac.engine.data,ac.engine.heat_exchangers)

        warnings, failure = IOBuffer(), ""
        screening = (oei_gradient=NaN,tofl_ft=NaN,v1_m_s=NaN,v2_m_s=NaN,
            aeo_35ft_ft=NaN,oei_35ft_ft=NaN,accelerate_stop_ft=NaN)
        try
            redirect_stdout(devnull) do
                with_logger(SimpleLogger(warnings,Logging.Warn)) do
                    TASOPT.size_aircraft!(ac; iter=sizing_iterations, initwgt=false, initial_mtow_N,
                        printiter=false, atmos_profile=atmosphere,
                        htail_tip_chord_m=x[21]*ft_to_m,
                        propeller=trial -> begin
                            place_engines!(trial)
                            w = trial.wing
                            w.layout.z = trial.fuselage.layout.radius
                            (radius_m=propeller_radius_ft*ft_to_m,
                                hub_z_m=w.layout.z+prop_hub_above_wing_ft*ft_to_m,
                                minimum_wing_height_m=minimum_wing_height_ft*ft_to_m,
                                minimum_leg_length_m=minimum_gear_length_ft*ft_to_m)
                        end,
                        payload_release=(weight_N=so2_lb*lbf_to_N,duration_s=cruise_s))
                end
            end
            screening = Phase3Feasibility.takeoff(ac,deck;obstacle_height_ft)
        catch err
            err isa Union{InterruptException,MethodError,UndefVarError} && rethrow()
            failure = sprint(showerror,err)
        end
        warning_text = String(take!(warnings))
        engine_failed[] |= any(!iszero,ac.pare[ieConvFail,:,1])
        fuel, mtow = ac.parg[igWfuel], ac.parg[igWMTO]
        capacity = ac.parg[igWfmax]*ac.parg[igrWfmax]
        roc = ac.para[iaROC,ipclimbn,1]
        fto_lb = ac.pare[ieFe,iptakeoff,1]/lbf_to_N
        chord = wing.mean_aero_chord
        points = ipclimb1:ipdescentn
        flight_sm = minimum(ac.para[iaxNP,points,1]-ac.para[iaxCG,points,1])/chord
        sm = min(flight_sm,(ac.parg[igxNP]-ac.parg[igxCGaft])/chord)
        oei_cl, oei_limit = abs(ac.parg[igCLveout]), vt.CL_max
        thrust_error = maximum(max(0.0,(requested_thrust[ip]-ac.pare[ieFe,ip,1]) /
            max(requested_thrust[ip],1.0)) for ip in ipcruise1:ipcruisen)
        supported = CSVEngine.cruise_in_deck(deck,altitude_ft,mach)
        tank_fit = SO2Payload.fuselage_fit(ac,tank)
        fuselage_center_height_ft = (layout.radius+ac.landing_gear.nose_gear.length)/ft_to_m
        wing_height_ft = fuselage_center_height_ft+wing.layout.z/ft_to_m
        prop_hub_z_ft = wing.layout.z/ft_to_m+prop_hub_above_wing_ft
        prop_hub_height_ft = fuselage_center_height_ft+prop_hub_z_ft
        # Overall level-aircraft envelope above ground, including surface thickness.
        stations = (wing.layout.root_span,wing.layout.break_span,wing.layout.span)
        chords = (wing.layout.root_chord,wing.layout.root_chord*wing.inboard.λ,
            wing.layout.root_chord*wing.outboard.λ)
        # Trailing-edge slopes are positive aft. Stations are full spans.
        inboard_te_slope = tand(wing.layout.sweep) + 1.2*(chords[2]-chords[1])/(stations[2]-stations[1])
        outboard_te_slope = tand(wing.layout.sweep) + 1.2*(chords[3]-chords[2])/(stations[3]-stations[2])
        thicknesses = (wing.inboard.cross_section.thickness_to_chord,
            wing.outboard.cross_section.thickness_to_chord,wing.outboard.cross_section.thickness_to_chord)
        wing_top = maximum(wing.layout.z+(b-wing.layout.root_span)/2*tan(gear.wing_dihedral_angle)+c*t/2
            for (b,c,t) in zip(stations,chords,thicknesses))
        htail_top = ht.layout.z+ht.layout.root_chord*max(1,ht.outboard.λ)*ht.outboard.cross_section.thickness_to_chord/2
        height_ft = fuselage_center_height_ft+max(layout.radius,wing_top,htail_top,
            prop_hub_z_ft*ft_to_m+max(propeller_radius_ft*ft_to_m,ac.parg[igdfan]/2))/ft_to_m
        engine_y_ft = abs(ac.parg[igyeng])/ft_to_m
        prop_fuselage_gap_ft = engine_y_ft-layout.radius/ft_to_m-propeller_radius_ft
        # Tail box axis is at 40% chord, matching TASOPT's planform convention.
        vtail_tip_chord = vt.layout.root_chord*vt.outboard.λ
        vtail_root_aft_x = vt.layout.box_x+0.6vt.layout.root_chord
        vtail_aft_x = vt.layout.box_x+max(0.6vt.layout.root_chord,
            vt.layout.span*tand(vt.layout.sweep)+0.6vtail_tip_chord)

        # Bounds already enforce altitude, minimum SO2 and fuselage diameter.
        violations = Dict(
            "Climb >=$minimum_roc_fpm fpm" => max(0.0,1-roc/minimum_roc_fpm),
            "Span <=170 ft"        => max(0.0,wing.layout.span/(170ft_to_m)-1),
            "Wing TE slopes"       => max(0.0,inboard_te_slope,inboard_te_slope-outboard_te_slope),
            "Height <=$maximum_height_ft ft" => max(0.0,height_ft/maximum_height_ft-1),
            "Wing ground clearance" => max(0.0,1-wing_height_ft/minimum_wing_height_ft),
            "Prop/fuselage gap"    => max(0.0,1-prop_fuselage_gap_ft/prop_fuselage_clearance_ft),
            "Engine within wing"   => max(0.0,2abs(ac.parg[igyeng])/wing.layout.span-1),
            "Prop ground clearance" => max(0.0,1-(prop_hub_height_ft-propeller_radius_ft)/prop_ground_clearance_ft),
            "Fuel capacity"        => max(0.0,fuel/capacity-1),
            "SO2 tank length"      => max(0.0,tank.installed_length_m/tank_fit.cabin_length_m-1),
            "SO2 tank diameter"    => max(0.0,tank_fit.required_diameter_m/tank_fit.usable_inner_diameter_m-1),
            "SM >=$(100minimum_static_margin)%" => max(0.0,1-sm/minimum_static_margin),
            "OEI tail authority"   => max(0.0,oei_cl/oei_limit-1),
            "Vtail root aft limit" => max(0.0,(vtail_root_aft_x-layout.x_end)/ft_to_m-vtail_aft_allowance_ft),
            "Htail AR 3-8"         => max(0.0,3/ht.layout.AR-1,ht.layout.AR/8-1),
            "Htail taper 0.2-1"    => max(0.0,0.2/ht.outboard.λ-1,ht.outboard.λ-1),
            "OEI climb >=$(100minimum_oei_gradient)%" => max(0.0,1-screening.oei_gradient/minimum_oei_gradient),
            "TOFL <=$tofl_limit_ft ft" => max(0.0,screening.tofl_ft/tofl_limit_ft-1),
            "Cruise thrust"        => thrust_error,
            "CSV cruise data"      => supported ? 0.0 : 1.0,
        )
        sized = isempty(failure) && !occursin("Reached max iterations",warning_text) && !occursin("Error:",warning_text)
        finite = all(isfinite,(fuel,capacity,mtow,roc,sm,oei_cl,oei_limit,chord,thrust_error,
            screening.oei_gradient,screening.tofl_ft,height_ft))
        fixed_engine = isapprox(ac.parg[igWeng],hardware.bare_weight_N;rtol=1e-6) &&
            ac.parg[igdfan] == hardware.diameter_m && ac.parg[iglnace] == hardware.length_m
        valid = sized && finite && fixed_engine && capacity > 0 && fuel >= 0 && mtow > payload_N+fuel
        constraint_error = maximum(values(violations))
        feasible = valid && !engine_failed[] && tank_fit.feasible && constraint_error <= 1e-6
        # Every feasible aircraft outranks every infeasible one; reward payload only when feasible.
        score = engine_failed[] ? engine_failure_penalty : !valid ? 1.0e6 :
            feasible ? -so2_lb/1000 : 1+sum(values(violations))
        if feasible && score < best_score
            best === nothing && iter < maxeval && NLopt.force_stop!(opt)
            best_score = score
            ac.engine = TASOPT.engine.Engine(model,ac.engine.data,ac.engine.heat_exchangers)
            best = (;x=copy(x),ac)
        end
        push!(history,(evaluation=iter,so2_lb,altitude_ft,mach,roc_fpm=roc,static_margin=sm,
            oei_cl,oei_limit,span_ft=wing.layout.span/ft_to_m,sref_ft2=wing.layout.S/ft_to_m^2,
            wing_break_fraction=wing.layout.ηs,htail_taper=ht.outboard.λ,vtail_taper=vt.outboard.λ,
            htail_sweep_deg=ht.layout.sweep,vtail_sweep_deg=vt.layout.sweep,
            vtail_aft_overhang_ft=(vtail_aft_x-layout.x_end)/ft_to_m,
            vtail_root_aft_overhang_ft=(vtail_root_aft_x-layout.x_end)/ft_to_m,
            vtail_tip_chord_ft=vtail_tip_chord/ft_to_m,htail_root_chord_ft=ht.layout.root_chord/ft_to_m,
            htail_tip_chord_ft=ht.layout.root_chord*ht.outboard.λ/ft_to_m,htail_ar=ht.layout.AR,
            htail_span_ft=ht.layout.span/ft_to_m,htail_sref_ft2=ht.layout.S/ft_to_m^2,
            wing_z_ft=wing.layout.z/ft_to_m,wing_height_ft,height_ft,engine_y_ft,prop_fuselage_gap_ft,
            prop_hub_z_ft,prop_hub_height_ft,engine_x_ft=ac.parg[igxeng]/ft_to_m,
            nose_gear_length_ft=ac.landing_gear.nose_gear.length/ft_to_m,
            main_gear_length_ft=ac.landing_gear.main_gear.length/ft_to_m,
            gear_weight_lb=(ac.landing_gear.nose_gear.weight.W+ac.landing_gear.main_gear.weight.W)/lbf_to_N,
            mtow_lb=mtow/lbf_to_N,fuel_lb=fuel/lbf_to_N,fto_lb_per_engine=fto_lb,
            engine_weight_lb=ac.parg[igWeng]/lbf_to_N,cruise_thrust_error=thrust_error,
            tank_length_ft=tank.installed_length_m/ft_to_m,cabin_length_ft=tank_fit.cabin_length_m/ft_to_m,
            tank_required_diameter_ft=tank_fit.required_diameter_m/ft_to_m,
            cabin_inner_diameter_ft=tank_fit.usable_inner_diameter_m/ft_to_m,
            tank_longitudinal_fit=tank_fit.longitudinal_fit,tank_radial_fit=tank_fit.radial_fit,
            csv_cruise_supported=supported,parameters=join(x,';'),engine_failed=engine_failed[],
            feasible,score,constraint_error,failure,warnings=warning_text,screening...))

        diags_to_print = Dict("SO2[lb]"=>so2_lb,"Alt[ft]"=>altitude_ft,"Mach"=>mach,
            "MTOW[lb]"=>mtow/lbf_to_N,"Sref[ft2]"=>wing.layout.S/ft_to_m^2,
            "AR"=>wing.layout.AR,
            "FTO[lb/eng]"=>fto_lb,"TSFC[1/hr]"=>3600ac.pare[ieTSFC,ipcruise1,1],
            "Range[nmi]"=>ac.parm[imRange,1]/nmi_to_m)
        if iter == 1 || iter % 10 == 0
            @printf("%-5s","Iter")
            for key in keys(diags_to_print); @printf("│ %13s",key); end
            println()
        end
        @printf("%-5d",iter)
        for (key,value) in diags_to_print
            if key == "TSFC[1/hr]"
                @printf("│ %13.4f",value)
            elseif key in ("Mach","Sref[ft2]","AR","SM[%]","OEI CL","OEI grad[%]")
                @printf("│ %13.3f",value)
            else
                @printf("│ %13.0f",value)
            end
        end
        for (name,violation) in violations; violation > 1e-6 && @printf("│ %s⚠️",name); end
        engine_failed[] && print("│ Engine convergence⚠️")
        !valid && !engine_failed[] && print("│ Sizing validity⚠️")
        println(); flush(stdout)
        return score
    end

    # Payload first so the initial simplex tests payload before geometry.
    #       SO2_lb AR sweep alt_ft λi λo t/c_r t/c_s rcls rclt L_ft D_ft xwing
    #       Vh   Vv  ARv  Mach CL tail_x/L wing_break ht_tip_ft vt_taper engine_y_ft ht_sweep vt_sweep
    lower = [1000.,8.,0.,minimum_altitude_ft,.15,.12,.11,.08,.7,.3,60.,5.8,.3,
             .3,.02,1.0,.05,.30,.75,.15,.25,.15,0.0,0.0,0.0]
    upper = [20000.,22.,25.,maximum_altitude_ft,.95,.65,.18,.16,1.5,1.2,100.,12.,.75,
             4.0,.35,3.,.55,1.1,.98,.45,5.0,1.0,85.0,40.0,30.0]
    wing, ht, vt = base.wing, base.htail, base.vtail
    # Initial design values come from the selected seed.
    initial_cl = base.para[iaCL,ipclimbn,1]
    initial_wing_area_ft2 === nothing || (initial_cl *= wing.layout.S/(initial_wing_area_ft2*ft_to_m^2))
    initial = [base.parm[imWpay,1]/lbf_to_N/SO2Payload.size_tank(1.).total_payload_lb,wing.layout.AR,wing.layout.sweep,
        base.para[iaalt,ipcruise1,1]/ft_to_m,wing.inboard.λ,wing.outboard.λ,
        wing.inboard.cross_section.thickness_to_chord,wing.outboard.cross_section.thickness_to_chord,
        base.para[iarcls,ipclimb2,1],base.para[iarclt,ipclimb2,1],base_length/ft_to_m,
        2base.fuselage.layout.radius/ft_to_m,wing.layout.box_x/base_length,
        ht.volume,vt.volume,vt.layout.AR,
        base.para[iaMach,ipcruise1,1],initial_cl,
        vt.layout.box_x/base_length,wing.layout.ηs,
        tip_chord_m/ft_to_m,vt.outboard.λ,
        max(abs(base.parg[igyeng])/ft_to_m,
            base.fuselage.layout.radius/ft_to_m+propeller_radius_ft+prop_fuselage_clearance_ft),
        ht.layout.sweep,vt.layout.sweep]
    initial = clamp.(initial,lower,upper)
    initial_step = [50.,.7,1.,150.,.02,.02,.005,.005,.03,.03,1.,.1,.01,
                    .05,.005,.1,.01,.02,.01,.04,.25,.05,.5,2.0,2.0]
    opt = NLopt.Opt(:LN_NELDERMEAD,length(initial))
    opt.lower_bounds, opt.upper_bounds = lower, upper
    opt.initial_step = initial_step
    opt.ftol_rel, opt.maxeval = 0.0, maxeval
    opt.min_objective = objective
    println("\nPhase 3: maximize SO2 at $(minimum_altitude_ft)–$(maximum_altitude_ft) ft with fixed CSV engines")
    println("TOFL <= $tofl_limit_ft ft to a $obstacle_height_ft ft screen; OEI gradient >= $(100minimum_oei_gradient)%")
    println(initial_wing_area_ft2 === nothing ? "Initial CL and geometry come from the selected input." :
        "Initial wing-area target: $initial_wing_area_ft2 ft2 (via CL).")
    println("Wing-root chord centerline at fuselage top (z = radius); root gap = 0.12 in.")
    println("Wing height >= $minimum_wing_height_ft ft; prop/skin lateral gap >= $prop_fuselage_clearance_ft ft; gear is resized.")
    println("Propeller hub mount: $prop_hub_above_wing_ft ft above the wing.")
    for i in eachindex(initial)
        @printf("x[%2d] = %10.3f [%10.3f, %10.3f]\n",i,initial[i],lower[i],upper[i])
    end
    optf,optx,status = NLopt.optimize(opt,initial)
    if status == :FORCED_STOP && best !== nothing && iter < maxeval
        opt.ftol_abs, opt.maxeval = payload_tolerance_lb/1000, maxeval-iter
        optf,optx,status = NLopt.optimize(opt,best.x)
    end
    println("NLopt: $status; objective $optf; $iter aircraft evaluations")

    history_file = WorkflowPaths.output_path("optimization","phase3_optimization_history.csv")
    mkpath(dirname(history_file))
    CSV.write(history_file,history)
    open(WorkflowPaths.output_path("optimization","phase3_optimizer_status.toml"),"w") do io
        TOML.print(io,Dict("algorithm"=>"NELDERMEAD","status"=>string(status),"evaluations"=>iter,
            "converged"=>status == :FTOL_REACHED,
            "payload_tolerance_lb"=>payload_tolerance_lb,"feasible_saved"=>best !== nothing,
            "minimum_altitude_ft"=>minimum_altitude_ft,"maximum_height_ft"=>maximum_height_ft);sorted=true)
    end
    if best !== nothing
        ac = best.ac
        ac.name = "Phase 3 Grob CSV high-wing T-tail"
        for im in 2:size(ac.parm,2)
            ac.parm[:,im] .= ac.parm[:,1]
            ac.para[:,:,im] .= ac.para[:,:,1]
            ac.pare[:,:,im] .= ac.pare[:,:,1]
        end
        output = WorkflowPaths.model_path(:phase3)
        mkpath(dirname(output))
        TASOPT.quicksave_aircraft(ac,output)
        readable = joinpath(dirname(output),"phase3_readable.toml")
        TASOPT.save_aircraft_model(ac,readable)
        write(readable,"# Inspection export; load the quicksave to retain the fixed CSV engine.\n"*read(readable,String))
        println("Saved feasible Phase 3 aircraft: $output")
    else
        println("No feasible Phase 3 aircraft found; history saved, existing models retained.")
    end
    return best === nothing ? nothing : best.ac
end

end
