module E175Sizing

using TASOPT
using NLopt

using ..OptimizationCommon
using ..WorkflowPaths

include(TASOPT.__TASOPTindices__)

const LOWER_BOUNDS = [
    8.75, 0.42, 21.0, 10_134.6, 0.58, 0.15, 0.10, 0.090,
    1.00, 0.60, 1_300.0, 1_500.0, 15.5, 1.30, 4.9,
]
const UPPER_BOUNDS = [
    8.9, 0.65, 23.5, 11_201.4, 0.605, 0.29, 0.135, 0.125,
    1.35, 0.95, 1_550.0, 1_700.0, 22.0, 1.70, 5.3,
]
const INITIAL_STEP = [
    0.05, 0.05, 0.1, 150.0, 0.01, 0.01, 0.01, 0.01,
    0.01, 0.01, 50.0, 50.0, 0.5, 0.05, 1.0,
]

function apply_design!(ac, x; final = false)
    ac.wing.layout.AR = x[1]
    ac.wing.layout.sweep = x[3]
    ac.wing.inboard.λ = x[5]
    ac.wing.outboard.λ = x[6]
    ac.wing.inboard.cross_section.thickness_to_chord = x[7]
    ac.wing.outboard.cross_section.thickness_to_chord = x[8]

    cl_start = final ? ipcruise1 : ipclimb1 + 1
    ac.para[iaCL, cl_start:ipdescentn-1, 1] .= x[2]
    ac.para[iaalt, ipclimbn:ipcruise1, 1] .= x[4]
    ac.para[iarcls, ipclimb2:ipdescent4, 1] .= x[9]
    ac.para[iarclt, ipclimb2:ipdescent4, 1] .= x[10]
    ac.pare[ieTt4, ipcruise1:ipcruise2, 1] .= x[11]
    ac.pare[ieTt4, iptakeoff:ipclimbn, 1] .= x[12]
    ac.pare[iepihc, ipcruise1:ipcruise2, 1] .= x[13]
    ac.pare[iepif, ipcruise1:ipcruise2, 1] .= x[14]
    ac.pare[ieBPR, ipcruise1:ipcruise2, 1] .= x[15]
    return ac
end

function initial_design(ac)
    initial = [
        ac.wing.layout.AR,
        ac.para[iaCL, ipcruise1, 1],
        ac.wing.layout.sweep,
        ac.para[iaalt, ipcruise1, 1],
        ac.wing.inboard.λ,
        ac.wing.outboard.λ,
        ac.wing.inboard.cross_section.thickness_to_chord,
        ac.wing.outboard.cross_section.thickness_to_chord,
        ac.para[iarcls, ipcruise1, 1],
        ac.para[iarclt, ipcruise1, 1],
        ac.pare[ieTt4, ipcruise1, 1],
        ac.pare[ieTt4, iptakeoff, 1],
        ac.pare[iepihc, ipcruise1, 1],
        ac.pare[iepif, ipcruise1, 1],
        5.0,
    ]
    return OptimizationCommon.clamp_initial!(initial, LOWER_BOUNDS, UPPER_BOUNDS)
end

# The published CG limits are for an aircraft loaded to MTOW. TASOPT's
# CG_limits instead searches partial-payload, zero-fuel extremes for sizing.
# Keep those conservative sizing limits, but evaluate the E175 loading cases
# separately for calibration and for the saved model's CG markers.
function mac_leading_edge(wing)
    layout = wing.layout
    chords = layout.root_chord .* (1.0, wing.inboard.λ, wing.outboard.λ)
    stations = (layout.root_span / 2, layout.break_span / 2, layout.span / 2)
    leading_edges = (
        layout.box_x - 0.4 * chords[1],
        layout.box_x + tand(layout.sweep) * (layout.break_span - layout.root_span) / 2 - 0.4 * chords[2],
        layout.box_x + tand(layout.sweep) * (layout.span - layout.root_span) / 2 - 0.4 * chords[3],
    )
    area = stations[1] * chords[1]
    leading_edge_moment = area * leading_edges[1]
    for i in 1:2
        dy = stations[i+1] - stations[i]
        c0, c1 = chords[i], chords[i+1]
        x0, x1 = leading_edges[i], leading_edges[i+1]
        area += dy * (c0 + c1) / 2
        leading_edge_moment += dy * (2x0*c0 + x0*c1 + x1*c0 + 2x1*c1) / 6
    end
    return leading_edge_moment / area
end

function mtow_loaded_cg(ac)
    parg = ac.parg
    mtow = parg[igWMTO]
    payload = parg[igWpay]
    fuel = parg[igWfuel]
    empty = mtow - payload - fuel
    max_payload = parg[igWpaymax]
    aft_fuel = mtow - empty - max_payload
    empty > 0 && fuel > 0 && max_payload >= payload && aft_fuel >= 0 ||
        error("E175 MTOW loading cases have invalid payload or fuel weights")

    # Recover the empty-aircraft moment from TASOPT's zero-fuel CG case.
    # Its forward loading fraction and position are part of the sizing model.
    rfuel_fwd, _, rpay_fwd, _, xcg_fwd, _ = TASOPT.CG_limits(ac)
    iszero(rfuel_fwd) || error("E175 MTOW CG calculation requires wing fuel")
    cabin_center, cabin_length = TASOPT.cabin_centroid(
        ac.fuse_tank.tank_count, ac.fuselage, parg[igxftankaft], parg[iglftank]
    )
    partial_payload = payload * rpay_fwd
    partial_payload_x = cabin_center - cabin_length * (1 - rpay_fwd) / 2
    empty_moment = xcg_fwd * (empty + partial_payload) - partial_payload_x * partial_payload
    fuel_x = parg[igxWfuel] / fuel

    # Forward: design passenger load and the balancing fuel at MTOW.
    # Aft: maximum payload, with the additional cargo at 70% of cabin length,
    # and the remaining fuel at MTOW. Both cases have exactly the same weight.
    aft_cargo = max_payload - payload
    aft_cargo_x = cabin_center + 0.20 * cabin_length
    forward_x = (empty_moment + payload * cabin_center + fuel * fuel_x) / mtow
    aft_x = (empty_moment + payload * cabin_center + aft_cargo * aft_cargo_x +
             aft_fuel * fuel_x) / mtow
    mac_le = mac_leading_edge(ac.wing)
    mac = ac.wing.mean_aero_chord
    return (
        forward_x = forward_x, aft_x = aft_x,
        forward_mac = 100 * (forward_x - mac_le) / mac,
        aft_mac = 100 * (aft_x - mac_le) / mac,
    )
end

function penalty(ac)
    violations = OptimizationCommon.Constraint[]
    total = 0.0

    span_limit = 85.33 * ft_to_m
    if ac.wing.span > span_limit
        error = ac.wing.span / span_limit - 1.0
        value = ac.parg[igWpay] * error^2
        total += value
        push!(violations, OptimizationCommon.Constraint("Wing span", ac.wing.span, span_limit, value))
    end

    climb_limit = ac.parg[iggtocmin]
    climb_gradient = ac.para[iagamV, ipclimbn, 1]
    if climb_gradient < climb_limit
        error = 1.0 - climb_gradient / climb_limit
        value = 100.0 * ac.parg[igWpay] * error^2
        total += value
        push!(violations, OptimizationCommon.Constraint("Climb gradient", climb_gradient, climb_limit, value))
    end

    usable_fuel_capacity_N = ac.parg[igWfmax] * ac.parg[igrWfmax]
    if ac.parg[igWfuel] > usable_fuel_capacity_N
        error = ac.parg[igWfuel] / usable_fuel_capacity_N - 1.0
        value = 10.0 * ac.parg[igWpay] * error^2
        total += value
        push!(violations, OptimizationCommon.Constraint("Fuel volume", ac.parg[igWfuel], usable_fuel_capacity_N, value))
    end

    vane_limit_K = 1_280.33
    vane_temperature_K = maximum(ac.pare[ieTmet1, :, 1])
    if vane_temperature_K > vane_limit_K
        error = vane_temperature_K / vane_limit_K - 1.0
        total += 5.0 * ac.parg[igWpay] * error^2
    end

    if ac.parm[imWTO, 1] > ac.parg[igWMTO]
        error = ac.parm[imWTO, 1] / ac.parg[igWMTO] - 1.0
        total += 10.0 * ac.parg[igWpay] * error^2
    end

    fan_limit_m = 1.25
    if ac.parg[igdfan] > fan_limit_m
        error = ac.parg[igdfan] / fan_limit_m - 1.0
        value = 50.0 * ac.parg[igWpay] * error^2
        total += value
        push!(violations, OptimizationCommon.Constraint("Fan diameter", ac.parg[igdfan], fan_limit_m, value))
    end

    field_length_limit_m = 1_720.0
    if ac.parm[imlBF] > field_length_limit_m
        error = ac.parm[imlBF] / field_length_limit_m - 1.0
        value = 10.0 * ac.parg[igWpay] * error^2
        total += value
        push!(violations, OptimizationCommon.Constraint("Field length", ac.parm[imlBF], field_length_limit_m, value))
    end

    area_target_m2 = 783.0 * 0.092903
    area_error = abs(ac.wing.layout.S / area_target_m2 - 1.0)
    if area_error > 0.01
        value = 50.0 * ac.parg[igWpay] * area_error^2
        total += value
        push!(violations, OptimizationCommon.Constraint("Wing area", ac.wing.layout.S, area_target_m2, value))
    end

    usable_fuel = ac.parg[igWfmax] * ac.parg[igrWfmax]
    fuel_target_N = 20_785.0 * lbf_to_N
    fuel_error = abs(usable_fuel / fuel_target_N - 1.0)
    if fuel_error > 0.005
        value = 50.0 * ac.parg[igWpay] * fuel_error^2
        total += value
        push!(violations, OptimizationCommon.Constraint("Target fuel", usable_fuel, fuel_target_N, value))
    end

    mtow_target_N = 82_673.0 * lbf_to_N
    mtow_error = abs(ac.parg[igWMTO] / mtow_target_N - 1.0)
    if mtow_error > 0.02
        value = 50.0 * ac.parg[igWpay] * mtow_error^2
        total += value
        push!(violations, OptimizationCommon.Constraint("Target MTOW", ac.parg[igWMTO], mtow_target_N, value))
    end

    loaded_cg = mtow_loaded_cg(ac)
    for (name, actual, target) in (
        ("MTOW forward CG (% MAC)", loaded_cg.forward_mac, 10.1),
        ("MTOW aft CG (% MAC)", loaded_cg.aft_mac, 25.6),
    )
        excess_error = max(0.0, abs(actual / target - 1.0) - 0.05)
        if excess_error > 0
            value = 50.0 * ac.parg[igWpay] * excess_error^2
            total += value
            push!(violations, OptimizationCommon.Constraint(name, actual, target, value))
        end
    end

    return total, violations
end

function run(; maxeval::Int = 500, tolerance::Float64 = 1.0e-5)
    input_file = WorkflowPaths.require_model(:e175_input)
    source = TASOPT.read_aircraft_model(input_file; templatefile = input_file)
    base = deepcopy(source)
    iteration = Ref(0)

    function objective(x, _)
        trial = apply_design!(deepcopy(base), x)
        try
            TASOPT.size_aircraft!(trial; iter = 50, printiter = false)
        catch error
            println("Aircraft sizing failed: $error")
            return 1.0e10
        end

        pfei = trial.parm[imPFEI]
        penalty_value, violations = penalty(trial)
        loaded_cg = mtow_loaded_cg(trial)
        iteration[] += 1
        diagnostics = (
            "PFEI" => pfei,
            "FTO" => trial.pare[ieFe, iptakeoff, 1] / lbf_to_N,
            "TSFC" => trial.pare[ieTSFC, ipcruise1, 1] * 3_600.0,
            "OPR" => trial.pare[iept3, ipcruise1, 1] / trial.pare[iept2, ipcruise1, 1],
            "Wfuel usable" => trial.parg[igWfmax] * trial.parg[igrWfmax] / lbf_to_N,
            "CL" => trial.para[iaCL, ipcruise1, 1],
            "MTOW" => trial.parg[igWMTO] / lbf_to_N,
            "CG fwd (% MAC)" => loaded_cg.forward_mac,
            "CG aft (% MAC)" => loaded_cg.aft_mac,
            "Sref" => trial.wing.layout.S / 0.092903,
            "Wwing" => trial.wing.weight / lbf_to_N,
        )
        OptimizationCommon.print_progress(iteration[], diagnostics, violations)
        return pfei + penalty_value
    end

    initial = initial_design(source)
    optimizer = NLopt.Opt(:LN_NELDERMEAD, length(initial))
    optimizer.lower_bounds = LOWER_BOUNDS
    optimizer.upper_bounds = UPPER_BOUNDS
    optimizer.min_objective = objective
    optimizer.initial_step = INITIAL_STEP
    optimizer.ftol_rel = tolerance
    optimizer.maxeval = maxeval
    OptimizationCommon.print_setup(
        optimizer, initial, LOWER_BOUNDS, UPPER_BOUNDS, tolerance, maxeval
    )

    _, optimum, result = NLopt.optimize(optimizer, initial)
    aircraft = apply_design!(deepcopy(source), optimum; final = true)
    TASOPT.size_aircraft!(aircraft; iter = 100, printiter = true)
    TASOPT.weight_buildup(aircraft)
    TASOPT.geometry(aircraft)
    loaded_cg = mtow_loaded_cg(aircraft)
    aircraft.parg[igxCGfwd] = loaded_cg.forward_x
    aircraft.parg[igxCGaft] = loaded_cg.aft_x
    println("E175 MTOW loaded CG: forward $(loaded_cg.forward_mac)% MAC, aft $(loaded_cg.aft_mac)% MAC")
    println("Usable fuel: $(aircraft.parg[igWfmax] * aircraft.parg[igrWfmax] / lbf_to_N) lb, MTOW: $(aircraft.parg[igWMTO] / lbf_to_N) lb")

    output_file = WorkflowPaths.model_path(:e175)
    TASOPT.quicksave_aircraft(aircraft, output_file)
    println("Saved E175 model to: $output_file")
    println("NLopt result: $result")
    return aircraft
end

end
