module ResultsTables
import Pkg
project = normpath(joinpath(@__DIR__, "..", "..", "Project.toml"))
Base.active_project() == project || Pkg.activate(dirname(project); io=devnull)
using TASOPT, CSV, Printf, SHA
include(TASOPT.__TASOPTindices__)
# Phase III quicksaves store the fixed CSV engine types under Main.GrobInstallation.
const SIZING_CODE = joinpath(@__DIR__, "..", "sizing code")
for (name, file) in ((:WorkflowPaths, "workflow_paths.jl"), (:SO2Payload, "so2_payload.jl"),
                     (:GrobInstallation, "grob_installation.jl"))
    isdefined(Main, name) || Base.include(Main, joinpath(SIZING_CODE, file))
end
using Main: WorkflowPaths, SO2Payload
include(joinpath(SIZING_CODE, "payload_mach_sweep.jl"))
include(joinpath(@__DIR__, "export_summary.jl"))
const RESULTS = joinpath(@__DIR__, "..", "results")
const DATA = joinpath(@__DIR__, "..", "data")
const SEMI = joinpath(RESULTS, "semi_empirical")
const PHASE1 = "e175_cfm56_no_interior"
const PHASE2 = "e175_cfm56_reduced_radius_composite_no_interior_wing_optimized"
const PHASE3 = "phase3"
const CONDITIONS = ("mean", "hot", "cold")
const GEOMETRY = (
    (:fuselage_length_ft, "Fuselage length [ft]", 1),
    (:fuselage_width_ft, "Fuselage width [ft]", 2),
    (:wing_area_ft2, raw"Wing area [ft$^2$]", 1),
    (:wing_span_ft, "Wing span [ft]", 1),
    (:wing_aspect_ratio, "Wing aspect ratio", 2),
    (:wing_sweep_deg, raw"Wing LE sweep [$^\circ$]", 2),
    (:wing_taper_ratio, "Wing tip/root taper ratio", 3),
    (:horizontal_tail_area_ft2, raw"Horizontal tail area [ft$^2$]", 1),
    (:vertical_tail_area_ft2, raw"Vertical tail area [ft$^2$]", 1),
)
const WEIGHTS = (
    (:fuselage_structure_lb, "Fuselage [lbs]", 1),
    (:wing_lb, "Wing [lbs]", 1),
    (:horizontal_tail_lb, "Horizontal tail [lbs]", 1),
    (:vertical_tail_lb, "Vertical tail [lbs]", 1),
    (:bare_engine_lb, "Engines [lbs]", 1),
    (:nacelle_lb, "Nacelles [lbs]", 1),
    (:landing_gear_lb, "Landing gear [lbs]", 1),
    (:electrical_system_lb, "Electrical system [lbs]", 1),
    (:apu_lb, "APU [lbs]", 1),
    (:systems_installations_lb, "Furnishings, systems, installations [lbs]", 1),
    (:other_unallocated_weight_lb, "Sizing closure residual [lbs]", 1),
    (:bow_lb, raw"\textbf{Total BOW [lbs]}", 1),
)
const DESIGN_METRICS = (
    (:bow_lb, "BOW [lbs]", 1),
    (:structural_payload_limit_lb, "Maximum structural payload [lbs]", 1),
    (:usable_fuel_capacity_lb, "Usable fuel capacity [lbs]", 1),
    (:mtow_lb, raw"\textbf{Design MTOW [lbs]}", 1),
    (:wing_area_ft2, raw"Wing area [ft$^2$]", 1),
    (:wing_aspect_ratio, raw"Wing aspect ratio, $AR$", 2),
    (:design_wing_loading_lb_ft2, raw"Wing loading [lb/ft$^2$]", 2),
    (:static_thrust_to_weight, raw"Static thrust-to-weight, $T/W$", 3),
)

finite_value(value) = !ismissing(value) && isfinite(value)
function number(value, digits)
    finite_value(value) || return "---"
    display_value = iszero(round(value; digits)) ? 0.0 : value
    parts = split(Printf.format(Printf.Format("%.$(digits)f"), display_value), '.'; limit=2)
    integer = replace(first(parts), r"\B(?=(\d{3})+(?!\d))" => ",")
    return integer * (length(parts) == 2 ? "." * last(parts) : "")
end

function write_table(path, caption, headers, rows; layout="l" * repeat("r", length(headers) - 1),
                     groups=(), note="", label="")
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, "\\begin{table}[htbp]\n\\centering\n\\caption{$caption}")
        isempty(label) || println(io, "\\label{$label}")
        println(io, raw"\small")
        println(io, raw"\setlength{\tabcolsep}{3pt}", "\n\\begin{tabular}{$layout}\n\\hline")
        isempty(groups) || println(io, first(groups), " \\\\\n", last(groups))
        println(io, join(headers, " & "), " \\\\\n\\hline")
        foreach(row -> println(io, join(row, " & "), " \\\\"), rows)
        println(io, "\\hline\n\\end{tabular}")
        isempty(note) || println(io, raw"\par\vspace{4pt}{\footnotesize ", note, raw"\par}")
        println(io, raw"\end{table}")
    end
    println("Saved: $path")
end

function configuration(path)
    ac = TASOPT.quickload_aircraft(path)
    @assert isapprox(ac.wing.layout.AR, ac.wing.layout.span^2 / ac.wing.layout.S; rtol=1e-8) "Inconsistent wing area, span, and aspect ratio"
    fuse = ac.fuselage.layout
    geometry = (
        fuselage_length_ft=(fuse.x_end - fuse.x_nose) / TASOPT.ft_to_m,
        fuselage_width_ft=2 * (fuse.radius + fuse.n_webs * fuse.bubble_center_y_offset) / TASOPT.ft_to_m,
        wing_area_ft2=ac.wing.layout.S / TASOPT.ft_to_m^2,
        wing_span_ft=ac.wing.layout.span / TASOPT.ft_to_m,
        wing_aspect_ratio=ac.wing.layout.span^2 / ac.wing.layout.S,
        wing_sweep_deg=ac.wing.layout.sweep, wing_taper_ratio=ac.wing.outboard.λ,
        wing_average_taper_ratio=0.5 * (ac.wing.inboard.λ + ac.wing.outboard.λ),
        horizontal_tail_area_ft2=ac.htail.layout.S / TASOPT.ft_to_m^2,
        vertical_tail_area_ft2=ac.vtail.layout.S / TASOPT.ft_to_m^2,
        structural_payload_limit_lb=ac.parg[igWpaymax] / TASOPT.lbf_to_N,
        usable_fuel_capacity_lb=ac.parg[igWfmax] * ac.parg[igrWfmax] / TASOPT.lbf_to_N,
        static_thrust_lbf=ac.parg[igneng] * ExportSummary.engine_point_metrics(ac, ipstatic).thrust_lbf_per_engine,
    )
    return merge(ExportSummary.weight_breakdown(ac), geometry)
end

semi_sweep(phase) = CSV.File(joinpath(DATA, "semi_phase$(phase)_sweep_results.csv"))

function semi_configuration(phase)
    path = joinpath(DATA, "semi_phase$(phase)_aircraft_state.csv")
    state = Dict(row.variable => row.value for row in CSV.File(path; types=String))
    value(key) = parse(Float64, state[key])
    geometry = (
        fuselage_length_ft=value("fuselage.l"),
        fuselage_width_ft=value("fuselage.w"),
        wing_area_ft2=value("wing.S"),
        wing_span_ft=value("wing.b"),
        wing_aspect_ratio=value("wing.AR"),
        # The optimized Phase II state retains the original degree field alongside the updated radians.
        wing_sweep_deg=rad2deg(value("wing.LE_sweep")),
        wing_taper_ratio=value("wing.taper_ratio"),
        horizontal_tail_area_ft2=value("horizontal_tail.S"),
        vertical_tail_area_ft2=value("vertical_tail.S"),
    )
    @assert isapprox(geometry.wing_aspect_ratio, geometry.wing_span_ft^2 / geometry.wing_area_ft2; rtol=1e-4) "Inconsistent semi-empirical wing geometry: $path"

    systems = ("propulsion_system_avg", "fuel_system_avg", "flight_control_system_avg",
               "hydraulic_system_avg", "electronics_system_avg", "oxygen_system_avg",
               "air_conditioning_avg", "furnishings_avg", "anti_ice", "paint",
               "W_operational", "W_unusable_fuel")
    components = (
        fuselage_structure_lb=value("weight.fuselage_avg"),
        wing_lb=value("weight.wing_avg"),
        horizontal_tail_lb=value("weight.horizontal_tail_avg"),
        vertical_tail_lb=value("weight.vertical_tail_avg"),
        bare_engine_lb=value("powertrain.W_engines"),
        nacelle_lb=value("weight.nacelle_avg"),
        landing_gear_lb=value("weight.landing_gear_avg"),
        electrical_system_lb=value("weight.electrical_system_avg"),
        apu_lb=value("weight.APU_avg"),
        systems_installations_lb=sum(value("weight.$name") for name in systems) +
                                 value("so2_tank.installed_tank_system_mass_lb"),
    )
    bow_lb = value("weight.BOW")
    limits = (;
        bow_lb,
        mtow_lb=value("weight.MTOW"),
        static_thrust_lbf=value("powertrain.T_TO"),
        # The installed SO2 tank is already included in the reported BOW.
        structural_payload_limit_lb=value("weight.MZFW") - bow_lb,
        usable_fuel_capacity_lb=only(unique(row.fuel_capacity_lb for row in semi_sweep(phase))),
        other_unallocated_weight_lb=bow_lb - sum(components),
    )
    return merge(geometry, components, limits)
end

function semi_phase3_design()
    path = joinpath(DATA, "semi_phase3_saved_state.csv")
    isfile(path) || return (;)
    state = only(CSV.File(path))
    @assert isapprox(state.AR, state.b_ft^2 / state.S_ref_ft2; rtol=1e-4) "Inconsistent semi-empirical wing geometry: $path"
    return (mtow_lb=state.MTOW_lb, wing_area_ft2=state.S_ref_ft2, wing_aspect_ratio=state.AR)
end

function write_configurations()
    tasopt = (
        configuration(joinpath(RESULTS, "60N", "mean", "models", PHASE1 * ".toml")),
        configuration(joinpath(RESULTS, "15N", "mean", "models", PHASE2 * ".toml")),
        configuration(joinpath(RESULTS, "15N", "mean", "models", PHASE3 * "_quicksave.jld2")),
    )
    semi = (semi_configuration(1), semi_configuration(2))
    columns = (semi..., (;), tasopt...)
    design_columns = map((semi..., semi_phase3_design(), tasopt...)) do column
        mtow = get(column, :mtow_lb, missing)
        merge(column, (
            design_wing_loading_lb_ft2=mtow / get(column, :wing_area_ft2, missing),
            static_thrust_to_weight=get(column, :static_thrust_lbf, missing) / mtow,
        ))
    end
    headers = ["Parameter", "Phase I", "Phase II", "Phase III", "Phase I", "Phase II", "Phase III"]
    groups = (raw" & \multicolumn{3}{c}{Semi-empirical} & \multicolumn{3}{c}{TASOPT}",
              raw"\cline{2-4}\cline{5-7}")
    zero_payload_fuel(ac) = number(ac.mtow_lb - ac.bow_lb, 1)
    design_note = raw"Wing loading and static $T/W$ use design MTOW. Static thrust is summed over all engines. " *
        raw"Semi-empirical BOW includes the installed SO$_2$ tank. Its structural payload limit is MZFW minus BOW. " *
        "At zero payload, TASOPT design MTOW limits fuel to $(zero_payload_fuel(tasopt[2])) lb in Phase II and $(zero_payload_fuel(tasopt[3])) lb in Phase III."
    for (name, title, metrics, table_columns, note) in (
        ("geometry", "geometry comparison", GEOMETRY, columns, ""),
        ("structural_weights", "component-weight buildup comparison", WEIGHTS, columns,
         raw"The installed SO$_2$ tank is included in semi-empirical systems and installations."),
        ("weight_budget", "weights and sizing parameters", DESIGN_METRICS, design_columns, design_note),
    )
        rows = [vcat(label, [number(get(column, key, missing), digits) for column in table_columns])
                for (key, label, digits) in metrics]
        write_table(joinpath(RESULTS, "config", name * ".txt"),
            "Aircraft $title across design phases.", headers, rows; groups, note, label="tab:phase_$name")
    end
end

function lift_to_drag(point)
    cl, cd = get(point, :cruise_cl, missing), get(point, :cruise_cd, missing)
    finite_value(cl) && finite_value(cd) && cd > 0 && return cl / cd
    return get(point, :cruise_lift_to_drag, missing)
end

function operating_values(point)
    point === nothing && return ntuple(_ -> missing, 6)
    return (point.ceiling_ft, point.so2_payload_lb, point.mach,
            point.fuel_lb_at_ceiling, point.range_nmi, lift_to_drag(point))
end

function semi_operating_values(phase, payload_lb, mach)
    phase in (1, 2) && finite_value(payload_lb) && finite_value(mach) || return nothing
    matches = filter(p -> p.so2_payload_lb == payload_lb && p.cruise_mach == mach, semi_sweep(phase))
    isempty(matches) && return nothing
    point = only(matches)
    point.feasible === true && point.mission_success === true && finite_value(point.service_ceiling_ft) &&
        isequal(point.service_ceiling_mach, mach) || return nothing
    values = (point.service_ceiling_ft, point.so2_payload_lb, point.service_ceiling_mach,
              point.fuel_lb, point.range_nm, point.service_ceiling_LD)
    return (; values, tank_capacity_lb=point.tank_capacity_lb, tank_mass_lb=point.so2_tank_mass_lb)
end

function percent_change(semi, tasopt_mean)
    finite_value(semi) && finite_value(tasopt_mean) && !iszero(tasopt_mean) || return "---"
    change = 100 * (semi - tasopt_mean) / tasopt_mean
    return (change > 0 ? "+" : "") * @sprintf("%.2f\\%%", change)
end

function write_operating_points(phase, latitude, stem, suffix, caption;
                                sweep_root=joinpath(RESULTS, latitude), ceiling_window=nothing,
                                minimum_payload_lb=0)
    model_name = phase == 3 ? stem * "_quicksave.jld2" : stem * ".toml"
    model = joinpath(RESULTS, latitude, "mean", "models", model_name)
    model_hash = bytes2hex(open(sha256, model))
    score(p) = ceiling_window === nothing ? (p.ceiling_ft, 0.0) : (p.so2_payload_lb, -p.ceiling_ft)
    selected = map(CONDITIONS) do condition
        path = joinpath(sweep_root, condition, "outputs", "payload_mach", stem * "_payload_mach_sweep.csv")
        points = collect(CSV.File(path))
        @assert all(p -> p.model_sha256 == model_hash, points) "Sweep aircraft differs: $path"
        feasible = filter(points) do p
            finite_value(p.ceiling_ft) && p.so2_payload_lb >= minimum_payload_lb &&
                (ceiling_window === nothing || first(ceiling_window) <= p.ceiling_ft <= last(ceiling_window))
        end
        isempty(feasible) ? nothing : argmax(score, feasible)
    end
    tasopt = map(operating_values, selected)
    labels = ("Ceiling [ft]", raw"SO$_2$ payload [lbs]", "Mach",
              "Mission fuel [lbs]", "Mission range [nmi]", raw"$L/D$")
    digits = (0, 0, 2, 0, 0, 2)
    tasopt_mean = first(tasopt)
    _, payload_lb, mach = tasopt_mean
    semi = semi_operating_values(phase, payload_lb, mach)
    changes = semi === nothing ? ntuple(_ -> "---", length(labels)) :
        map(percent_change, semi.values, tasopt_mean)
    rows = [[label; [number(value, places) for value in values]; change]
            for (label, places, values, change) in zip(labels, digits, zip(tasopt...), changes)]

    headers = ("Parameter", raw"\shortstack{Mean}", raw"\shortstack{Hot}", raw"\shortstack{Cold}",
               raw"\shortstack{Mean \\\% change}")
    groups = (raw" & \multicolumn{3}{c}{TASOPT} & Semi-empirical", raw"\cmidrule(lr){2-4}\cmidrule(lr){5-5}")
    notes = String[]
    if ceiling_window !== nothing
        floor_ft, upper_ft = number.(ceiling_window, 0)
        push!(notes, "Each column reports the highest sampled payload with a ceiling between $floor_ft and $upper_ft ft. Ties use the ceiling closest to $floor_ft ft.")
    end
    if phase == 3
        if minimum_payload_lb > 0
            push!(notes, raw"Each column reports the highest sampled ceiling with at least " *
                number(minimum_payload_lb, 0) * raw" lb of SO$_2$ payload.")
        end
        rates = unique(p.service_ceiling_roc_fpm for p in selected if p !== nothing)
        isempty(rates) || push!(notes, "The TASOPT sweep uses a service-ceiling climb-rate criterion of $(number(only(rates), 0)) ft/min.")
    elseif semi !== nothing
        push!(notes, "Semi-empirical changes are relative to the TASOPT mean at the same payload and Mach.")
    elseif finite_value(payload_lb) && finite_value(mach)
        push!(notes, "The semi-empirical sweep has no feasible match at $(number(payload_lb, 0)) lb and Mach $(number(mach, 2)).")
    end
    path = joinpath(RESULTS, "comparisons", "phase$(phase)_operating_points_$suffix.txt")
    write_table(path, caption, headers, rows; layout="lrrrc", groups, note=join(notes, " "),
                label="tab:phase$(phase)_$suffix")
end

function write_baseline_geometry()
    tasopt = configuration(joinpath(RESULTS, "ISA", "models", "e175.toml"))
    area, aspect_ratio = 782.75, 8.83
    metrics = (
        (:wing_area_ft2, raw"Wing reference area, $S$ [ft$^2$]", area, 1),
        (:wing_aspect_ratio, raw"Aspect ratio, $AR$", aspect_ratio, 3),
        (:wing_span_ft, raw"Wing span, $b$ [ft]", sqrt(area * aspect_ratio), 2),
        (:wing_sweep_deg, raw"Wing sweep [$^\circ$]", 26.29, 2),
        (:wing_average_taper_ratio, "Average taper ratio", 0.41, 3),
        (:horizontal_tail_area_ft2, raw"Horizontal tail area [ft$^2$]", 250 + 37 / 144, 1),
        (:vertical_tail_area_ft2, raw"Vertical tail area [ft$^2$]", 174 + 55 / 144, 1),
    )
    rows = [[label, number(ref, digits), number(tasopt[key], digits)] for (key, label, ref, digits) in metrics]
    write_table(joinpath(RESULTS, "config", "baseline_geometry_comparison.txt"),
        "Baseline E175 geometry comparison.", ["Parameter", "Reference", "TASOPT"], rows)
end

function write_engine_comparison()
    ac = TASOPT.quickload_aircraft(joinpath(RESULTS, "ISA", "models", "e175_cfm56.toml"))
    reference = Dict(Symbol(r.metric) => r.manufacturer for r in CSV.File(joinpath(SEMI, "cfm56_engine.csv")))
    static = ExportSummary.engine_point_metrics(ac, ipstatic)
    bare_weight = ExportSummary.weight_breakdown(ac).bare_engine_lb / ac.parg[igneng]
    metrics = (
        (:static_thrust_lbf, "Rated static thrust [lbf]", static.thrust_lbf_per_engine, 0),
        (:static_bypass_ratio, "Static bypass ratio", static.bypass_ratio, 2),
        (:static_opr, "Static overall pressure ratio", static.overall_pressure_ratio, 2),
        (:fan_diameter_in, "Fan diameter [in]", ac.parg[igdfan] / TASOPT.in_to_m, 1),
        (:bare_engine_weight_lb, "Bare engine weight [lbs]", bare_weight, 1),
        (:cruise_tsfc_lb_lbf_hr, raw"Cruise SFC [$\mathrm{lbs}\,\mathrm{lbf}^{-1}\,\mathrm{hr}^{-1}$]",
            ExportSummary.engine_point_metrics(ac, ipcruise1).tsfc_lb_lbf_hr, 3),
    )
    rows = [[label, number(reference[key], digits), number(value, digits)] for (key, label, value, digits) in metrics]
    cruise = view(ac.para, :, ipcruise1, 1)
    altitude, mach = number(cruise[iaalt] / TASOPT.ft_to_m, 0), number(cruise[iaMach], 2)
    write_table(joinpath(RESULTS, "config", "cfm56_engine_comparison.txt"),
        "CFM56--7B27 engine parameter comparison per engine. TASOPT cruise SFC is from the saved ISA design mission at $altitude ft and Mach $mach.",
        ["Parameter", "Manufacturer data", "TASOPT"], rows)
end

write_configurations()
write_baseline_geometry()
write_engine_comparison()
write_operating_points(1, "60N", PHASE1, "annual_ceiling",
    raw"Phase I sampled ceiling points for a representative HiLLA mission at 60$^\circ$N";
    ceiling_window=(41_000, 42_000))
write_operating_points(2, "15N", PHASE2, "sampled_ceiling",
    raw"Phase II maximum sampled ceiling points for equatorial injection at 15$^\circ$N")
write_operating_points(2, "15N", PHASE2, "fixed_aircraft_ceiling",
    raw"Phase II maximum sampled ceiling points in the fixed-aircraft sweep at 15$^\circ$N";
    sweep_root=joinpath(RESULTS, "fixed_aircraft", "15N"), minimum_payload_lb=2_000)
write_operating_points(3, "15N", PHASE3, "sampled_ceiling",
    raw"Phase III sampled ceiling points for a 65,000-ft mission at 15$^\circ$N";
    ceiling_window=(65_000, 65_500))
write_operating_points(3, "15N", PHASE3, "maximum_ceiling",
    raw"Phase III maximum sampled ceiling points for equatorial injection at 15$^\circ$N";
    minimum_payload_lb=2_000)
end
