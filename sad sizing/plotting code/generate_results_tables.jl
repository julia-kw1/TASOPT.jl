module ResultsTables
import Pkg
project = normpath(joinpath(@__DIR__, "..", "..", "Project.toml"))
Base.active_project() == project || Pkg.activate(dirname(project); io=devnull)
using TASOPT, CSV, Printf, SHA
include(TASOPT.__TASOPTindices__)
for file in ("workflow_paths.jl", "so2_payload.jl", "payload_mach_sweep.jl")
    include(joinpath(@__DIR__, "..", "sizing code", file))
end
include(joinpath(@__DIR__, "export_summary.jl"))
const RESULTS = joinpath(@__DIR__, "..", "results")
const SEMI = joinpath(RESULTS, "semi_empirical")
const PHASE1 = "e175_cfm56_no_interior"
const PHASE2 = "e175_cfm56_reduced_radius_composite_no_interior_wing_optimized"
const CONDITIONS = ("mean", "hot", "cold")
const GEOMETRY = (
    (:fuselage_length_ft, "Fuselage length [ft]", 1),
    (:fuselage_diameter_ft, "Fuselage diameter [ft]", 2),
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
const BUDGET = (
    (:bow_lb, "BOW [lbs]", 1),
    (:structural_payload_limit_lb, "Maximum structural payload [lbs]", 1),
    (:usable_fuel_capacity_lb, "Maximum usable fuel [lbs]", 1),
    (:mtow_lb, raw"\textbf{Design MTOW [lbs]}", 1),
)

finite_value(value) = !ismissing(value) && isfinite(value)
function number(value, digits)
    finite_value(value) || return ""
    parts = split(Printf.format(Printf.Format("%.$(digits)f"), value), '.'; limit=2)
    integer = replace(first(parts), r"\B(?=(\d{3})+(?!\d))" => ",")
    return integer * (length(parts) == 2 ? "." * last(parts) : "")
end

function write_table(path, caption, headers, rows; layout="l" * repeat("r", length(headers) - 1), groups=())
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, "\\begin{table}[htbp]\n\\centering\n\\caption{$caption}\n\\small")
        println(io, raw"\setlength{\tabcolsep}{3pt}", "\n\\begin{tabular}{$layout}\n\\hline")
        isempty(groups) || println(io, first(groups), " \\\\\n", last(groups))
        println(io, join(headers, " & "), " \\\\\n\\hline")
        foreach(row -> println(io, join(row, " & "), " \\\\"), rows)
        println(io, "\\hline\n\\end{tabular}\n\\end{table}")
    end
    println("Saved: $path")
end

function configuration(path)
    ac = TASOPT.quickload_aircraft(path)
    @assert isapprox(ac.wing.layout.AR, ac.wing.layout.span^2 / ac.wing.layout.S; rtol=1e-8) "Inconsistent wing area, span, and aspect ratio"
    geometry = (
        fuselage_length_ft=ac.fuselage.layout.x_end / TASOPT.ft_to_m,
        fuselage_diameter_ft=2 * ac.fuselage.layout.radius / TASOPT.ft_to_m,
        wing_area_ft2=ac.wing.layout.S / TASOPT.ft_to_m^2,
        wing_span_ft=ac.wing.layout.span / TASOPT.ft_to_m,
        wing_aspect_ratio=ac.wing.layout.span^2 / ac.wing.layout.S,
        wing_sweep_deg=ac.wing.layout.sweep, wing_taper_ratio=ac.wing.outboard.λ,
        wing_average_taper_ratio=0.5 * (ac.wing.inboard.λ + ac.wing.outboard.λ),
        horizontal_tail_area_ft2=ac.htail.layout.S / TASOPT.ft_to_m^2,
        vertical_tail_area_ft2=ac.vtail.layout.S / TASOPT.ft_to_m^2,
        structural_payload_limit_lb=ac.parg[igWpaymax] / TASOPT.lbf_to_N,
        usable_fuel_capacity_lb=ac.parg[igWfmax] * ac.parg[igrWfmax] / TASOPT.lbf_to_N,
    )
    return merge(ExportSummary.weight_breakdown(ac), geometry)
end

function write_configurations()
    semi = CSV.File(joinpath(SEMI, "configuration.csv"))
    columns = [
        [Dict(Symbol(r.metric) => r.value for r in semi if r.phase == phase) for phase in 1:3]...,
        configuration(joinpath(RESULTS, "60N", "mean", "models", PHASE1 * ".toml")),
        configuration(joinpath(RESULTS, "15N", "mean", "models", PHASE2 * ".toml")),
        Dict{Symbol,Any}(), # Phase 3 TASOPT aircraft is not available yet.
    ]
    headers = ["Parameter", "Phase 1", "Phase 2", "Phase 3", "Phase 1", "Phase 2", "Phase 3"]
    groups = (raw" & \multicolumn{3}{c}{Semi-empirical} & \multicolumn{3}{c}{TASOPT}",
              raw"\cline{2-4}\cline{5-7}")
    for (name, title, metrics) in (("geometry", "geometry", GEOMETRY),
                                   ("structural_weights", "component-weight buildup", WEIGHTS),
                                   ("weight_budget", "weight limits and fuel capacity", BUDGET))
        rows = [vcat(label, [number(get(column, key, missing), digits) for column in columns])
                for (key, label, digits) in metrics]
        write_table(joinpath(RESULTS, "config", name * ".txt"),
            "Aircraft $title comparison across design phases.", headers, rows; groups)
    end
end

function lift_to_drag(point)
    cl, cd = get(point, :cruise_cl, missing), get(point, :cruise_cd, missing)
    finite_value(cl) && finite_value(cd) && cd > 0 && return cl / cd
    return get(point, :cruise_lift_to_drag, missing)
end

function operating_values(point)
    point === nothing && return ntuple(_ -> missing, 7)
    return (point.ceiling_ft, point.so2_payload_lb, point.tank_mass_lb,
            point.mach, point.fuel_lb_at_ceiling, point.range_nmi, lift_to_drag(point))
end

function semi_operating_values(phase, payload_lb, mach)
    path = joinpath(@__DIR__, "..", "data", "semi_phase$(phase)_sweep_results.csv")
    matches = filter(p -> p.so2_payload_lb == payload_lb && p.cruise_mach == mach, CSV.File(path))
    isempty(matches) && error("No semi-empirical match for $payload_lb lb at Mach $mach in $path")
    point = only(matches)
    point.feasible && point.mission_success && finite_value(point.service_ceiling_ft) &&
        isequal(point.service_ceiling_mach, mach) || error("No feasible semi-empirical ceiling for $payload_lb lb at Mach $mach")
    return (point.service_ceiling_ft, point.so2_payload_lb, point.so2_tank_mass_lb,
            point.service_ceiling_mach, point.fuel_lb, point.range_nm, point.service_ceiling_LD)
end

function percent_change(semi, tasopt_mean)
    finite_value(semi) && finite_value(tasopt_mean) && !iszero(tasopt_mean) || return ""
    change = 100 * (semi - tasopt_mean) / tasopt_mean
    return (change > 0 ? "+" : "") * @sprintf("%.2f\\%%", change)
end

function write_operating_points(phase, latitude, stem; sweep_root=joinpath(RESULTS, latitude), ceiling_floor=0.0)
    model = joinpath(RESULTS, latitude, "mean", "models", stem * ".toml")
    model_hash = bytes2hex(open(sha256, model))
    score(p) = ceiling_floor > 0 ? (p.so2_payload_lb, -p.ceiling_ft) : (p.ceiling_ft, p.so2_payload_lb)
    tasopt = map(CONDITIONS) do condition
        path = joinpath(sweep_root, condition, "outputs", "payload_mach", stem * "_payload_mach_sweep.csv")
        points = collect(CSV.File(path))
        @assert all(p -> p.model_sha256 == model_hash, points) "Sweep aircraft differs: $path"
        feasible = filter(p -> finite_value(p.ceiling_ft) && p.ceiling_ft >= ceiling_floor &&
                              p.so2_payload_lb >= 2_000, points)
        operating_values(isempty(feasible) ? nothing : argmax(score, feasible))
    end
    labels = ("Ceiling [ft]", raw"SO$_2$ payload [lbs]", "Tank [lbs]", "Mach",
              "Mission fuel [lbs]", "Mission range [nmi]", raw"$L/D$")
    digits = (0, 0, 1, 2, 0, 0, 2)
    tasopt_mean = first(tasopt)
    _, payload_lb, _, mach = tasopt_mean
    changes = map(percent_change, semi_operating_values(phase, payload_lb, mach), tasopt_mean)
    rows = [[label; [number(value, places) for value in values]; change]
            for (label, places, values, change) in zip(labels, digits, zip(tasopt...), changes)]

    headers = ("Parameter", raw"\shortstack{Mean}", raw"\shortstack{Hot}", raw"\shortstack{Cold}",
               raw"\shortstack{Mean \\\% change}")
    groups = (raw" & \multicolumn{3}{c}{TASOPT} & Semi-empirical", raw"\cmidrule(lr){2-4}\cmidrule(lr){5-5}")
    caption, suffix = if phase == 1
        (raw"Phase I sampled ceiling points for a 12.5 km mission at 60$^\circ$N", "annual_ceiling")
    else
        (raw"Phase II maximum sampled ceiling points for equatorial injection at 15$^\circ$N", "fixed_aircraft_ceiling")
    end
    path = joinpath(RESULTS, "comparisons", "phase$(phase)_operating_points_$suffix.txt")
    write_table(path, caption, headers, rows; layout="lrrrc", groups)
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
write_operating_points(1, "60N", PHASE1; ceiling_floor=12_500 / TASOPT.ft_to_m)
write_operating_points(2, "15N", PHASE2; sweep_root=joinpath(RESULTS, "fixed_aircraft", "15N"))
end
