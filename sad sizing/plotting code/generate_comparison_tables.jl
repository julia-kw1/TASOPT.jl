# Generate matching LaTeX tables from saved models and payload/Mach sweeps.
import Pkg
project = normpath(joinpath(@__DIR__, "..", "..", "Project.toml"))
Base.active_project() == project || Pkg.activate(dirname(project); io=devnull)
using TASOPT, CSV, Printf
include(TASOPT.__TASOPTindices__)

const RESULTS = joinpath(@__DIR__, "..", "results")
const OUTPUT = joinpath(RESULTS, "comparisons")
const TABLES = (
    (2, "15N", "e175_cfm56_reduced_radius_composite_no_interior_wing_optimized"),
    (1, "60N", "e175_cfm56_no_interior"),
)
const CONDITIONS = ("ISA", "mean", "max_pressure", "min_pressure", "hot", "cold")
const HEADER = raw"""
\small
\setlength{\tabcolsep}{3pt}
\renewcommand{\arraystretch}{1.2}
\begin{tabular}{lrrrrrrrrr}
\hline
Condition & \shortstack{Ceiling\\(ft)} & \shortstack{SO$_2$ payload\\(lb)} &
Mach & \shortstack{Design gross\\weight (lb)} & \shortstack{Wing area\\(ft$^2$)} &
\shortstack{Wing loading\\(lb/ft$^2$)} & AR & \shortstack{Cruise\\$L/D$} &
\shortstack{Max static\\$T/W$} \\
\hline
"""

function format_value(value, decimals; commas=false)
    (ismissing(value) || !isfinite(value)) && return ""
    text = Printf.format(Printf.Format("%.$(decimals)f"), value)
    return commas ? replace(text, r"\B(?=(\d{3})+(?!\d))" => ",") : text
end

function point_lift_to_drag(point)
    cl = hasproperty(point, :cruise_cl) ? point.cruise_cl : missing
    cd = hasproperty(point, :cruise_cd) ? point.cruise_cd : missing
    if !ismissing(cl) && !ismissing(cd) && isfinite(cl) && isfinite(cd) && cd > 0.0
        return cl / cd
    end
    ld = hasproperty(point, :cruise_lift_to_drag) ? point.cruise_lift_to_drag : missing
    return !ismissing(ld) && isfinite(ld) && ld > 0.0 ? ld : missing
end

function table_row(root, stem, condition; ceiling_floor=0)
    model = joinpath(root, "models", stem * ".toml")
    sweep = joinpath(root, "outputs", "payload_mach", stem * "_payload_mach_sweep.csv")
    points = filter(row -> row.so2_payload_lb >= 2_000 && !ismissing(row.ceiling_ft) && isfinite(row.ceiling_ft) && row.ceiling_ft >= ceiling_floor, collect(CSV.File(sweep)))
    score(row) = ceiling_floor > 0 ? (row.so2_payload_lb, -row.ceiling_ft) : (row.ceiling_ft, 0.0)
    peak = points[argmax(score.(points))]
    ac = TASOPT.quickload_aircraft(model)
    weight = ac.parg[igWMTO] / TASOPT.lbf_to_N
    area = ac.wing.layout.S / TASOPT.ft_to_m^2
    ld = point_lift_to_drag(peak)
    tw = ac.parg[igneng] * ac.pare[ieFe, ipstatic, 1] / ac.parg[igWMTO]
    values = (peak.ceiling_ft, peak.so2_payload_lb, peak.mach, weight,
              area, weight / area, ac.wing.layout.span^2 / ac.wing.layout.S, ld, tw)
    decimals = (0, 0, 2, 0, 1, 2, 2, 2, 3)
    cells = [format_value(value, digits; commas=i in (1, 2, 4))
             for (i, (value, digits)) in enumerate(zip(values, decimals))]
    return join([condition; cells], " & ") * " \\\\"
end

function write_table(phase, latitude, stem; ceiling_floor=0)
    rows = String[]
    suffix = ceiling_floor > 0 ? "_payload_$(Int(ceiling_floor))ft" : ""
    metric = ceiling_floor > 0 ? "maximum payload at or above $(format_value(ceiling_floor, 0; commas=true)) ft" : "service ceiling"
    note = ceiling_floor > 0 ? "Highest sampled payload reaching the ceiling floor; ties use the ceiling closest to the floor." : "Ceiling and Mach describe the best sampled service-ceiling point (500 ft/min) with at least 2,000 lb of SO\$_2\$ payload."
    for condition in CONDITIONS
        root = condition == "ISA" ? joinpath(RESULTS, "ISA") : joinpath(RESULTS, latitude, condition)
        name = replace(condition, "mean" => "Avg. day", "max_pressure" => "High pressure day", "min_pressure" => "Low pressure day", "hot" => "Hot day", "cold" => "Cold day")
        push!(rows, table_row(root, stem, name; ceiling_floor))
    end
    output = joinpath(OUTPUT, "phase$(phase)_$(latitude)_table$(suffix).txt")
    open(output, "w") do io
        println(io, raw"\begin{table}[htbp]" * "\n" * raw"\centering")
        println(io, "\\caption{Phase $phase $metric for ISA and $(chop(latitude))" * raw"$^\circ$N conditions.}")
        println(io, "\\label{tab:phase$(phase)_comparison$(suffix)}")
        print(io, HEADER)
        println(io, join(rows, "\n"))
        println(io, raw"\hline" * "\n" * raw"\end{tabular}")
        println(io, raw"\par\vspace{4pt}{\footnotesize " * note * "}")
        println(io, raw"\end{table}")
    end
    println("Saved: $output")
end

function write_baseline_weight_table()
    ac = TASOPT.quickload_aircraft(joinpath(RESULTS, "ISA", "models", "e175.toml"))
    g, f = ac.parg, ac.fuselage
    lb(w) = w / TASOPT.lbf_to_N
    mtow, payload, fuel = lb(g[igWMTO]), lb(g[igWpay]), lb(g[igWfuel])
    bow = mtow - payload - fuel
    # APM-2259, Table 2.1: E175 STD reference weights (lb).
    reference_bow, reference_mtow, reference_fuel = 47_399.0, 82_673.0, 20_785.0
    reference_payload = reference_mtow - reference_bow - reference_fuel
    components = ("Fuselage", "Wing", "Horizontal and vertical tails", "Engines",
                  "Nacelle", "Landing gear", "Electrical system", "APU", "Furnishings, systems, installations")
    semi = [8078.6, 7766.7, 927.5 + 1004.7, 6097.7, 1356.0, 3397.8, 1548.6, 598.9, 15815.2]
    fuselage = lb(f.shell.weight.W + f.cone.weight.W + f.floor.weight.W + f.window.W +
                  f.insulation.W + f.bendingmaterial_h.weight.W + f.bendingmaterial_v.weight.W)
    nacelle = lb(g[igWnace])
    engines = (lb(g[igWeng]) / (1 + g[igfpylon]) - nacelle) / (1 + g[igfeadd])
    accessories = g[igfeadd] * engines
    pylons = g[igfpylon] * (engines + accessories + nacelle)
    systems = lb(f.seat.W + f.fixed.W + f.added_payload.W + g[igWtesys] +
                 g[igWftank] + g[igWinsftank]) + accessories + pylons
    # wing.weight is structural; panel weights include fuel. Fuselage systems stay separate.
    tasopt = [fuselage, lb(ac.wing.weight), lb(ac.htail.weight + ac.vtail.weight), engines,
              nacelle, lb(ac.landing_gear.nose_gear.weight.W + ac.landing_gear.main_gear.weight.W),
              f.HPE_sys.W * mtow, lb(f.APU.W), systems]
    @assert isapprox(sum(tasopt), bow; atol=0.1) "Component weights do not sum to baseline BOW"
    semi_bow = sum(semi)
    semi_mtow = semi_bow + reference_payload + reference_fuel
    output = joinpath(OUTPUT, "baseline_mass_validation_comparison.txt")
    open(output, "w") do io
        function row(label, a, b; digits=1, bold=false)
            cells = [label, format_value(a, digits; commas=digits == 1), format_value(b, digits; commas=digits == 1)]
            bold && (cells = ["\\textbf{$cell}" for cell in cells])
            println(io, join(cells, " & "), " \\\\")
        end
        println(io, raw"\begin{table}[htbp]" * "\n" * raw"\centering")
        println(io, raw"\caption{Baseline BOW validation and component-weight distribution}")
        println(io, raw"\label{tab:baseline_mass_validation_comparison}" * "\n" * raw"\small")
        println(io, raw"\begin{tabular}{lcc}" * "\n" * raw"\hline")
        println(io, raw"\textbf{Component} & \textbf{Semi-empirical [lbs]} & \textbf{TASOPT [lbs]}", " \\\\", "\n", raw"\hline")
        for (label, a, b) in zip(components, semi, tasopt)
            row(label, a, b)
        end
        println(io, raw"\hline")
        row("Total BOW", semi_bow, bow; bold=true)
        row(raw"Reference BOW error [\%]", 100 * (semi_bow / reference_bow - 1), 100 * (bow / reference_bow - 1); digits=2, bold=true)
        println(io, raw"\hline")
        row("Design payload", reference_payload, payload; bold=true)
        row("Design fuel (including reserve)", reference_fuel, fuel; bold=true)
        row("Maximum usable fuel", reference_fuel, lb(g[igWfmax] * g[igrWfmax]); bold=true)
        row("Maximum takeoff weight", semi_mtow, mtow; bold=true)
        row(raw"Reference MTOW error [\%]", 100 * (semi_mtow / reference_mtow - 1), 100 * (mtow / reference_mtow - 1); digits=2, bold=true)
        println(io, raw"\hline" * "\n" * raw"\end{tabular}")
        println(io, raw"\end{table}")
    end
    println("Saved: $output")
end

mkpath(OUTPUT)
write_baseline_weight_table()
for (phase, latitude, stem) in TABLES
    write_table(phase, latitude, stem)
end
write_table(TABLES[2]...; ceiling_floor=41_000)

# Generate the manuscript configuration and mission tables from the same saved runs.
include(joinpath(@__DIR__, "generate_results_tables.jl"))
