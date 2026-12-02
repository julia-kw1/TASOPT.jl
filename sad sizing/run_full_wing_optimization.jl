# Edit the atmosphere lists and optimizer settings below.
latitudes = ["15N"]
scenarios = ["mean", "hot", "cold", "min_pressure", "max_pressure"]
# scenarios = ["mean", "hot"]

wing_optimizer = (
    maxeval=1500, tolerance=1.0e-5, warm_start=true,
    population_size=4, generations=6, random_seed=42,
    so2_dispersion=true, structural_payload_lb=11_000.0,
    altitude_lower_ft=41_000.0, altitude_upper_ft=74_000.0,
)
import Pkg
project = normpath(joinpath(@__DIR__, "..", "Project.toml"))
Base.active_project() == project || Pkg.activate(dirname(project); io=devnull)
import TASOPT
for file in ("workflow_paths.jl", "so2_payload.jl", "optimization_common.jl",
        "airframe_changes.jl", "cfm56_installation.jl", "wing_optimizer.jl")
    include(joinpath(@__DIR__, "sizing code", file))
end
dispersion = wing_optimizer.so2_dispersion ? (tank=SO2Payload.TankSpec(), rate_kg_s=0.5) : nothing
for latitude in latitudes, scenario in (latitude == "ISA" ? ["mean"] : scenarios)
    csv_scenario = replace(scenario, "min_pressure" => "min_p", "max_pressure" => "max_p")
    atmos_path = latitude == "ISA" ? nothing : joinpath(@__DIR__, "..", "data", "atmosphere",
        latitude, "tasopt_$(csv_scenario)_atmosphere_$(latitude).csv")
    WorkflowPaths.configure_case!(; latitude, scenario, atmos_path)
    println("Running wing optimization: $latitude / $scenario")
    WingOptimizer.run_workflow(; maxeval=wing_optimizer.maxeval, tolerance=wing_optimizer.tolerance,
        warm_start=wing_optimizer.warm_start, population_size=wing_optimizer.population_size,
        generations=wing_optimizer.generations, random_seed=wing_optimizer.random_seed,
        structural_payload_lb=wing_optimizer.structural_payload_lb,
        altitude_lower_ft=wing_optimizer.altitude_lower_ft, altitude_upper_ft=wing_optimizer.altitude_upper_ft, dispersion)
end
