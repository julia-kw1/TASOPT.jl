# Edit these lists to choose which saved models and atmosphere cases to sweep.
models = [:phase3]
latitudes = ["15N"]
# Use the first latitude's mean-condition aircraft for every weather case.
model_directory = joinpath(@__DIR__, "results", first(latitudes), "mean", "models")
results_root = joinpath(@__DIR__, "results")

# scenarios = ["mean", "hot", "cold", "min_pressure", "max_pressure"]
# scenarios = ["mean", "hot", "cold"]
scenarios = ["mean"]
# scenarios = ["cold", "min_pressure", "max_pressure"]
payload_values_lb = collect(0:100.0:3_500.0)
mach_values = collect(0.35:0.01:0.55)
worker_count = 3

import Pkg
project = normpath(joinpath(@__DIR__, "..", "Project.toml"))
Base.active_project() == project || Pkg.activate(dirname(project); io=devnull)
import TASOPT
for file in ("workflow_paths.jl", "so2_payload.jl", "grob_installation.jl", "payload_mach_sweep.jl")
    include(joinpath(@__DIR__, "sizing code", file))
end
include(joinpath(@__DIR__, "plotting code", "export_summary.jl"))
include(joinpath(@__DIR__, "sizing code", "parallel_payload_mach.jl"))
settings = 
    PayloadMachSweep.Settings(mach_min=minimum(mach_values), 
    mach_max=maximum(mach_values),
    payload_min_lb=minimum(payload_values_lb),
    payload_max_lb=maximum(payload_values_lb),
    altitude_initial_upper_ft=50_500.0, 
    altitude_search_limit_ft=68_000.0,
    altitude_lower_ft=35_000.0,
    ps_altitude_ft=61_000.0)

ParallelPayloadMach.run(models; latitudes, scenarios, payload_values_lb, mach_values,
    settings, worker_count, model_directory, results_root)
