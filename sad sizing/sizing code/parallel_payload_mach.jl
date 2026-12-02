module ParallelPayloadMach

using Distributed
using ..WorkflowPaths
using ..PayloadMachSweep
using ..ExportSummary

function initialize_workers(worker_ids)
    files = [joinpath(@__DIR__, file) for file in (
        "workflow_paths.jl", "so2_payload.jl", "grob_installation.jl", "payload_mach_sweep.jl")]
    push!(files, joinpath(@__DIR__, "..", "plotting code", "export_summary.jl"))
    push!(files, joinpath(@__DIR__, "parallel_payload_mach.jl"))
    Distributed.remotecall_eval(Main, worker_ids, quote
        for file in $files
            Base.include(Main, file)
        end
    end)
end

function compute_columns(sweeps, pool)
    jobs = [(i, mach) for (i, sweep) in pairs(sweeps) for mach in sweep.mach]
    columns = pmap(pool, jobs; batch_size=1) do (i, mach)
        PayloadMachSweep.run_column(sweeps[i], mach)
    end
    return jobs, columns
end

"""Share all selected atmosphere/Mach jobs among three single-threaded workers."""
function run(models; latitudes, scenarios, payload_values_lb, mach_values,
        settings=PayloadMachSweep.Settings(), worker_count::Int=3, results_root=nothing,
        model_directory=nothing)
    worker_count > 0 || error("worker_count must be positive.")
    isempty(models) && return nothing
    sweeps = NamedTuple[]
    for latitude in unique(latitudes), scenario in (latitude == "ISA" ? ["mean"] : unique(scenarios))
        csv_scenario = replace(scenario, "min_pressure"=>"min_p", "max_pressure"=>"max_p")
        atmos_path = latitude == "ISA" ? nothing : joinpath(WorkflowPaths.ROOT, "..", "data",
            "atmosphere", latitude, "tasopt_$(csv_scenario)_atmosphere_$(latitude).csv")
        results_dir = results_root === nothing ? nothing : latitude == "ISA" ?
            joinpath(results_root, latitude) : joinpath(results_root, latitude, scenario)
        WorkflowPaths.configure_case!(; latitude, scenario, atmos_path, results_dir)
        WorkflowPaths.ensure_directories()
        for model in unique(models)
            push!(sweeps, PayloadMachSweep.prepare_sweep(model; payload_values_lb, mach_values,
                settings, model_directory))
        end
    end
    isempty(sweeps) && return nothing
    project = dirname(Base.active_project())
    worker_ids = addprocs(worker_count; exeflags=`--project=$project --threads=1`)
    try
        initialize_workers(worker_ids)
        println("Running payload/Mach columns on $(length(worker_ids)) workers.")
        jobs, columns = compute_columns(sweeps, CachingPool(worker_ids))
        for (i, sweep) in pairs(sweeps)
            selected = [column for (job, column) in zip(jobs, columns) if first(job) == i]
            PayloadMachSweep.finish_sweep(sweep, selected)
        end
        # Only the coordinator writes each case's summary, after its CSVs are complete.
        for root in unique([sweep.root for sweep in sweeps])
            selected = filter(sweep -> sweep.root == root, sweeps)
            PayloadMachSweep.activate_sweep!(first(selected))
            ExportSummary.run([sweep.config.model for sweep in selected];
                composite_density_factor=0.85, tank=settings.tank, model_directory)
        end
    finally
        rmprocs(worker_ids)
    end
    return nothing
end

end
