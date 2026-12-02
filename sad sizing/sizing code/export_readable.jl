module ReadableModels
using TASOPT
using ..WorkflowPaths

function run(model::Symbol)
    source = WorkflowPaths.require_model(model)
    stem = something(WorkflowPaths.model_spec(model).result_stem, splitext(basename(source))[1])
    output = joinpath(dirname(source), stem * "_readable.toml")
    save_aircraft_model(quickload_aircraft(source), output)
    println("Saved readable model: ", output)
    return output
end
end
