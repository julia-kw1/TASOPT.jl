module WorkflowPaths

using TASOPT
using TOML
using SHA

const ROOT = normpath(joinpath(@__DIR__, ".."))
const MODELS = joinpath(ROOT, "models")
const ISA_MODELS = (:e175, :b737, :hybrid, :hybrid_no_interior,
    :hybrid_composite, :hybrid_composite_no_interior)

struct AtmosphereCase
    latitude::String
    scenario::String
    profile::Union{Nothing,TASOPT.atmosphere.AtmosphereProfile}
    fingerprint::String
end

const ACTIVE_CASE = Ref(AtmosphereCase("ISA", "", nothing, ""))
const RESULTS_DIRECTORY = Ref{Union{Nothing,String}}(nothing)

function configure_case!(; latitude="ISA", scenario="mean", atmos_path=nothing,
        results_dir=nothing)
    latitude in ("ISA", "15N", "60N") || error("Unknown atmosphere: $latitude")
    if latitude == "ISA"
        atmos_path === nothing || error("ISA does not use a CSV atmosphere.")
        ACTIVE_CASE[] = AtmosphereCase("ISA", "", nothing, "")
    else
        scenario in ("mean", "hot", "cold", "min_pressure", "max_pressure") ||
            error("Unknown atmosphere scenario: $scenario")
        atmos_path === nothing && error("Provide an atmosphere CSV for $latitude.")
        profile = TASOPT.atmosphere.load_atmosphere(atmos_path)
        fingerprint = bytes2hex(open(sha256, profile.source))
        ACTIVE_CASE[] = AtmosphereCase(latitude, scenario, profile, fingerprint)
    end
    RESULTS_DIRECTORY[] = results_dir === nothing ? nothing : abspath(results_dir)
    return ACTIVE_CASE[]
end

atmos_profile() = ACTIVE_CASE[].profile

function result_root(; isa=false)
    case = ACTIVE_CASE[]
    if !isa && RESULTS_DIRECTORY[] !== nothing
        return RESULTS_DIRECTORY[]
    end
    if !isa && case.latitude != "ISA"
        return joinpath(ROOT, "results", case.latitude, case.scenario)
    end
    return joinpath(ROOT, "results", "ISA")
end

function check_altitude_range(lower_m, upper_m)
    profile = atmos_profile()
    profile === nothing && return nothing
    TASOPT.atmos(lower_m / 1000.0, profile)
    TASOPT.atmos(upper_m / 1000.0, profile)
    return nothing
end

const MODEL_SPECS = Dict(
    :e175_input => (
        file = "e175_input.toml", title = "E175 input", result_stem = nothing,
        composite = false, show_radius = false,
    ),
    :b737_input => (
        file = "b737_input.toml", title = "B737 input", result_stem = nothing,
        composite = false, show_radius = false,
    ),
    :phase25_input => (
        file = "phase25_input.toml", title = "Phase 2.5 input", result_stem = nothing,
        composite = false, show_radius = false,
    ),
    :phase3_input => (
        file = "phase3_input.toml", title = "Phase 3 input", result_stem = nothing,
        composite = false, show_radius = false,
    ),
    :phase25 => (
        file = "phase25_quicksave.jld2", title = "Phase 2.5", result_stem = "phase25",
        composite = false, show_radius = false,
    ),
    :phase25_grob => (
        file = "phase25_grob_quicksave.jld2", title = "Phase 2.5 with CSV engines",
        result_stem = "phase25_grob", composite = false, show_radius = false,
    ),
    :phase3 => (
        file = "phase3_quicksave.jld2", title = "Phase 3 Grob with fixed CSV engines",
        result_stem = "phase3", composite = false, show_radius = false,
    ),
    :e175 => (
        file = "e175.toml", title = "E175", result_stem = "e175",
        composite = false, show_radius = false,
    ),
    :b737 => (
        file = "b737_cfm56_donor.toml", title = "B737 CFM56 donor", result_stem = nothing,
        composite = false, show_radius = false,
    ),
    :hybrid => (
        file = "e175_cfm56.toml", title = "E175 with CFM56", result_stem = "e175_cfm56",
        composite = false, show_radius = false,
    ),
    :hybrid_no_interior => (
        file = "e175_cfm56_no_interior.toml", title = "E175 with CFM56, Without Interior",
        result_stem = "e175_cfm56_no_interior", composite = false, show_radius = false,
    ),
    :hybrid_composite => (
        file = "e175_cfm56_composite.toml", title = "E175 with CFM56, Composites",
        result_stem = "e175_cfm56_composite", composite = true, show_radius = false,
    ),
    :hybrid_composite_no_interior => (
        file = "e175_cfm56_composite_no_interior.toml",
        title = "E175 with CFM56, Composites, Without Interior",
        result_stem = "e175_cfm56_composite_no_interior", composite = true,
        show_radius = false,
    ),
    :hybrid_reduced_radius_no_interior => (
        file = "e175_cfm56_reduced_radius_no_interior.toml",
        title = "E175 with CFM56, Without Interior",
        result_stem = "e175_cfm56_reduced_radius_no_interior", composite = false,
        show_radius = true,
    ),
    :hybrid_reduced_radius_composite_no_interior => (
        file = "e175_cfm56_reduced_radius_composite_no_interior.toml",
        title = "E175 with CFM56, Composites, Without Interior",
        result_stem = "e175_cfm56_reduced_radius_composite_no_interior",
        composite = true, show_radius = true,
    ),
    :wing_optimized => (
        file = "e175_cfm56_reduced_radius_composite_no_interior_wing_optimized.toml",
        title = "E175 with CFM56, Optimized Wing and Tail",
        result_stem = "e175_cfm56_reduced_radius_composite_no_interior_wing_optimized",
        composite = true, show_radius = true,
    ),
)

function model_spec(name::Symbol)
    haskey(MODEL_SPECS, name) || error("Unknown model: $name")
    return MODEL_SPECS[name]
end

function model_path(name::Symbol; isa=false)
    name in (:e175_input, :b737_input, :phase25_input, :phase3_input) && return joinpath(MODELS, model_spec(name).file)
    root = result_root(; isa)
    return joinpath(root, "models", model_spec(name).file)
end
model_title(name::Symbol) = model_spec(name).title
payload_mach_file(name::Symbol) = "$(model_spec(name).result_stem)_payload_mach_sweep.csv"
payload_range_file(name::Symbol) = "$(model_spec(name).result_stem)_payload_range_comparison.csv"
output_path(category::AbstractString, filename::AbstractString; isa=false) =
    joinpath(result_root(; isa), "outputs", category, filename)
image_path(category::AbstractString, filename::AbstractString; isa=false) =
    joinpath(result_root(; isa), "images", category, filename)

function require_model(name::Symbol)
    path = model_path(name)
    if ACTIVE_CASE[].latitude != "ISA" && name in ISA_MODELS && !isfile(path)
        copy_isa_baseline!(name)
    end
    isfile(path) || error("Missing model: $path")
    return path
end

function copy_isa_baseline!(name::Symbol)
    source = model_path(name; isa=true)
    isfile(source) || error("Missing ISA baseline: $source. Run its ISA build first.")
    destination = model_path(name)
    mkpath(dirname(destination))
    cp(source, destination; force=true)
    return destination
end

"""Refresh latitude-case baseline copies from the existing ISA quicksaves."""
function copy_isa_baselines!()
    ACTIVE_CASE[].latitude == "ISA" && return nothing
    for model in ISA_MODELS
        isfile(model_path(model; isa=true)) && copy_isa_baseline!(model)
    end
    return nothing
end

"""Add missing case-specific prerequisites without rebuilding the ISA baselines."""
function build_dependencies(requested)
    if ACTIVE_CASE[].latitude != "ISA"
        # These models are reused even if left selected in BUILD_MODELS.
        requested = filter(model -> !(model in ISA_MODELS), requested)
    end
    prerequisites = Dict(
        :hybrid => (:e175, :b737),
        :hybrid_no_interior => (:e175, :b737),
        :hybrid_composite => (:e175, :b737),
        :hybrid_composite_no_interior => (:e175, :b737),
        :hybrid_reduced_radius_no_interior => (:hybrid_no_interior,),
        :hybrid_reduced_radius_composite_no_interior =>
            (:hybrid_composite_no_interior, :hybrid_reduced_radius_no_interior),
        :wing_optimized => (:hybrid_reduced_radius_composite_no_interior, :b737),
        :phase25 => (:phase25_input,),
        :phase25_grob => (:phase25,),
    )
    builds = Symbol[]
    function add_model(model)
        model in builds && return nothing
        for dependency in get(prerequisites, model, ())
            if dependency == :phase25 && !(dependency in requested)
                isfile(model_path(dependency)) || error(
                    "Missing Phase 2.5 model: $(model_path(dependency)). Select :phase25 in BUILD_MODELS explicitly to optimize it.")
                continue
            end
            if dependency in requested || !isfile(model_path(dependency))
                dependency in (:e175, :b737, :phase25_input, :phase3_input) && !(dependency in requested) &&
                    error("Missing ISA baseline $(model_path(dependency)); build it explicitly first.")
                add_model(dependency)
            end
        end
        push!(builds, model)
        return nothing
    end
    foreach(add_model, requested)
    return builds
end

function ensure_directories()
    for root in unique([result_root(), result_root(; isa=true)])
        mkpath(joinpath(root, "models"))
        mkpath(joinpath(root, "logs"))
        for category in ("payload_mach", "payload_range", "radius_payload", "summary", "stickfig_data", "optimization")
            mkpath(joinpath(root, "outputs", category))
            mkpath(joinpath(root, "images", category))
        end
        mkpath(joinpath(root, "images", "other"))
    end
    copy_isa_baselines!()
    case = ACTIVE_CASE[]
    settings_file = joinpath(result_root(), "atmosphere.toml")
    settings = Dict("latitude" => case.latitude, "scenario" => case.scenario,
        "csv_path" => case.profile === nothing ? "" : case.profile.source,
        "csv_sha256" => case.fingerprint)
    open(settings_file, "w") do io
        TOML.print(io, settings)
    end
    return nothing
end

end
