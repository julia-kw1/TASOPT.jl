module StickfigData

using TASOPT
using CSV
import Plots

using ..WorkflowPaths

function run(model::Symbol)
    aircraft = TASOPT.quickload_aircraft(WorkflowPaths.require_model(model))
    model_stem = splitext(WorkflowPaths.model_spec(model).file)[1]
    image_file = WorkflowPaths.image_path("stickfig_data", "$(model_stem)_stickfig.png")
    mkpath(dirname(image_file))
    Plots.savefig(TASOPT.stickfig(aircraft), image_file)
    println("Saved stick figure to: $image_file")
    data_file = save(aircraft, model_stem)
    println("Saved stick figure data in feet to: $data_file")
    return data_file
end

function save(aircraft, model_stem; output_dir=nothing, provenance=(;))
    # Omit drawing aids so each series describes aircraft geometry or a plotted point.
    geometry_plot = TASOPT.stickfig(
        aircraft; plot_obj = Plots.plot(show=false),
        annotate_text = false, annotate_length = false, annotate_group = false,
    )
    geometry_plot === nothing && error("Cannot export stick figure for an unsized aircraft")
    mean_aero_chord_ft = aircraft.wing.mean_aero_chord / TASOPT.ft_to_m
    mean_aero_chord_ft > 0 || error("Mean aerodynamic chord must be positive")
    rows = NamedTuple[]
    for (series_id, series) in enumerate(geometry_plot.series_list)
        plot_kind = series[:seriestype]
        plot_kind in (:path, :scatter, :shape) || continue
        label = string(series[:label])
        component = label == "wing_outline" ? "wing_outline" :
            label == "engine_nacelle" ? "engine_nacelle" :
            label == "NP" ? "neutral_point" :
            label == "CG movement" ? "cg_range" : "geometry"
        for (point_index, (x_m, y_m)) in enumerate(zip(series[:x], series[:y]))
            x_m isa Real && y_m isa Real || continue
            push!(rows, (;
                series_id,
                component,
                plot_kind = String(plot_kind),
                point_index,
                x_ft = x_m / TASOPT.ft_to_m,
                y_ft = y_m / TASOPT.ft_to_m,
                mean_aero_chord_ft,
                provenance...,
            ))
        end
    end
    isempty(rows) && error("Stick figure has no geometry to export")
    filename = "$(model_stem)_stickfig.csv"
    data_file = output_dir === nothing ? WorkflowPaths.output_path("stickfig_data", filename) :
        joinpath(output_dir, filename)
    mkpath(dirname(data_file))
    CSV.write(data_file, rows)
    return data_file
end

end
