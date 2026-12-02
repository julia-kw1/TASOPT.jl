module SideFrontStickfigData

import Pkg
const ROOT = normpath(joinpath(@__DIR__, ".."))
project_file = normpath(joinpath(ROOT, "..", "Project.toml"))
Base.active_project() == project_file || Pkg.activate(dirname(project_file); io=devnull)

using TASOPT, CSV, SHA
include(TASOPT.__TASOPTindices__)

if !isdefined(Main, :WorkflowPaths)
    Base.include(Main, joinpath(ROOT, "sizing code", "workflow_paths.jl"))
end
import Main: WorkflowPaths

# Load a fresh, local copy so an older Main.StickfigData in the REPL cannot interfere.
include("stickfig_data.jl")

# Inputs: start with the saved Phase 3 aircraft from the current 15N mean case.
# Change RESULT_DIR to results/ISA to use the ISA Phase 3 seed instead.
const RESULT_DIR = joinpath(ROOT, "results", "15N", "mean")
const MODEL_FILE = joinpath(RESULT_DIR, "models", "phase3_quicksave.jld2")
const OUTPUT_DIR = joinpath(RESULT_DIR, "outputs", "stickfig_data")
const SETTINGS = (
    engine_x_ft = nothing,       # Nacelle forward end; defaults to saved igxeng.
    engine_y_ft = nothing,       # Positive hub offset; defaults to saved igyeng.
    engine_z_ft = nothing,       # Defaults to local wing height + hub offset below.
    hub_above_wing_ft = 0.5,
    vtail_base_z_ft = nothing,   # Defaults to the saved vertical-tail base height.
    htail_z_ft = nothing,        # Defaults to the vertical-tail tip (T-tail).
    wing_dihedral_deg = 0.0,     # Phase 3's level-wing placement assumption.
    htail_dihedral_deg = 0.0,
    nacelle_width_ft = nothing,  # Defaults to TASOPT's diameter proxy, igdfan.
    nacelle_height_ft = nothing,
    nacelle_length_ft = nothing, # Defaults to saved iglnace.
    show_propellers = true,
    propeller_diameter_ft = 18.0, # Phase 3 assumes a 9 ft propeller radius.
    # Tire sizes are drawing inputs; TASOPT stores counts and gear positions only.
    nose_tire_diameter_ft = 2.0,
    nose_tire_width_ft = 0.6,
    main_tire_diameter_ft = 2.5,
    main_tire_width_ft = 0.8,
    tire_gap_ft = 0.15,           # Clear gap between adjacent tires on one strut.
    gear_ground_z_ft = nothing,  # Default: -fuselage radius - saved nose leg length.
    section_points = 41,
)

# Coordinates are x aft, y lateral, z UP, relative to the fuselage centerline.
# Julia constructs geometry only. Python can later plot (x,z) or (y,z) in feet.
# These are unoccluded stick outlines, with zero incidence and twist. Symmetric
# sections use the model's box thickness/chord as a schematic thickness proxy.

function load_aircraft(model_file)
    # Register the saved CSV engine's callback types; do not run sizing or missions.
    code_dir = joinpath(ROOT, "sizing code")
    if !isdefined(Main, :SO2Payload)
        Base.include(Main, joinpath(code_dir, "so2_payload.jl"))
    end
    if !isdefined(Main, :GrobInstallation)
        Base.include(Main, joinpath(code_dir, "grob_installation.jl"))
    end
    return TASOPT.quickload_aircraft(model_file)
end

function add_series!(rows, view, component, x, y, z)
    length(x) == length(y) == length(z) || error("Unequal coordinate lengths: $component")
    series_id = isempty(rows) ? 1 : rows[end].series_id + 1
    for (point_index, (xi, yi, zi)) in enumerate(zip(x, y, z))
        all(isfinite, (xi, yi, zi)) || error("Nonfinite coordinate: $component")
        push!(rows, (
            view, series_id, component, plot_kind="path", point_index,
            x_ft=xi/ft_to_m, y_ft=yi/ft_to_m, z_ft=zi/ft_to_m,
        ))
    end
end

function fuselage_outlines!(rows, fuselage, n)
    layout = fuselage.layout
    Rfuse = layout.radius
    anose = layout.nose_radius
    btail = layout.tail_radius
    xnose = layout.x_nose
    xend = layout.x_end
    xblend1 = layout.x_start_cylinder
    xblend2 = layout.x_end_cylinder
    xnose < xblend1 <= xblend2 < xend || error("Invalid fuselage stations")
    Rfuse > 0 && anose > 0 && btail > 0 || error("Invalid fuselage shape")
    layout.n_webs == 0 && layout.bubble_lower_downward_shift == 0 ||
        error("This exporter currently assumes a symmetric single-bubble fuselage")

    # Use the same nose and tail laws as the top-view stickfig in output_plots.jl.
    xf = zeros(2n)
    zf = zeros(2n)
    dztail = layout.opt_tapers_to == "point" ? -Rfuse : -0.2Rfuse
    for i = 1:n
        fraci = (i-1)/(n-1)
        fracx = cos(0.5pi*fraci)
        xf[i] = xblend1 + (xnose-xblend1)*fracx
        zf[i] = Rfuse*max(0.0, 1-fracx^anose)^(1/anose)
        xf[i+n] = xblend2 + (xend-xblend2)*fraci
        zf[i+n] = Rfuse + dztail*fraci^btail
    end
    xoutline = [xf; reverse(xf); xf[1]]
    zoutline = [zf; -reverse(zf); zf[1]]
    add_series!(rows, "side", "fuselage", xoutline, zeros(length(xoutline)), zoutline)

    # Front-view silhouette of the maximum fuselage cross-section.
    theta = range(0, 2pi; length=2n+1)
    yf = Rfuse .* cos.(theta)
    zf = Rfuse .* sin.(theta)
    add_series!(rows, "front", "fuselage", fill(xblend1, length(theta)), yf, zf)
end

function section_outline(xle, chord, zcenter, thickness_to_chord, n)
    # Closed symmetric NACA four-digit thickness law; not a fitted airfoil OML.
    x = zeros(n)
    dz = zeros(n)
    for i = 1:n
        f = 0.5*(1-cos(pi*(i-1)/(n-1)))
        x[i] = xle + chord*f
        dz[i] = 5*thickness_to_chord*chord*(0.2969*sqrt(f)-0.1260*f-
            0.3516*f^2+0.2843*f^3-0.1036*f^4)
    end
    xoutline = [x; reverse(x); x[1]]
    zoutline = [zcenter .+ dz; zcenter .- reverse(dz); zcenter+dz[1]]
    return xoutline, zoutline
end

function horizontal_surface!(rows, name, y, chord, xle, z, tc, n)
    all(chord .> 0) && all(tc .> 0) || error("Invalid $name sections")

    # Front: spanwise upper and lower thickness envelopes, mirrored left/right.
    for side in (-1, 1)
        suffix = side == 1 ? "right" : "left"
        halfheight = 0.5 .* tc .* chord
        xoutline = [xle .+ 0.3chord; reverse(xle .+ 0.3chord); xle[1]+0.3chord[1]]
        youtline = side .* [y; reverse(y); y[1]]
        zoutline = [z .+ halfheight; reverse(z .- halfheight); z[1]+halfheight[1]]
        add_series!(rows, "front", "$(name)_$suffix", xoutline, youtline, zoutline)
    end

    # Side: root/break/tip sections and projected leading/trailing edges.
    # Both sides project identically, so export one side only.
    for i in eachindex(y)
        xsection, zsection = section_outline(xle[i], chord[i], z[i], tc[i], n)
        add_series!(rows, "side", "$(name)_section_$i", xsection,
            fill(y[i], length(xsection)), zsection)
    end
    add_series!(rows, "side", "$(name)_leading_edge", xle, y, z)
    add_series!(rows, "side", "$(name)_trailing_edge", xle .+ chord, y, z)
end

function wing_outlines!(rows, wing, settings)
    co = wing.layout.root_chord
    cs = co*wing.inboard.λ
    ct = co*wing.outboard.λ
    bo = wing.layout.root_span
    bs = wing.layout.break_span
    b = wing.layout.span
    0 <= bo < bs < b || error("Expected wing root < break < tip span")

    # Same 40%-chord sweep axis and three stations as the top-view stickfig.
    y = [bo/2, bs/2, b/2]
    chord = [co, cs, ct]
    dx = wing.layout.box_x
    tanL = tand(wing.layout.sweep)
    xle = dx .+ tanL .* (y .- bo/2) .- 0.40chord
    z = wing.layout.z .+ (y .- bo/2).*tand(settings.wing_dihedral_deg)
    tc = [wing.inboard.cross_section.thickness_to_chord,
        wing.outboard.cross_section.thickness_to_chord,
        wing.outboard.cross_section.thickness_to_chord]
    horizontal_surface!(rows, "wing", y, chord, xle, z, tc, settings.section_points)
end

function tail_outlines!(rows, htail, vtail, settings)
    vtail.ntails == 1 || error("This exporter currently assumes one vertical tail")
    bv = vtail.layout.span
    cov = vtail.layout.root_chord
    ctv = cov*vtail.outboard.λ
    zv = settings.vtail_base_z_ft === nothing ? vtail.layout.z :
        settings.vtail_base_z_ft*ft_to_m
    bv > 0 && cov > 0 && ctv > 0 || error("Invalid vertical-tail dimensions")

    # Vertical tail: root and tip use the same 40%-chord sweep convention.
    dx = vtail.layout.box_x
    xt = dx + bv*tand(vtail.layout.sweep)
    xv = [dx-0.4cov, xt-0.4ctv, xt+0.6ctv, dx+0.6cov, dx-0.4cov]
    zvoutline = [zv, zv+bv, zv+bv, zv, zv]
    add_series!(rows, "side", "vertical_tail", xv, zeros(5), zvoutline)
    tcv = vtail.outboard.cross_section.thickness_to_chord
    yv = 0.5tcv .* [-cov, -ctv, ctv, cov, -cov]
    add_series!(rows, "front", "vertical_tail",
        [dx-0.1cov, xt-0.1ctv, xt-0.1ctv, dx-0.1cov, dx-0.1cov], yv, zvoutline)

    # Horizontal tail: match the area/span/chord construction in output_plots.jl.
    boh = htail.layout.root_span
    Sh = htail.layout.S
    bh = sqrt(Sh*htail.layout.AR)
    lambdah = htail.outboard.λ
    0 <= boh < bh && lambdah > 0 || error("Invalid horizontal-tail dimensions")
    coh = Sh/(boh + (bh-boh)*0.5*(1+lambdah))
    cth = coh*lambdah
    zh = settings.htail_z_ft === nothing ? zv+bv : settings.htail_z_ft*ft_to_m
    y = [boh/2, bh/2]
    chord = [coh, cth]
    xle = htail.layout.box_x .+ (y .- boh/2).*tand(htail.layout.sweep) .- 0.4chord
    z = zh .+ (y .- boh/2).*tand(settings.htail_dihedral_deg)
    tc = fill(htail.outboard.cross_section.thickness_to_chord, 2)
    horizontal_surface!(rows, "horizontal_tail", y, chord, xle, z, tc,
        settings.section_points)
end

function engine_outlines!(rows, ac, settings)
    parg = ac.parg
    parg[igneng] == 2 || error("This exporter currently assumes two symmetric engines")
    xe = settings.engine_x_ft === nothing ? parg[igxeng] : settings.engine_x_ft*ft_to_m
    ye = settings.engine_y_ft === nothing ? abs(parg[igyeng]) : settings.engine_y_ft*ft_to_m
    local_wing_z = ac.wing.layout.z +
        max(0.0, ye-ac.wing.layout.root_span/2)*tand(settings.wing_dihedral_deg)
    ze = settings.engine_z_ft === nothing ? local_wing_z+settings.hub_above_wing_ft*ft_to_m :
        settings.engine_z_ft*ft_to_m
    width = settings.nacelle_width_ft === nothing ? parg[igdfan] : settings.nacelle_width_ft*ft_to_m
    height = settings.nacelle_height_ft === nothing ? parg[igdfan] : settings.nacelle_height_ft*ft_to_m
    lnace = settings.nacelle_length_ft === nothing ? parg[iglnace] : settings.nacelle_length_ft*ft_to_m
    min(width, height, lnace, ye) > 0 || error("Invalid nacelle dimensions or lateral position")

    # Side: tapered nacelle outline, like the top-view engine sketch.
    xn = [xe, xe, xe+lnace, xe+lnace, xe]
    zn = ze .+ [-height/2, height/2, height/3, -height/3, -height/2]
    add_series!(rows, "side", "engine_nacelle", xn, fill(ye, 5), zn)

    # Front: nacelle opening, with an optional propeller disk at the forward end.
    theta = range(0, 2pi; length=2settings.section_points+1)
    for side in (-1, 1)
        suffix = side == 1 ? "right" : "left"
        yn = side*ye .+ width/2 .* cos.(theta)
        zn = ze .+ height/2 .* sin.(theta)
        add_series!(rows, "front", "engine_nacelle_$suffix", fill(xe, length(theta)), yn, zn)
        if settings.show_propellers
            radius = settings.propeller_diameter_ft*ft_to_m/2
            radius > 0 || error("Propeller diameter must be positive")
            yp = side*ye .+ radius .* cos.(theta)
            zp = ze .+ radius .* sin.(theta)
            add_series!(rows, "front", "propeller_$suffix", fill(xe, length(theta)), yp, zp)
        end
    end
    if settings.show_propellers
        radius = settings.propeller_diameter_ft*ft_to_m/2
        add_series!(rows, "side", "propeller", [xe, xe], [ye, ye], [ze-radius, ze+radius])
    end
end

function tire_outlines!(rows, ac, settings)
    nose = ac.landing_gear.nose_gear
    main = ac.landing_gear.main_gear
    # One level contact plane for every tire; keep the CSV fuselage-center datum.
    # The saved nose leg measures belly-to-ground distance, not axle height.
    if settings.gear_ground_z_ft === nothing
        nose.length > 0 || error("Set gear_ground_z_ft when the saved nose leg has no length")
        ground_z = -ac.fuselage.layout.radius-nose.length
    else
        ground_z = settings.gear_ground_z_ft*ft_to_m
    end
    gap = settings.tire_gap_ft*ft_to_m
    gap >= 0 || error("Tire gap cannot be negative")
    # Include all four quadrants so the sampled tire bottom is exactly ground_z.
    theta = range(0, 2pi; length=4settings.section_points+1)

    for (name, gear, diameter_ft, width_ft) in (
        ("nose", nose, settings.nose_tire_diameter_ft, settings.nose_tire_width_ft),
        ("main", main, settings.main_tire_diameter_ft, settings.main_tire_width_ft),
    )
        nstruts = gear.number_struts
        nwheels = gear.wheels_per_strut
        nstruts > 0 && nwheels > 0 || error("Missing $name gear strut/wheel counts")
        diameter = diameter_ft*ft_to_m
        width = width_ft*ft_to_m
        diameter > 0 && width > 0 || error("Tire diameter and width must be positive")
        radius = diameter/2
        xwheel = gear.weight.x
        zcenter = ground_z+radius

        # weight.y is the strut center, not the center of each individual tire.
        # Multiple struts are mirrored across the centerline; tires sit abreast.
        if nstruts == 1
            strut_y = [gear.weight.y]
        else
            track = abs(gear.weight.y)
            track > 0 || error("Missing $name gear lateral position")
            strut_y = range(-track, track; length=nstruts)
        end
        for (strut_index, ystrut) in enumerate(strut_y), wheel_index = 1:nwheels
            ywheel = ystrut + (wheel_index-(nwheels+1)/2)*(width+gap)
            component = "tire_$(name)_$(strut_index)_$(wheel_index)"
            z = zcenter .+ radius .* sin.(theta)

            # Front: one oval per tire, using tire width and overall diameter.
            y = ywheel .+ width/2 .* cos.(theta)
            add_series!(rows, "front", component, fill(xwheel, length(theta)), y, z)

            # Side: tires at the same x/z overlap in this orthographic projection.
            x = xwheel .+ radius .* cos.(theta)
            add_series!(rows, "side", component, x, fill(ywheel, length(theta)), z)
        end
    end
end

"""Return side/front stick-figure series without modifying the saved aircraft."""
function geometry(ac; settings=SETTINGS)
    ac.is_sized[1] || error("The aircraft must be sized before exporting geometry")
    settings.section_points >= 3 || error("Use at least three section points")
    rows = NamedTuple[]
    fuselage_outlines!(rows, ac.fuselage, settings.section_points)
    wing_outlines!(rows, ac.wing, settings)
    tail_outlines!(rows, ac.htail, ac.vtail, settings)
    engine_outlines!(rows, ac, settings)
    tire_outlines!(rows, ac, settings)
    return rows
end

function run(; model_file=MODEL_FILE, output_dir=OUTPUT_DIR, settings=SETTINGS)
    model_sha256 = bytes2hex(open(sha256, model_file))
    ac = load_aircraft(model_file)
    bytes2hex(open(sha256, model_file)) == model_sha256 ||
        error("Aircraft changed while loading; rerun the export")
    provenance = (; model_file=abspath(model_file), model_sha256)
    rows = geometry(ac; settings)
    model_stem = replace(splitext(basename(model_file))[1], "_quicksave" => "")
    mkpath(output_dir)
    files = String[]
    # Finish all three exports before replacing any of the published CSVs.
    mktempdir(output_dir) do staging_dir
        staged_files = String[]
        for view in ("side", "front")
            data_file = joinpath(staging_dir, "$(model_stem)_$(view)_stickfig.csv")
            view_rows = [(; row..., provenance...) for row in rows if row.view == view]
            CSV.write(data_file, view_rows)
            push!(staged_files, data_file)
        end
        top_stem = splitext(basename(model_file))[1]
        push!(staged_files, StickfigData.save(ac, top_stem; output_dir=staging_dir, provenance))
        for (view, staged_file) in zip(("side", "front", "top"), staged_files)
            data_file = joinpath(output_dir, basename(staged_file))
            mv(staged_file, data_file; force=true)
            println("Successfully saved $view-view CSV in feet: $data_file")
            push!(files, data_file)
        end
    end
    return files
end

end

if abspath(PROGRAM_FILE) == (@__FILE__) || isinteractive()
    SideFrontStickfigData.run()
end
