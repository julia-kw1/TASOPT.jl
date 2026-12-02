module FlightEnvelope

import Pkg
const ROOT = normpath(joinpath(@__DIR__, ".."))
project = normpath(joinpath(ROOT, "..", "Project.toml"))
Base.active_project() == project || Pkg.activate(dirname(project); io=devnull)
using TASOPT, CSV, SHA
include(TASOPT.__TASOPTindices__)

# Edit these inputs, or pass the aircraft and sweep paths as two command-line arguments.
const CASE_DIR = joinpath(ROOT, "results", "15N", "mean")
const MODEL_FILE = joinpath(CASE_DIR, "models", "phase3_quicksave.jld2")
const SWEEP_FILE = joinpath(CASE_DIR, "outputs", "payload_mach", "phase3_payload_mach_sweep.csv")
const SETTINGS = (
    mission=1, payload_fraction=0.5, fuel_fraction=0.5,
    takeoff_to_stall_ratio=1.2, dive_to_cruise_ratio=1.4,
    max_mach=0.55, points=151, ps_mach_points=81,
    grob_model_dir=normpath(joinpath(ROOT, "..", "..", "CSA", "Strato_Engine-python", "Python")),
    python="python",
    atmosphere_csv=joinpath(ROOT, "..", "data", "atmosphere", "15N", "tasopt_mean_atmosphere_15N.csv"),
) # atmosphere_csv=nothing selects TASOPT ISA. max_mach=nothing omits that limit.

function load_aircraft(file)
    # Register saved CSV-engine callback types, without running sizing.
    for (name, source) in ((:WorkflowPaths, "workflow_paths.jl"),
            (:SO2Payload, "so2_payload.jl"), (:GrobInstallation, "grob_installation.jl"))
        isdefined(Main, name) || Base.include(Main, joinpath(ROOT, "sizing code", source))
    end
    header = open(io -> String(read(io, 32)), file)
    saved = startswith(header, "HDF5-based Julia Data Format") || endswith(lowercase(file), ".jld2")
    ac = saved ? TASOPT.quickload_aircraft(file) : TASOPT.read_aircraft_model(file)
    ac.is_sized[1] || error("Supply a sized aircraft with saved takeoff speed and mission fuel")
    return ac
end

function grob_available_power(points, model_dir, python)
    script = joinpath(@__DIR__, "grob_envelope_power.py")
    return mktempdir() do dir
        input = joinpath(dir, "flight_points.csv")
        output = joinpath(dir, "propulsive_power.txt")
        CSV.write(input, ((; point.altitude_ft, point.mach) for point in points))
        Base.run(`$python $script $model_dir $input $output`)
        return parse.(Float64, readlines(output))
    end
end

"""Evaluate rated-power specific excess power at the plotting points."""
function power_grid(ac, im, weight, area, heights, limits, ambient, settings, mach_points)
    rows = NamedTuple{(:altitude_ft, :speed_index, :mach, :ps_fpm), Tuple{Float64, Int, Float64, Float64}}[]
    engine = Main.GrobInstallation.CSVEngine
    if !(ac.engine.enginecalc! isa engine.Calculator)
        println("Skipping specific excess power: the direct Grob power model only applies to Grob installations.")
        return rows
    end
    model_dir = get(settings, :grob_model_dir, SETTINGS.grob_model_dir)
    if model_dir === nothing || !isfile(joinpath(model_dir, "strato_engine", "engine.py"))
        println("Skipping specific excess power: set grob_model_dir to the Strato_Engine-python/Python directory.")
        return rows
    end
    # Fit CD = CD0 + kCL² to the saved cruise drag split. Hold both coefficients fixed.
    cl, cd, cdi = ac.para[[iaCL, iaCD, iaCDi], ipcruise1, im]
    if !(all(isfinite, (cl, cd, cdi)) && cl > 0 && cd > cdi > 0)
        println("Skipping specific excess power: saved cruise drag coefficients are invalid.")
        return rows
    end
    cd0, k = cd-cdi, cdi/cl^2
    points = NamedTuple{(:altitude_ft, :speed_index, :mach, :required_W), Tuple{Float64, Int, Float64, Float64}}[]
    max_mach = settings.max_mach
    for height in heights
        _, _, rho, sound, _ = ambient(height)
        stall, dive = limits(height)
        right = max_mach === nothing ? dive : min(dive, max_mach)
        for (index, mach) in enumerate(range(stall, right; length=mach_points))
            speed = mach*sound
            qs = 0.5rho*speed^2*area
            drag = qs*(cd0 + k*(weight/qs)^2)
            push!(points, (; altitude_ft=height, speed_index=index, mach, required_W=drag*speed))
        end
    end
    available = grob_available_power(points, model_dir, get(settings, :python, SETTINGS.python))
    for (point, per_engine_W) in zip(points, available)
        excess_W = ac.parg[igneng]*per_engine_W - point.required_W
        push!(rows, (; point.altitude_ft, point.speed_index, point.mach,
            ps_fpm=excess_W/weight*60/ft_to_m))
    end
    return rows
end

"""Constant-KCAS stall, constant-q dive, and maximum ceiling from the selected sweep."""
function run(model_file=MODEL_FILE, sweep_file=SWEEP_FILE; settings=SETTINGS, output_dir=nothing)
    ac = load_aircraft(model_file)
    im = settings.mission
    1 <= im <= size(ac.parm, 2) || error("Mission index is absent from this aircraft")
    0 <= settings.payload_fraction <= 1 && 0 <= settings.fuel_fraction <= 1 || error("Invalid loading fractions")
    settings.points >= 2 || error("Use at least two curve points")
    ps_mach_points = get(settings, :ps_mach_points, SETTINGS.ps_mach_points)
    ps_mach_points >= 2 || error("Use at least two Mach samples for specific excess power")
    settings.takeoff_to_stall_ratio > 0 && settings.dive_to_cruise_ratio > 0 || error("Speed ratios must be positive")
    settings.max_mach === nothing || settings.max_mach > 0 || error("Maximum Mach must be positive")

    # Derive CLmax independently for THIS aircraft: TASOPT takeoff speed is V2=1.2Vs.
    mtow, area = ac.parg[igWMTO], ac.wing.layout.S
    vtakeoff = ac.pare[ieu0, iptakeoff, im]
    rho_to, p_to = ac.pare[ierho0, iptakeoff, im], ac.pare[iep0, iptakeoff, im]
    all(x -> isfinite(x) && x > 0, (mtow, area, vtakeoff, rho_to, p_to)) || error("Missing sized takeoff data")
    clmax = 2mtow/(rho_to*(vtakeoff/settings.takeoff_to_stall_ratio)^2*area)
    bow = mtow-ac.parg[igWpay]-ac.parg[igWfuel]
    payload = settings.payload_fraction*ac.parg[igWpaymax]
    fuel = settings.fuel_fraction*ac.parm[imWfuel, im]
    weight = bow+payload+fuel
    bow > 0 && payload >= 0 && fuel >= 0 && 0 < weight <= mtow+1 || error("Invalid reference loading")

    # Fix KCAS at the reference-weight stall speed in the saved takeoff atmosphere.
    vstall = sqrt(2weight/(rho_to*area*clmax))
    mstall_to = vstall/sqrt(1.4p_to/rho_to)
    mstall_to < 1 || error("The constant-KCAS relation requires a subsonic stall anchor")
    qc_stall = p_to*((1+0.2mstall_to^2)^3.5-1) # Impact pressure, NOT dynamic q.
    _, p0, _, a0, _ = TASOPT.atmos(0.0)
    stall_kcas = a0*sqrt(5*((qc_stall/p0+1)^(2/7)-1))*3600/1852

    profile = settings.atmosphere_csv === nothing ? nothing : TASOPT.atmosphere.load_atmosphere(settings.atmosphere_csv)
    ambient(h_ft) = TASOPT.atmos(h_ft*ft_to_m/1000; profile)
    cruise_alt = ac.para[iaalt, ipcruise1, im]/ft_to_m
    _, _, rho_c, a_c, _ = ambient(cruise_alt)
    cruise_speed = ac.para[iaMach, ipcruise1, im]*a_c
    qmax = 0.5rho_c*(settings.dive_to_cruise_ratio*cruise_speed)^2

    sweep = CSV.File(sweep_file; types=Dict(:ceiling_ft => Float64))
    valid = filter(row -> !ismissing(row.ceiling_ft) && isfinite(row.ceiling_ft), collect(sweep))
    isempty(valid) && error("The selected sweep contains no finite ceiling_ft values")
    best = valid[argmax(getproperty.(valid, :ceiling_ft))]
    ceiling = best.ceiling_ft
    ceiling > 0 || error("Sweep ceiling must be above sea level")
    ambient(0.0); ambient(ceiling) # Reject atmosphere coverage gaps; do not extrapolate.
    limits(h) = begin
        _, p, rho, sound, _ = ambient(h)
        (sqrt(5*((qc_stall/p+1)^(2/7)-1)), sqrt(2qmax/rho)/sound)
    end

    heights = collect(range(0.0, ceiling; length=settings.points))
    cap = settings.max_mach
    # Add the q/Mach junction if an optional maximum Mach is specified.
    if cap !== nothing && limits(0.0)[2] < cap < limits(ceiling)[2]
        lo, hi = 0.0, ceiling
        for _ in 1:40
            mid = (lo+hi)/2
            if limits(mid)[2] < cap; lo = mid; else; hi = mid; end
        end
        push!(heights, (lo+hi)/2)
        sort!(heights)
    end

    metadata = (; aircraft=ac.name, model_file=abspath(model_file), sweep_file=abspath(sweep_file),
        atmosphere=profile === nothing ? "TASOPT ISA" : profile.source,
        reference_weight_lb=weight/lbf_to_N, payload_lb=payload/lbf_to_N, fuel_lb=fuel/lbf_to_N,
        clmax, stall_kcas, q_limit_Pa=qmax, ceiling_ft=ceiling,
        ceiling_source_mach=best.mach, ceiling_source_payload_lb=best.payload_lb,
        takeoff_to_stall_ratio=settings.takeoff_to_stall_ratio, dive_to_cruise_ratio=settings.dive_to_cruise_ratio,
        max_mach=cap === nothing ? NaN : cap)
    rows = NamedTuple[]
    add(series, mach, height) = push!(rows, (; series, mach, altitude_ft=height, metadata...))
    for height in heights
        left, right = limits(height)
        bound = cap === nothing ? right : min(right, cap)
        left <= bound || error("Stall exceeds the specified speed limit at $height ft")
        add("stall", left, height)
        add("q_limit", cap === nothing || right <= cap*(1+1e-10) ? right : NaN, height)
        cap === nothing || add("max_mach", cap <= right*(1+1e-10) ? cap : NaN, height)
    end
    left, right = limits(ceiling)
    add("ceiling", left, ceiling)
    add("ceiling", cap === nothing ? right : min(right, cap), ceiling)
    stem = replace(splitext(basename(model_file))[1], "_quicksave" => "")
    output_dir = output_dir === nothing ? joinpath(dirname(dirname(abspath(model_file))), "outputs", "flight_envelope") : output_dir
    mkpath(output_dir)
    file = joinpath(output_dir, "$(stem)_flight_envelope.csv")
    CSV.write(file, rows)
    power_rows = Base.invokelatest(power_grid, ac, im, weight, area, heights, limits,
        ambient, settings, ps_mach_points)
    power_file = joinpath(output_dir, "$(stem)_flight_envelope_ps.csv")
    CSV.write(power_file, power_rows; header=[:altitude_ft, :speed_index, :mach, :ps_fpm])
    if hasproperty(best, :model_sha256) && best.model_sha256 != bytes2hex(open(sha256, model_file))
        println("Note: sweep references a different model snapshot; using its saved maximum as requested.")
    end
    println("Reference weight: $(round(weight/lbf_to_N; digits=1)) lb; takeoff-derived CLmax: $(round(clmax; digits=4))")
    println("Stall: $(round(stall_kcas; digits=1)) KCAS; q limit: $(round(qmax; digits=1)) Pa; sweep ceiling: $ceiling ft")
    println("Ceiling is the sweep maximum, not recomputed at the reference weight. No performance solves were run.")
    println("Successfully saved: ", abspath(file))
    println("Successfully saved: ", abspath(power_file))
    return (; rows, metadata, file, power_file)
end

end

if abspath(PROGRAM_FILE) == (@__FILE__) || isinteractive()
    length(ARGS) in (0, 2) || error("Usage: julia flight_envelope.jl [aircraft_file sweep_csv]")
    isempty(ARGS) ? FlightEnvelope.run() : FlightEnvelope.run(ARGS[1], ARGS[2])
end
