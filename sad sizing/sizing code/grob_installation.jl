module GrobInstallation

using TASOPT, Printf
using ..WorkflowPaths
using ..SO2Payload
include(TASOPT.__TASOPTindices__)
include(joinpath(@__DIR__, "csv_engine.jl"))
include(joinpath(@__DIR__, "fixed_engine_weights.jl"))
using .CSVEngine
using .FixedEngineWeights
export install!, evaluate!, installed_hardware, run, load_installed, SETTINGS

# Complete installed propulsion-package weight; only nacelle geometry is inherited.
const SETTINGS = (
    installed_weight_lb_per_engine = 2_315.0,
    engine_length_in = 42.60,
    engine_width_in = 42.50,
    engine_height_in = 33.50,
    nacelle_pylon_wetted_area_ratio = nothing,
)
const ROOT = normpath(joinpath(@__DIR__, ".."))
const DECK = joinpath(ROOT, "data", "grob_engine_deck.csv")

function installed_hardware(ac; settings=SETTINGS)
    area_ratio = something(settings.nacelle_pylon_wetted_area_ratio, ac.parg[igrSnace])
    engine_length = settings.engine_length_in * in_to_m
    # Circumscribe the supplied width/height box; no propeller geometry is modeled.
    diameter = hypot(settings.engine_width_in, settings.engine_height_in) * in_to_m
    length = max(engine_length, 0.15 * area_ratio * diameter) # TASOPT tfweightwrap relation.
    # The shared mass slot holds the complete package: no separate nacelle mass
    # or installation multipliers. 2 * 2315 = 4630 lb, counted exactly once.
    return Installation(2, 2 * settings.installed_weight_lb_per_engine * lbf_to_N,
        0.0, diameter, length, area_ratio, 0.0, 0.0)
end

function install!(ac, deck::CSVEngine.Deck; settings=SETTINGS, preserve_mtow=true)
    previous_weight, previous_fuel = ac.parg[igWeng], ac.parg[igWfuel]
    hardware = installed_hardware(ac; settings)
    empty!(ac.engine.heat_exchangers)
    ac.parg[igWHXs] = 0.0
    # Phase 2.5 supplies compatibility arrays only. No donor turbofan solver is called.
    ac.engine = TASOPT.engine.Engine(TASOPT.engine.TurbofanModel("csv_deck",
        Calculator(deck), "fixed_installed", hardware, false),
        TASOPT.engine.EmptyData(), ac.engine.heat_exchangers)
    hardware(ac)
    # Preserve the donor MTOW rating while accounting for the engine-mass change.
    if preserve_mtow
        ac.parg[igWfuel] -= ac.parg[igWeng] - previous_weight
        ac.parg[igWfuel] > 0 || error("Installed propulsion leaves no fuel allowance at donor MTOW")
        ac.parg[[igxWfuel,igdxWfuel]] .*= ac.parg[igWfuel] / previous_fuel
    end
    ac.pare[ieConvFail, :, :] .= 0.0
    for ip in (ipstatic, iprotate)
        ac.engine.enginecalc!(ac, "off_design", 1, ip, true)
    end
    ac.is_sized .= false # Geometry is inherited; CSV mission performance is not evaluated.
    return ac
end

function evaluate!(ac, deck; so2_lb, cruise_distance_factor=1.5, dispersion_kg_s=0.5,
        iterations=80, atmosphere=WorkflowPaths.atmos_profile(), settings=SETTINGS,
        cruise_mach=nothing)
    install!(ac, deck; settings)
    # Mission 1 remains the sized donor until the installed mission has converged.
    ac.parm = hcat(ac.parm[:,1], ac.parm[:,1])
    ac.para = cat(ac.para[:,:,1:1], ac.para[:,:,1:1]; dims=3)
    ac.pare = cat(ac.pare[:,:,1:1], ac.pare[:,:,1:1]; dims=3)
    ac.parm[imWpay,2] = SO2Payload.size_tank(so2_lb).total_payload_lb * lbf_to_N
    if cruise_mach !== nothing
        ac.para[iaMach,ipclimbn:ipdescent1,2] .= cruise_mach
    end
    ac.is_sized .= true # The donor supplies the sized structure and geometry.
    duration_s = cruise_distance_factor * so2_lb * SO2Payload.LB_TO_KG / dispersion_kg_s
    try
        TASOPT.fly_mission!(ac, 2; itermax=iterations, atmos_profile=atmosphere,
            opt_prescribed_cruise_parameter="altitude", require_convergence=true,
            payload_release=(weight_N=so2_lb*lbf_to_N, duration_s))
        any(!iszero, ac.pare[ieConvFail,:,2]) && error("CSV engine calculation failed")
        ac.parm[imWTO,2] <= ac.parg[igWMTO] + 1.0 || error("Installed mission exceeds donor MTOW")
        # Keep every structural weight. Replace only the required mission fuel.
        old_mtow, old_fuel = ac.parg[igWMTO], ac.parg[igWfuel]
        ac.parm[:,1] .= ac.parm[:,2]
        ac.para[:,:,1] .= ac.para[:,:,2]
        ac.pare[:,:,1] .= ac.pare[:,:,2]
        ac.parg[igWMTO], ac.parg[igWfuel] = ac.parm[imWTO,1], ac.parm[imWfuel,1]
        ac.parg[igWpay] = ac.parm[imWpay,1]
        ac.parg[[igxWfuel,igdxWfuel]] .*= ac.parg[igWfuel] / old_fuel
        ac.fuselage.HPE_sys.W *= old_mtow / ac.parg[igWMTO]
        ac.parg[igRange] = ac.parm[imRange,1]
        ac.para[iafracW,:,:] .*= old_mtow / ac.parg[igWMTO]
        TASOPT.takeoff!(ac; printTO=false)
    catch
        ac.is_sized .= false
        rethrow()
    end
    return ac
end

function run(; input=WorkflowPaths.require_model(:phase25), deck_path=DECK,
        output=WorkflowPaths.model_path(:phase25_grob), settings=SETTINGS,
        cruise_distance_factor=1.5, dispersion_kg_s=0.5, iterations=80,
        cruise_mach=nothing, so2_lb=nothing)
    ac = TASOPT.quickload_aircraft(input)
    so2_lb = something(so2_lb, ac.parm[imWpay,1] / lbf_to_N / SO2Payload.size_tank(1.0).total_payload_lb)
    deck = CSVEngine.load_deck(deck_path)
    cruise_mach = something(cruise_mach,ac.para[iaMach,ipcruise1,1])
    altitude_ft = ac.para[iaalt,ipcruise1,1]/ft_to_m
    CSVEngine.cruise_in_deck(deck,altitude_ft,cruise_mach) ||
        error("No valid CSV cruise data at $(round(altitude_ft; digits=1)) ft and Mach $cruise_mach")
    evaluate!(ac, deck; so2_lb, cruise_distance_factor,
        dispersion_kg_s, iterations, settings, cruise_mach)
    roc = ac.para[iaROC,ipclimbn,1]
    roc >= 500 || error("Phase 2.5 donor achieves $(round(roc; digits=1)) ft/min at $(round(altitude_ft; digits=1)) ft with $so2_lb lb at Mach $cruise_mach. Required: 500 ft/min.")
    minimum(ac.para[iaROC,ipclimb1:ipclimbn,1]) > 0 ||
        error("Phase 2.5 donor cannot sustain positive climb throughout the installed mission")
    for ip in (ipcruise1,ipcruisen)
        drag = 0.5 * ac.pare[ierho0,ip,1] * ac.pare[ieu0,ip,1]^2 * ac.wing.layout.S * ac.para[iaCD,ip,1]
        thrust = ac.parg[igneng] * ac.pare[ieFe,ip,1]
        drag <= thrust * (1+1e-6) || error("Installed CSV engine falls short of required cruise thrust")
    end
    ac.parg[igWfuel] <= ac.parg[igWfmax]*ac.parg[igrWfmax] || error("Installed fuel exceeds tank capacity")
    ac.name = "Phase 2.5 with two Grob CSV engines"
    mkpath(dirname(output))
    TASOPT.quicksave_aircraft(ac, output)
    @printf("Installed two fixed CSV engines; total propulsion weight %.0f lb\n",
        ac.parg[igWeng] / lbf_to_N)
    @printf("TASOPT nacelle estimate: %.2f in diameter, %.2f in length\n",
        ac.parg[igdfan] / in_to_m, ac.parg[iglnace] / in_to_m)
    println("Saved: ", output)
    @printf("Verified CSV mission: %.0f lb SO2, %.0f ft, %.0f ft/min climb\n",
        so2_lb, ac.para[iaalt,ipclimbn,1]/ft_to_m, ac.para[iaROC,ipclimbn,1])
    return ac
end

# Include this module before loading the quicksave so JLD2 knows its callback types.
load_installed(path=WorkflowPaths.model_path(:phase25_grob)) = TASOPT.quickload_aircraft(path)

end
