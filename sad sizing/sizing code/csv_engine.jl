module CSVEngine

using TASOPT, CSV
include(TASOPT.__TASOPTindices__)
export Deck, load_deck, lookup, match_thrust, Calculator
const TAKEOFF_THRUST_LIMIT_LBF = 3700.0

struct Deck
    altitude_ft::Vector{Float64}
    mach::Vector{Float64}
    power::Vector{Float64}
    thrust_N::Array{Float64,3}       # Per engine; propeller efficiency already included.
    fuel_kg_s::Array{Float64,3}      # Per engine.
end

function load_deck(path)
    rows = CSV.File(path; select=[:altitude_ft, :mach, :power_setting,
        :thrust_lbs, :fuel_flow_lb_hr_per_engine], types=Float64)
    h = sort!(unique(rows.altitude_ft))
    m = sort!(unique(rows.mach))
    p = sort!(unique(rows.power_setting))
    hi, mi, pi = (Dict(value => i for (i, value) in enumerate(axis)) for axis in (h, m, p))
    thrust = fill(NaN, length(h), length(m), length(p))
    fuel = similar(thrust)
    fill!(fuel, NaN)
    for row in rows
        index = (hi[row.altitude_ft], mi[row.mach], pi[row.power_setting])
        thrust[index...] = row.thrust_lbs * lbf_to_N
        fuel[index...] = row.fuel_flow_lb_hr_per_engine * 0.45359237 / 3600
    end
    return Deck(h, m, p, thrust, fuel)
end

function bracket(axis, value)
    first(axis) <= value <= last(axis) || throw(DomainError(value,
        "Engine deck range is $(first(axis)) to $(last(axis))"))
    length(axis) == 1 && return (1, 1, 0.0)
    lo = clamp(searchsortedlast(axis, value), 1, length(axis) - 1)
    return lo, lo + 1, (value - axis[lo]) / (axis[lo + 1] - axis[lo])
end

# Require local full-power data for a prescribed cruise point.
function cruise_in_deck(deck::Deck, altitude_ft, mach)
    first(deck.altitude_ft) <= altitude_ft <= last(deck.altitude_ft) || return false
    first(deck.mach) <= mach <= last(deck.mach) || return false
    i,j,a = bracket(deck.altitude_ft,altitude_ft)
    k,l,b = bracket(deck.mach,mach)
    for (ih,wh) in ((i,1-a),(j,a)), (im,wm) in ((k,1-b),(l,b))
        wh*wm == 0 && continue
        all(isfinite,(deck.thrust_N[ih,im,end],deck.fuel_kg_s[ih,im,end])) || return false
    end
    return true
end

function lookup(deck::Deck, altitude_ft, mach, power)
    # Keep interpolation where possible; use the closest valid row across gaps.
    h = clamp(altitude_ft, first(deck.altitude_ft), last(deck.altitude_ft))
    m = clamp(mach, first(deck.mach), last(deck.mach))
    p = clamp(power, first(deck.power), last(deck.power))
    i, j, a = bracket(deck.altitude_ft, h)
    k, l, b = bracket(deck.mach, m)
    n, o, c = bracket(deck.power, p)
    thrust, fuel = 0.0, 0.0
    for (ih, wh) in ((i, 1-a), (j, a)), (im, wm) in ((k, 1-b), (l, b)),
            (ip, wp) in ((n, 1-c), (o, c))
        weight = wh * wm * wp
        weight == 0 && continue
        thrust += weight * deck.thrust_N[ih, im, ip]
        fuel += weight * deck.fuel_kg_s[ih, im, ip]
    end
    all(isfinite, (thrust, fuel)) || return nearest_valid(deck, h, m, p)
    return (thrust_N=thrust, fuel_kg_s=fuel, power=Float64(p))
end

function nearest_valid(deck::Deck, altitude_ft, mach, power)
    # Prefer the requested throttle, then distance in altitude/Mach grid steps.
    dh = length(deck.altitude_ft) > 1 ? deck.altitude_ft[2]-deck.altitude_ft[1] : 1.0
    dm = length(deck.mach) > 1 ? deck.mach[2]-deck.mach[1] : 1.0
    for ip in sortperm(abs.(deck.power .- power))
        best, distance = nothing, Inf
        for im in eachindex(deck.mach), ih in eachindex(deck.altitude_ft)
            thrust, fuel = deck.thrust_N[ih,im,ip], deck.fuel_kg_s[ih,im,ip]
            isfinite(thrust) && isfinite(fuel) && thrust >= 0 && fuel >= 0 || continue
            d = ((altitude_ft-deck.altitude_ft[ih])/dh)^2 + ((mach-deck.mach[im])/dm)^2
            if d < distance
                distance = d
                best = (thrust_N=thrust, fuel_kg_s=fuel, power=deck.power[ip])
            end
        end
        best === nothing || return best
    end
    error("Engine deck contains no valid thrust/fuel pairs")
end

function match_thrust(deck::Deck, altitude_ft, mach, required_N)
    isfinite(required_N) || throw(DomainError(required_N, "Nonfinite requested engine thrust"))
    points = sort([lookup(deck, altitude_ft, mach, p) for p in deck.power]; by=p -> p.thrust_N)
    thrust = [point.thrust_N for point in points]
    # Below minimum thrust, use the deck's idle point (including negative descent demand).
    required_N <= first(thrust) && return first(points)
    required_N >= last(thrust) && return last(points)
    hi = searchsortedfirst(thrust, required_N)
    lo = hi - 1
    fraction = (required_N - thrust[lo]) / (thrust[hi] - thrust[lo])
    fuel = points[lo].fuel_kg_s + fraction * (points[hi].fuel_kg_s - points[lo].fuel_kg_s)
    power = deck.power[lo] + fraction * (deck.power[hi] - deck.power[lo])
    return (thrust_N=Float64(required_N), fuel_kg_s=fuel, power=power)
end

struct Calculator
    deck::Deck
end

function (calculator::Calculator)(ac, case::String, im::Int, ip::Int,
        initialize::Bool, iteration::Int=0)
    ac.pare[ieConvFail, ip, im] = 1.0
    h = ac.para[iaalt, ip, im] / ft_to_m
    mach = ac.para[iaMach, ip, im]
    deck = calculator.deck
    # Design calls match required thrust, without resizing anything. Cooling calls
    # and takeoff/climb use full deck power; turbine-temperature schedules are ignored.
    point = if case == "design" || (case == "off_design" && ip > ipclimbn)
        match_thrust(deck, h, mach, ac.pare[ieFe, ip, im])
    elseif case in ("off_design", "cooling_sizing")
        lookup(deck, h, mach, last(deck.power))
    else
        error("Unknown CSV engine calculation: $case")
    end
    if ip <= ipcutback && point.thrust_N > TAKEOFF_THRUST_LIMIT_LBF * lbf_to_N
        point = match_thrust(deck, h, mach, TAKEOFF_THRUST_LIMIT_LBF * lbf_to_N)
    end
    ac.pare[ieFe, ip, im] = point.thrust_N
    ac.pare[iemfuel, ip, im] = point.fuel_kg_s * ac.parg[igneng]
    ac.pare[ieTSFC, ip, im] = point.thrust_N > 0 ?
        TASOPT.gee * point.fuel_kg_s / point.thrust_N : 0.0
    # Legacy takeoff fuel uses mcore * ff. Retain a finite donor core-flow placeholder.
    core = max(ac.pare[iemcore, ip, im], 1.0e-6)
    ac.pare[iemcore, ip, im] = core
    ac.pare[ieff, ip, im] = point.fuel_kg_s / core
    ac.pare[ieConvFail, ip, im] = 0.0
    return nothing
end

end
