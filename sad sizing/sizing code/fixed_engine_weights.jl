module FixedEngineWeights

using TASOPT
include(TASOPT.__TASOPTindices__)
export installed_weight, Installation

# Same installation-weight accounting for the CFM56 and CSV engines.
installed_weight(bare_N, nacelle_N, access, pylon) =
    (bare_N * (1 + access) + nacelle_N) * (1 + pylon)

struct Installation
    engine_count::Int
    bare_weight_N::Float64         # Total for all engines.
    nacelle_weight_N::Float64      # Total for all nacelles.
    diameter_m::Float64
    length_m::Float64
    wetted_area_ratio::Float64
    access_fraction::Float64
    pylon_fraction::Float64
end

function (installation::Installation)(ac)
    p = ac.parg
    p[igneng] = installation.engine_count
    p[igWebare] = installation.bare_weight_N
    p[igWnace] = installation.nacelle_weight_N
    p[igrSnace] = installation.wetted_area_ratio
    p[igfeadd] = installation.access_fraction
    p[igfpylon] = installation.pylon_fraction
    p[igWeng] = installed_weight(p[igWebare], p[igWnace], p[igfeadd], p[igfpylon])
    p[igdfan] = installation.diameter_m # Nacelle proxy, NOT propeller diameter.
    p[iglnace] = installation.length_m
    p[igfSnace] = installation.engine_count * installation.wetted_area_ratio *
        pi * installation.diameter_m^2 / (4 * ac.wing.layout.S)
    return nothing
end

end
