module atmosphere
using Roots
using CSV
export atmos, find_altitude_from_density, AtmosphereProfile, load_atmosphere

"""
    AtmosphereProfile

An altitude profile loaded once from a CSV. Altitudes are in metres ASL;
temperature, pressure, and density are in K, Pa, and kg/m³.
"""
struct AtmosphereProfile
    source::String
    altitude_m::Vector{Float64}
    temperature_K::Vector{Float64}
    pressure_Pa::Vector{Float64}
    density_kg_m3::Vector{Float64}
end

"""
    load_atmosphere(path)

Load a prepared atmosphere CSV. Each property may use a plain column name or
one of the `_mean`, `_min`, and `_max` scenario headers. The file must contain
one column per property and increasing, distinct altitude levels. CSV contents
are assumed to be valid; they are not checked on each atmosphere lookup.
"""
function load_atmosphere(path::AbstractString)
    data = CSV.File(path)
    function column(name)
        names = Symbol.(name .* ["", "_mean", "_min", "_max"])
        selected = only(filter(key -> key in propertynames(data), names))
        return Float64.(getproperty(data, selected))
    end
    return AtmosphereProfile(abspath(path), Float64.(data.altitude_m),
        column("temperature_K"), column("pressure_Pa"), column("density_kg_m3"))
end

"""
    atmos(h, profile::AtmosphereProfile)

Linearly interpolate a CSV profile at altitude `h` in km ASL. Queries outside
the supplied altitude range throw a `DomainError`; no extrapolation is used.
"""
function atmos(h::Float64, profile::AtmosphereProfile)
    z = h * 1000.0
    heights = profile.altitude_m
    first(heights) <= z <= last(heights) || throw(DomainError(z,
        "Atmosphere altitude must be within $(first(heights)) to $(last(heights)) m: $(profile.source)"))
    i = min(searchsortedlast(heights, z), length(heights) - 1)
    fraction = (z - heights[i]) / (heights[i+1] - heights[i])
    interpolate(values) = values[i] + fraction * (values[i+1] - values[i])
    T = interpolate(profile.temperature_K)
    p = interpolate(profile.pressure_Pa)
    ρ = interpolate(profile.density_kg_m3)
    a = sqrt(1.4 * p / ρ)
    μ = 1.78e-5 * (T / 288.2)^1.5 * (288.2 + 110.0) / (T + 110.0)
    return T, p, ρ, a, μ
end

"""
    atmos(h, ΔT)
    
Atmospheric functions ` T(h)`, `ρ(h)` etc
valid to `h`=20km, `p(h)` valid to `h`=70km.

Also calculates viscosity using Sutherland's law. Non-standard sea-level temperatures are allowed
with an ISA + ΔT like model.

Pass `profile=load_atmosphere(path)` to interpolate a prepared CSV instead.
In that case, `ΔT` is ignored and the CSV defines the available altitude range.

Units:
- [h]   = km ASL
- [T]   = Kelvin
- [p]   = Pa
- [ρ]   = kg/m^3
- [a]   = m/s
- [μ]   = kg/m-s 
"""
function atmos(h::Float64, ΔT::Float64 = 0.0; profile = nothing)

 profile === nothing || return atmos(h, profile)

 pSL = 1.0132e5 # Pa
 TSL_std    = 288.2    # K, standard sea level temperature
 Tpause = 216.65   # K
 Tblend = 2.0      # K (tropopause blending T range)
 Tlapse = -6.5     # K/km
 
 μSL  = 1.78e-5  # kg/m-s
 Tsuth = 110.0    # K
 
 cp  = 1004.0   # J/kg-K
 ɣ = 1.4 
 
 Tstd = log(1.0+exp((TSL_std+Tlapse*h-Tpause)/Tblend))*Tblend + Tpause
 T = Tstd + ΔT
 
 p = pSL*exp( - 0.11800*h /(1.0 + 0.0020*h) - 0.00198*h^2/(1.0 + 0.0006*h^2) )
 ρ = ɣ*p/((ɣ-1.0)*cp*T)
 a = sqrt(ɣ*p/ρ)
 μ = μSL * sqrt(T/TSL_std)^3 * (TSL_std+Tsuth)/(T+Tsuth)
 
 return T,p,ρ,a,μ

end # atmos

"""
    find_altitude_from_density(ρ::Float64, ΔT::Float64 = 0.0) 
    
Uses a non-linear solver to find the altitude corresponding to a given air density.

!!! details "🔃 Inputs and Outputs"
    **Inputs:**
    - `ρ::Float64`: air density (kg/m^3)
    - `ΔT::Float64`: temperature difference from standard atmosphere (K)
    
    **Outputs:**
    - `h::Float64`: altitude (km)
"""
function find_altitude_from_density(ρ::Float64, ΔT::Float64 = 0.0) 
    res(x) = atmos(x, ΔT)[3] - ρ #Residual for density
    h = find_zero(res, 0.0)
    return h
end

end
