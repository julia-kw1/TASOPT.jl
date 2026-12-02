# Atmospheric properties

```@docs
TASOPT.atmos
```
This function can be used to return the atmospheric properties at a given altitude as follows:
```@setup atmos
using TASOPT.atmosphere
```
```@example atmos
h = 10.0 # km
T,p,ρ,a,μ = atmos(h)
T,p,ρ,a,μ
```

A prepared CSV can supply temperature, pressure, and density instead of the
equation-based atmosphere:

```julia
profile = TASOPT.atmosphere.load_atmosphere("profile.csv")
T, p, ρ, a, μ = atmos(10.0; profile=profile) # altitude in km ASL
TASOPT.size_aircraft!(ac; atmos_profile=profile)
TASOPT.fly_mission!(ac, 2; atmos_profile=profile)
```

Load the profile once and reuse it through an optimization or sweep. A single
call can alternatively supply `atmos_path="profile.csv"`. The CSV contains
`altitude_m`, `pressure_Pa`, `temperature_K`, and `density_kg_m3`. Prepared scenario
files may use `_mean`, `_min`, or `_max` property headers, with exactly one column
for each property. Values and increasing, distinct altitude levels are assumed
valid. All altitudes must be metres above sea level.

The supplied properties are linearly interpolated; density is used directly.
Speed of sound and viscosity retain the existing expressions. CSV temperature
overrides the mission takeoff temperature and is not shifted by an ISA offset.
Queries outside the file's altitude range throw a `DomainError`.

`find_altitude_from_density` retains the equation-based atmosphere. With a CSV,
use prescribed-altitude missions for consistent lift balance. The CSV integration
covers the sizing, flight mission, and fuselage-drag calculations; the separate
cryogenic thermal and legacy BADA routines retain their existing atmosphere.
