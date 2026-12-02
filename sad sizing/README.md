# SAD sizing workflow

Open `run_sad_sizing.jl` in VS Code and select **Run SAD sizing workflow** from the Run and Debug menu. The runner activates the TASOPT project automatically, so it does not depend on the terminal's working directory.

Open `run_sad_sizing.jl` in VS Code and edit the model lists and `CONFIG` near the top.
Optimizer budgets and sweep grids are configured independently in `CONFIG`.

Phase 2.5 also runs from this file: select `:phase25` in `BUILD_MODELS` for the
rubber-cycle optimization with an installed CSV mission check, or `:phase25_grob`
to install and verify the two CSV engines on an existing saved aircraft.
The installer requires a saved Phase 2.5 model in the selected atmosphere.
It only optimizes the airframe when `:phase25` is explicitly selected. Edit
`CONFIG.phase25` for optimization settings and `sizing code/grob_installation.jl`
for engine dimensions, installed package weight, and nacelle wetted area. Disable
`RUN_ENGINE_DECK` for a Phase 2.5-only run; that switch exports the CFM56 deck.

Inputs are in `models/phase25_input.toml`. All Phase 2.5 model saves go to
`results/ISA/models` or `results/<latitude>/<scenario>/models`, and optimizer
history goes to that case's `outputs/optimization` folder. The old flat Phase 2.5
results were moved into `results/15N/mean`, their original atmosphere.
`READABLE_MODELS` selects additional TOML exports without running sizing.

Select `:phase3` in `BUILD_MODELS` for the Grob/Strato 2C airframe optimization.
It seeds from the last feasible model for the selected atmosphere and uses the
CSV engines for every sizing and mission calculation, with fixed hardware and
4,630 lb total installed engine weight. There are no engine-cycle variables.
`CONFIG.phase3` sets the evaluation budget and mission settings; payload analyses
remain off unless selected separately. The current runner selects Phase 3 only.

Phase 3 optimizes wing/fuselage geometry, both tail volumes, vertical-tail AR,
tail attachment position, wing-break fraction (0.25–0.55), horizontal-tail tip
chord (0.5–10 ft), vertical-tail taper (0.20–1.0), Mach, altitude
(65,000–70,000 ft), and SO2 payload. Wing area
is sized through the design CL; `CONFIG.phase3.initial_wing_area_ft2` sets the
starting area target, not a fixed area or additional constraint. Its default
`nothing` preserves the sized seed's CL instead of forcing a larger starting wing.
With `CONFIG.phase3.input = :last_saved`, the optimizer reads the current
case's `phase3_quicksave.jld2` or starts from `models/phase3_input.toml` if the
case has no save yet. Switch to the commented TOML input line to start from the
editable design. The TOML uses `Sizing.initial_mtow_lb` as the initial weight
guess, applies `Sizing.structural_density_factor` to its materials, and takes
the horizontal-tail tip chord from `Stabilizers.Htail.tip_chord`.
Saved readable/quicksave results remain in the atmosphere's results folder and
never overwrite the design input. Phase 3 no longer requires a Phase 2.5 rebuild
or engine-installation build.
The vertical-tail base follows the upper tailcone surface at its box station;
it is not locked to the fuselage centerline. The horizontal tail remains attached
to the fin tip.
Horizontal-tail sweep (0–40 degrees) and vertical-tail sweep (0–35 degrees)
are optimized independently. The horizontal tail follows the fin tip in x and z.
The vertical tail's root trailing edge cannot extend beyond the fuselage end;
its swept tip may extend farther aft. Its tip chord sets the horizontal-tail root
chord during each native sizing iteration, before structural weight and drag
calculations. The horizontal-tail area still comes from volume sizing; span,
taper and AR follow from that area and the two chords. Derived horizontal-tail
AR and taper retain their previous 3–8 and 0.20–1.0 limits. There is no chord
equality penalty. History records both sweeps, overhang, chords and derived AR.
Wing-root chord centerline z equals the fuselage radius (the fuselage top),
updated each sizing iteration. Wing roots lie within 0.06 in of y=0 (a 0.12 in
total gap preserves TASOPT's root aerodynamic panels). The wing must remain
at least 10 ft above ground. TASOPT's historical landing-gear correlations resize leg lengths and
gear mass during each weight iteration. The optional propeller geometry sets
the required leg length from the hub z, propeller radius, wing-height minimum,
and tailstrike requirement. The simple level model references nose-leg length
below the fuselage belly; ground-to-centerline height is radius plus nose-leg
length. Native main-gear dihedral corrections are retained. Strut/tire compression
is not modeled. Propeller hubs are assumed 0.5 ft (6 in)
above the wing, editable through `CONFIG.phase3.prop_hub_above_wing_ft`.
Defaults are a 9 ft propeller radius, 1 ft minimum blade/ground clearance, and
1 ft minimum leg length, editable in `CONFIG.phase3`. At 10 ft wing height, the
hub is 10.5 ft above ground and the blade tip has 1.5 ft clearance.
Hub lateral distance from the centerline is optimized (0–85 ft), with the hub
remaining within the wing semispan. Propeller blade clearance from the fuselage
is at least 1 ft, measured conservatively as `abs(engine y) - fuselage radius -
propeller radius`. This spacing also enters the existing OEI yaw and climb checks. Wing height
and hub/fuselage clearance, nose/main leg lengths, and total gear weight are
recorded in optimization history. Other aircraft retain their existing gear
behavior when `propeller` is omitted from `size_aircraft!` or `size_landing_gear!`.
Every feasible candidate outranks every infeasible one. Feasible scores are
`-SO2_lb/1000`; infeasible scores are `1 + sum(normalized violations)`, so extra
payload cannot compensate for a missed requirement. Only feasible candidates
can be saved. Nelder–Mead searches the 25 variables with payload first; absolute function tolerance
activates after feasibility and corresponds to `CONFIG.phase3.payload_tolerance_lb`
(25 lb by default). Termination status is saved in `phase3_optimizer_status.toml`.
Altitude bounds, minimum climb rate, minimum static margin, OEI gradient and
TOFL limit are editable in `CONFIG.phase3`; lowering altitude to 65,000 ft leaves
the 500 ft/min, 2% SM and 2.4% OEI requirements intact.
It enforces a 27 ft overall ground-to-top height (including gear, propellers,
wing dihedral and wing/tail thickness), 55–100 ft fuselage length, 170 ft span limit, 6 ft minimum
exterior fuselage diameter, high wing and T-tail, 500 ft/min climb margin,
2% minimum static margin at the worst flight/aft-CG condition, and the native
OEI vertical-tail authority limit. The simplified tail-control check is retained.
It also requires at least 2.4% OEI gear-up climb gradient at V2 and a dry, level,
zero-wind takeoff field length no greater than 5,300 ft to a 35 ft obstacle.
This leaves 600 ft within the 5,900 ft runway. The field-length screen includes
115% of the all-engine distance, OEI accelerate-go, and accelerate-stop, with
the decision speed balanced between the latter two. The planning calculation
uses the fixed CSV thrust at static/V2, TASOPT takeoff aero and friction,
failed-engine drag, estimated rudder trim drag (tail efficiency 0.8), and two
seconds each for rotation and rejected-takeoff reaction. It runs outside TASOPT
source and does not use the native ground-roll-only output as obstacle TOFL.
The 3,700 lbf per-engine takeoff cap remains.
Cruise cells must be supported by the local CSV data and required cruise thrust
must be available; intermediate flight points retain the nearest-valid fallback.
The objective is SO2 payload alone. Only feasible aircraft are exported.
Both Phase 2.5 and Phase 3 require the sized SO2 tank to fit within the
cylindrical cabin length and skin-adjusted inner fuselage diameter, including
the existing 0.1 m radial clearance on each side. They use the same tank geometry
for payload mass and fit checks. Violations are penalized and prevent saving a
candidate as feasible; dimensions and fit flags are recorded in the history CSV.

Phase 3 saves `phase3_quicksave.jld2`, an inspection-only `phase3_readable.toml`,
and `outputs/optimization/phase3_optimization_history.csv` in the active
atmosphere's results folder. Reload the quicksave to retain the CSV callbacks.

Phase 2.5 maximizes SO2 at 66,000 ft, with at least 1,000 lb and 500 ft/min climb margin,
and takeoff thrust at or below 3,700 lb per engine. Cruise duration is 1.5 times
the SO2 release duration at 0.5 kg/s, with 5% fuel reserve. Wing span is limited
to 170 ft and exterior fuselage diameter is at least 6 ft. Payload is the sole
objective; there is no MTOW cap or target-area penalty. Cruise Mach is optimized.
Its low-speed profile drag is a preliminary high-lift assumption. Objective
tolerance stopping activates only after a feasible aircraft is found; the search
then resumes from that aircraft using the remaining evaluation budget.

The engine is flat-rated: takeoff and altitude-climb temperatures are independent.
Cooling is sized against both ratings, and turbine metal temperature is checked.
The last two design variables are climb-entry/end temperatures in kelvin; the
input's equivalent temperature fractions can therefore exceed 1 or be negative.
Engine solves reuse nearby operating states. Cruise and descent use continuation
to their exact requested conditions;
nonconverged operating points remain infeasible.

`Sizing.initial_mtow_lb` is only the initial sizing iterate. The 0.85 structural
density factor uses the same preliminary equivalent-composite treatment as Phase
2. The Phase 2.5 optimizer retains TASOPT's cycle and fuel model, but uses the
Grob installed hardware weight and nacelle geometry. Each candidate is first
sized with TASOPT fuel, then flown with CSV thrust and fuel on the same structure
and geometry. Only candidates passing both stages can be saved. Cruise matches
required thrust below full throttle; climb requests full CSV throttle. Missing
cells use the nearest valid altitude/Mach row at the closest available throttle;
thrust and fuel come from that same row. Valid regions retain interpolation,
and requests beyond available thrust use the nearest endpoint. Out-of-range
coordinates use the deck boundary. These approximations are identified in the
sweep terminal output and CSV metadata. CSV takeoff thrust is throttled
to 3,700 lbf per engine, with fuel interpolated at that throttle. The installed
mission must stay within the donor MTOW and fuel capacity, with 500 ft/min at
66,000 ft. Installation updates mission fuel and takeoff weight while preserving
the sized airframe's structural weights. The history records both fuel models.

For both optimization and CSV installation, 2,315 lb per engine is the complete
installed package: 4,630 lb total,
with no extra nacelle, access, pylon, or heat-exchanger mass added. Nacelle geometry
and drag remain modeled separately.

`sizing code` contains sizing, propulsion, and mission calculations. Python plots,
Julia table generators, summary exports, and stick-figure exports are in
`plotting code`. The old standalone Phase 2.5 optimization/installation launchers
are replaced by the model selections in `run_sad_sizing.jl`.

- Models in `BUILD_MODELS` are rebuilt, except the six ISA copies in CSV cases.
  A feasible wing checkpoint is retained unless a higher-scoring feasible design is found.
- Missing derived-model prerequisites are built automatically in dependency order.
  Existing prerequisites are loaded from the selected case. E175, B737, and the
  four full-radius hybrid variants are copied from ISA into the latitude-case
  model folder. Their builders run only for an ISA case when explicitly selected
  in `BUILD_MODELS`.
- An empty payload-analysis list disables that analysis.
- `SUMMARY_MODELS` controls the comparison rows independently of the sweep lists.
- `RUN_ENGINE_DECK` controls the optional CFM56 engine-deck export.
- `RUN_SUMMARY` controls the final comparison CSV.

## Running only the payload/Mach sweeps

Edit the model, latitude, scenario, and grid lists at the top of
`run_payload_mach_sweeps.jl`, then run:

```powershell
julia --project=. "sad sizing/run_payload_mach_sweeps.jl"
```

`worker_count = 3` starts three single-threaded Julia worker processes. A shared
queue distributes Mach columns across the selected models and atmosphere cases;
each column evaluates all selected payloads. The coordinator loads each aircraft
and atmosphere once and writes the complete CSVs and summaries. Workers are
removed when the run finishes or a job fails. Extra Julia thread/process flags
are not needed when launching the runner.

The script uses existing sized models and runs ISA once. Each case saves its
sweep CSVs under `results/<latitude>/<scenario>/outputs/payload_mach` and rewrites
`outputs/summary/e175_cfm56_configuration_summary.csv` with the selected models.
ISA outputs go under `results/ISA`. Wing-optimized models must already exist in
each selected case's `models` folder.

Ceiling searches use a 100 ft altitude tolerance. Intermediate mission states and
altitude results are reused only within one aircraft/payload/Mach evaluation;
each new point and sweep starts with fresh caches. New CSVs save ceiling thrust
and drag so summaries do not rerun those missions. Aircraft and atmosphere hashes
prevent a summary from combining new sweep data with a changed model or profile.
Older CSVs retain the existing mission-based summary calculation.

## Repeating the wing optimization

For optimizer-only runs across atmosphere cases, edit `latitudes`, `scenarios`,
and `wing_optimizer` in `run_full_wing_optimization.jl`, then run:

```powershell
julia --project=. "sad sizing/run_full_wing_optimization.jl"
```

This runner uses the existing reduced-radius composite baseline in each case's
`models` folder. It runs ISA once, uses a dispersion rate of 0.5 kg/s when enabled,
and saves optimized models and warm-start checkpoints in their respective case
folders through the wing optimizer.

The SAD runner sizes each wing candidate for a conventional capability mission:
the configured structural maximum payload carried throughout a 950 nmi flight
starting cruise at 35,000 ft. It then flies a separate high-altitude SO₂ mission
on the same structure, tank capacity, MTOW, and fixed CFM56-7B27 engines. Cruise
time in that mission follows SO₂ mass divided by the configured dispersion rate;
its range is independent of the 950 nmi requirement. Cruise fuel uses the existing
half-SO₂ approximation, retaining the full tank mass and full payload during climb.
Edit `CONFIG.wing_optimizer.structural_payload_lb` to change the payload rating.
Mach and climb temperature fractions are independent optimization variables for
the two missions. Both must satisfy their fuel, takeoff-weight, engine-temperature,
and stability limits; the high-altitude mission also requires 500 ft/min ROC.

With `:wing_optimized` in `BUILD_MODELS`, run the workflow from the repository root:

```powershell
julia --project=. "sad sizing/run_sad_sizing.jl"
```

`CONFIG.wing_optimizer.maxeval` is a total budget for unique candidate evaluations,
including checkpoint validation. The workflow uses `population_size` starting
designs over `generations` rounds (defaults: four designs, two rounds). Each design
receives a short COBYLA search over the main variables. The next generation keeps
up to two distinct promising designs and perturbs their wing and tail geometry.
Feasible designs rank ahead of completed missions with constraint violations;
sizing and engine failures are never selected as parents. About 65% of the budget
is allocated to these searches, with the remainder used to refine the best feasible
aircraft, unlocking all variables when the remaining budget permits.

Set `warm_start = true` to reevaluate the saved wing under the selected atmosphere
and mission, or `false` to start from the reduced-radius composite input. All
candidates use the same baseline and loaded CSV profile; repeated designs reuse
cached results within that run. Only the best feasible model is saved. Keep
`random_seed`, the input/checkpoint models, CSV, and mission settings unchanged to
repeat a search. For a small check, use two designs, two generations, and 20–60
evaluations; these budgets verify execution rather than establish convergence.

With `CONFIG.wing_optimizer.so2_dispersion = false`, mission 2 carries its payload
throughout a fixed 750 nmi ceiling mission instead. The capability mission remains
unchanged. Saved models retain the capability mission as mission 1 and the
high-altitude mission as mission 2. The MTOW comparison allows 0.1% for sizing
iteration differences when a saved aircraft is reloaded.
The no-interior model retains zero floor and seat weight during sizing.

Mission payload may search from its configured lower bound up to the structural
rating. In dispersion mode the tank counts against
that rating. Edit `INITIAL_MISSION_PAYLOAD_LB`, `MINIMUM_MISSION_PAYLOAD_LB`, and
`PAYLOAD_SCORE_WEIGHT` near the top of `sizing code/wing_optimizer.jl`. The score
is altitude in feet plus `PAYLOAD_SCORE_WEIGHT` times 25,000 ft times the payload
fraction from the lower bound to `PAYLOAD_BONUS_CAP_LB`; the payload bonus stops
growing above that cap. Set `PAYLOAD_SCORE_WEIGHT = 0.0` to hold the mission at
`INITIAL_MISSION_PAYLOAD_LB` and optimize only altitude. The separate
payload/Mach sweep adds the tank mass to each SO₂ payload.
Its cruise duration is the full SO₂ mass divided by
`CONFIG.payload_mach.dispersion_rate_kg_s` (default 0.5 kg/s). Total range is
estimated from dispersion time, cruise speed, and the reference mission's
climb and descent distance, then fitted to the simulated cruise duration.
Zero-SO₂ points retain a short cruise for numerical stability.

The sweep estimates cruise fuel using half the SO₂ mass plus the full tank.
It replaces only the cruise burn from a full-payload mission with the cruise
burn from an auxiliary half-SO₂ mission, then reapplies the fuel reserve.
Climb/descent burn and the initial ceiling/ROC check retain the full payload;
that check also retains the conservative full-mission fuel load. Reported cruise
CL comes from the half-SO₂ calculation. This is an average-weight approximation,
not a time-resolved dispersion simulation. Duration/range convergence failures
leave that point unavailable and allow the sweep to continue.

Select `:wing_optimized` in `BUILD_MODELS` when a new optimization is wanted.
The wing altitude limits are set in `CONFIG.wing_optimizer.altitude_lower_ft`
and `altitude_upper_ft`; both must fit the selected CSV profile's coverage.
The initial guess, offspring, and local searches use these same bounds.

Focused population checks can be run without rebuilding the other airframes:

```powershell
julia --project=. "sad sizing/test_wing_population.jl"
julia --project=. "sad sizing/test_wing_population.jl" 16
```

The first command checks mutation and elite selection. The optional numeric
argument runs a small two-design, two-generation dispersion search using the
15°N mean CSV and a copy of that case's saved models. Its output is saved under
`results/15N/mean/debug/two_mission_<budget>`; the source
aircraft files are left in place.

## SO2 payload tank in the radius trade

The radius-trade payload grid is SO2 mass, not total payload mass. For every
grid point, the workflow sizes one longitudinal aluminum tank with hemispherical
ends, adds the calculated tank mass to the mission payload, and checks the
combined mass against the radius-dependent structural payload capacity. It also
requires the tank and its radial installation clearance to fit inside the
fuselage skin and requires the tank length to fit within the cylindrical cabin.

The tank inputs and the required design SO2 payload are configured under
`CONFIG.radius_trade` in `run_sad_sizing.jl`. Radius points that cannot carry the
configured design SO2 payload plus its tank are excluded when selecting the
reduced-radius model. Among the feasible radius points, the selected aircraft is
the one with the highest service ceiling at the design SO2 payload; lower MTOW
breaks ties within the altitude-search tolerance. The downstream payload-Mach
sweep also treats its payload grid as SO2 mass and adds the corresponding tank
mass before each mission evaluation. Liquid properties are specified at 303.15 K
with 4% ullage. The design pressure is the NIST Antoine-correlation saturation
pressure plus 5 bar. The aluminum barrel and hemispherical heads are sized from
their pressure membrane stresses using the configured allowable stress and weld
efficiency. The aspect ratio increases from its configured minimum when required
to satisfy fuselage diameter and radial clearance. Tank mass is bare shell mass;
no installation allowance is applied.

Run `run_sad_sizing.jl` directly from VS Code. The workflow always applies composites and interior removal before installing the CFM56.

Plots remain separate:

```powershell
python "sad sizing/plotting code/plot_sweeps.py"
python "sad sizing/plotting code/plot_ceiling_comparisons.py"
python "sad sizing/plotting code/plot_payload_range.py"
python "sad sizing/plotting code/plot_stickfigs.py"
python "sad sizing/plotting code/other_figures.py"
```

`plot_ceiling_comparisons.py` saves PNG comparisons under `results/comparisons`
for `hybrid_no_interior` and `wing_optimized` at 15N and 60N. Each figure has
ISA, mean, hot, cold, min_p, and max_p panels, one shared service-ceiling colorbar,
and marked sampled maxima. A figure is generated only when all six sweep CSVs
exist. Run the script again after generating missing sweeps to include them.

`other_figures.py` writes the CFM56 full-throttle thrust-lapse comparison to
`results/<case>/images/other/cfm56_thrust_lapse_comparison.png`. It compares the
TASOPT full-throttle points from
`data/cfm56_tasopt_updated_full_throttle.csv` (dashed lines) with the semi-empirical
`data/Strato_Thrust_Lapse.csv` (solid lines) at their shared 0 to 35 kft altitudes
in 5 kft steps, over Mach 0 to 0.8. Thrust is plotted in lbf per engine.
The TASOPT CSV was extracted from the `TASOPT Data` sheet of
`CFM56_Strato_TASOPT_Thrust_Comparison_UPDATED.xlsx`; it differs from the
generated engine-deck CSV in `results/<case>/outputs/summary`.

Payload-range CSVs and figures use BOW + payload on the vertical axis. The
published E175 OEW + payload reference is shifted by its published BOW minus
OEW, so both curves use the same weight basis. The summary estimates OEW by
subtracting the configured crew and fluid allowances from BOW; reserve fuel is
already included in mission fuel and is not subtracted again.

Generated artifacts are grouped by atmosphere:

```text
results/ISA/{models,outputs,images,logs}
results/15N/mean/{models,outputs,images,logs}
results/60N/mean/{models,outputs,images,logs}
```

Other scenario directories are `hot`, `cold`, `min_pressure`, and `max_pressure`.
Existing generated models, CSVs, and figures were moved under `results/ISA`.
Source input TOMLs and manual backups remain in `models`.

Set the latitude, scenario, and repository-relative CSV path directly in
`run_sad_sizing.jl`:

```julia
latitude = "15N"
scenario = "mean"
csv_path = "data/atmosphere/15N/tasopt_mean_atmosphere_15N.csv"
```

Set `latitude` to `"ISA"` to use the original atmosphere; the CSV path is then
ignored. Plotting reads the same plain string assignments in the runner without
executing Julia. Command-line options can select another saved case. For example:

```powershell
python "sad sizing/plotting code/plot_sweeps.py" --atmosphere 15N --scenario mean
python "sad sizing/plotting code/plot_payload_range.py" --atmosphere ISA
```

Each 60N/15N run copies `:e175`, `:b737`, `:hybrid`, `:hybrid_no_interior`,
`:hybrid_composite`, and `:hybrid_composite_no_interior` from `results/ISA/models`
into its model folder. These six models are reused without rebuilding, even if
selected in `BUILD_MODELS`. To rebuild them, select the ISA case and list the
corresponding models. Their ISA files must already exist.
Only the reduced-radius and wing-optimized builds use the selected CSV.
Payload/Mach missions use the selected latitude profile or ISA for every model,
including geometry copied from ISA. Mission setup resets the takeoff temperature
to that atmosphere before computing ambient conditions.
Payload/range missions retain ISA and write their tables and figures under ISA.
A saved CSV model's takeoff temperature is reset to ISA for payload/range analysis.

The workflow loads the CSV once and reuses it through all candidates and missions.
Its contents are assumed valid. Temperatures, pressures, and densities are linearly
interpolated, and the CSV takeoff temperature overrides the input setting. Every
lookup checks altitude coverage; there is no extrapolation or ISA fallback. The
ISA density-to-altitude inversion is unchanged; the SAD optimizer uses prescribed
altitude. The 15N profiles reach 22,750 m, covering the 70,000-ft search. The current
60N profiles reach only 14,000 m; extend those files or explicitly lower the search
bounds before using that latitude.

`atmosphere.toml` records the selected source and its SHA-256 hash in each case
root. Module paths are resolved at run time, so switching the case does not reuse
another case's checkpoints or output paths. The optimizer reevaluates a saved
checkpoint with the selected atmosphere before it can be retained. Standard output
and errors from a full run are saved to `logs/workflow.log`.

The existing `|| isinteractive()` entry guard is retained for the VS Code run
button. Focused checks run as noninteractive scripts, where including the runner
loads its modules without starting the workflow. The checks use the 15N mean file:

```powershell
julia --project=. "sad sizing/test_atmosphere.jl"
julia --project=. "sad sizing/test_atmosphere.jl" --mission-smoke
```

The optional smoke check uses in-memory copies of existing ISA geometry for one
bounded sizing check and one mission. It does not save CSV-sized aircraft or run
a complete optimization, ceiling search, payload/Mach grid, or SAD workflow.

With `RUN_STICKFIGURES = true`, the workflow saves a stick figure PNG and a matching CSV for
each model in `STICKFIG_MODELS`. The CSV has one row per plotted point, with
`series_id`, `component`, `plot_kind`, `point_index`, `x_ft`, `y_ft`, and
`mean_aero_chord_ft`. All lengths are in feet. Plot paths separately by
`series_id` to avoid connecting unrelated aircraft parts.
The Python plotter follows `latitude` and `scenario` in `run_sad_sizing.jl` by
default. Use `--atmosphere ISA`, `--atmosphere 15N --scenario mean`, or
`--atmosphere 60N --scenario mean` to select another case. It reads that case's
`outputs/stickfig_data` and saves to its `images/stickfig_data`. If a geometry CSV
is absent for one of the six models reused from ISA, it reads the ISA CSV instead.
Reduced-radius and optimized geometry must come from the selected case.
In `plot_stickfigs.py`, set `MODEL_STEMS` to choose aircraft and `PLOT_MODE` to
`"individual"`, `"comparison"`, or `"both"`. The AIAA-style figures are saved
in `results/<case>/images/stickfig_data`. The plot marks NP and the forward/aft CG
limits and reports each static margin as `(xNP - xCG) / mean_aero_chord * 100`.
Nacelle outlines hidden beneath the wing are dashed.
Set `SHOW_STABILITY_MARKERS = false` in `plot_stickfigs.py` to hide the NP and CG
markers while keeping the static margin and CG %MAC values in the figure legend.
Set `SHOW_STABILITY_INFO = false` to omit the CG %MAC and static-margin values
from the legend independently of the marker setting. Figures are square, and
the x-axis ends 10 ft beyond the longest fuselage shown.
CG %MAC is measured from the wing mean-aerodynamic-chord leading edge:
`(xCG - xLEMAC) / mean_aero_chord * 100`.

For side and front stick-figure CSVs, run the standalone geometry exporter:

```powershell
julia --project=. "sad sizing/plotting code/stickfig_side_front.jl"
```

Edit `RESULT_DIR` and `SETTINGS` at the top of that file. It defaults to the saved
15N mean Phase 3 aircraft, with editable engine placement, fin-base height,
horizontal-tail height, dihedral, nacelle dimensions, and propeller diameter.
It writes `phase3_side_stickfig.csv`, `phase3_front_stickfig.csv`, and
`phase3_quicksave_stickfig.csv` under that case's `outputs/stickfig_data`, all
from the same loaded aircraft and without running sizing. Each CSV records
`model_file` and `model_sha256`; the three-view plotter rejects mixed snapshots.
Group by `series_id`;
plot `x_ft` against `z_ft` for the side view and `y_ft` against `z_ft` for the
front view, with equal axis scales. Positive z is up from the fuselage centerline.
The outlines are unoccluded sketches; symmetric section thickness uses the
model's box thickness/chord as a proxy rather than a fitted airfoil surface.

Run `python "sad sizing/plotting code/plot_phase3_three_views.py"` for one row of
front, side, and top views with shared axis limits and equal scales. It uses the
selected case's side/front CSVs and `phase3_quicksave_stickfig.csv` top-view export,
and writes AIAA-style PNG/PDF files to `images/stickfig_data`.
The Julia exporter includes one front-view tire oval and side-view circle for
each wheel, using the saved strut counts, wheels per strut, and gear x/y locations.
Tires on each strut are arranged abreast; editable diameters, widths, and clear
spacing are in `SETTINGS`. The default contact plane is the fuselage belly minus
the saved nose-leg length; `gear_ground_z_ft` overrides it. Python shifts all
front/side z coordinates together so every tire bottom is at z = 0. CSV coordinates
remain relative to the fuselage centerline. No gear legs or shocks are drawn.
The Python side view hides the fuselage line behind tires, the fin inside the
fuselage and horizontal tail, and nacelle edges behind the wing root/tip sections.
It keeps the upper tailcone visible and connects the root/tip leading and trailing
edges with straight lines. These are line-visibility changes; CSV geometry is unchanged.
