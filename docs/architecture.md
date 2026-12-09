# Architecture

> The *why* behind each module: design rationale, ordering constraints, measured numbers, and the
> traps that fail silently. Not a map of the code — signatures, call order and file layout are in the
> code and its docstrings. Read the section for the module you are changing. `CLAUDE.md` has the
> operational essentials and a one-line summary of each module.

## What a run is assembled from

`build_simulation(config)` reads only prepared files, each written by one pipeline step
onto (or along) the model grid. Only the bathymetry is required; every other input belongs to a
`FjordConfig` field defaulting to `nothing`, and a setup naming none skips its steps and its read:

| input | written by | used for |
|---|---|---|
| `bathymetry.nc` | `prepare_bathymetry` | the `ImmersedBoundaryGrid` itself, via `simulation_grid` |
| atmosphere file | `prepare_atmosphere` | `PrescribedAtmosphere`/`PrescribedRadiation` (NumericalEarth) |
| boundary file | `prepare_boundary_data` | the exterior state on every open edge, hourly, tide included |
| river file | `add_rivers` | volume sources `η` and top-cell tracer sources |
| forcing file | `prepare_forcing` | the `FromForcing` initial state — and little else (below) |
| initial-state file | `prepare_initial_state` | the `FromInitialState` initial state: one record at `start_date` |
| a snapshot file | a previous run | the `FromResults` initial state |

**When a setup names a forcing config, its file is read and its terms are built** — a prerequisite
with its coverage validated, even for a run starting `FromResults`. `prepare_forcing` writes `λ = 0`
everywhere (see Forcing), so today those `ForcingFromFile` terms are zero and what the file supplies
is the `FromForcing` state. A setup that needs neither names no forcing config: nothing else depends
on it — the initial state, rivers, open boundaries and atmosphere each have their own config and file.

Every input is dispatched through a hook on an abstract supertype, so a new source is a subtype plus
methods (`docs/adding-a-source.md`). `docs/dispatch-map.md` tabulates every supertype's hooks, which
built-in types implement them, and what each step reads; it is generated from the code.

## 1. Configs (`src/Configs.jl`)

The abstract supertypes a setup subtypes, `AbstractFjordConfig` and its accessors, and `FjordConfig`.
Nothing else: each pipeline module
defines the path helpers for its own supertype (`bathymetry_path` in `Bathymetry`, `forcing_path` in
`Forcing`, …), with a default that resolves the `data_root`/`output_file` fields, so a new source
inherits them and one without those fields overloads them.

Rivers and open-boundary data are `FjordConfig` fields of their own (`river_config`,
`boundary_data_config`), not parts of the forcing config: each is a separate file written by a separate
pipeline, and a setup can have either with no interior forcing. `AbstractBoundaryDataConfig` (the exterior *values*) and
`AbstractBoundaryConditionConfig` (the *scheme* acting on them) are configured separately for the
same reason.

**The setup is flat.** Every component — the data pipelines, the model, its biogeochemistry, its
boundary conditions and the run — is a field of `FjordConfig` side by side, and no step reads a
field. **Each step has exactly one method, on `AbstractFjordConfig`**, so a setup type replaces a
step by overloading that name on itself and nothing else answers to it. The step holds no logic: it
picks out the components it reads through the accessors (`grid_config(config)`, …) and hands them to
a function of another name, dispatched on those alone, which is where the logic lives:

| Step | Work function | Source hook |
|---|---|---|
| `prepare_bathymetry` | `process_bathymetry` | `bathymetry_dataset` |
| `download_observations` | `fetch_observation_sources` | `fetch_observations` |
| `download_forcing` | — | `fetch_forcing` |
| `prepare_forcing` | `regrid_forcing` | `forcing_time_steps`, … |
| `download_initial_state` | — | `fetch_initial_state` |
| `prepare_initial_state` | `regrid_initial_state` | `initial_state_record`, … |
| `add_rivers` | `place_rivers` | `fetch_rivers`, `river_locations`, … |
| `download_boundary_data` | — | `fetch_boundary_data` |
| `prepare_boundary_data` | `regrid_boundary_data` | `boundary_time_steps`, … |
| `download_atmosphere` | — | `fetch_atmosphere` |
| `prepare_atmosphere` | `regrid_atmosphere` | `atmosphere_time_steps`, … |
| `build_simulation` | `assemble_simulation` | `coupled_model`, `model_inputs` |
| `run_simulation` | `run_loops` | — |
| `validate_simulation` | `score_run` | observation hooks |

A work function has a component-level method, taking the setup's grid config and the rest, and the
`prepare_*` ones a core method on a built `target_grid` that tests call directly. A missing optional
component is a `::Nothing` method of the work function rather than an `isnothing` branch. Those
methods type only their own component and leave the rest untyped, so a method on a component type of
one's own does not collide with the built-in one. A download step has no work function: it builds the
bare grid and calls the source's `fetch_*` hook, whose `::Nothing` method is the no-op.

The model and the run are separate components: `model_config` is what is built
(`AbstractModelConfig`, `coupled_model`), `run_config` how it is run (writers, callbacks, time
stepping, the window). The biogeochemistry is a third, swapped independently of the physics. The
pipeline reads a run config only through its accessors (`results_root`, `start_date`, `writers`, …),
and the initial conditions are a component of the run with a supertype of their own,
`AbstractInitialConditionsConfig`, whose hook receives the whole setup.

## 2. Utils (`src/Utils.jl`)

`progress` takes every reduction on the `Field`, never on `interior(field)`. A reduction over a
`Field` on an `ImmersedBoundaryGrid` excludes the immersed periphery; `interior` returns a bare array
that includes it. Oceananigans writes `zero(eltype)` into every immersed tracer cell each
`update_state!`, and most of a fjord grid is land — so the array form reported the land mask as the
minimum temperature for the whole run. It also keeps the reduction on the GPU.

`coverage_window(run_config)` is the `(first, last)` interval the run needs: `build_simulation`
checks every prepared file spans it, and `validate_simulation` scores over it by default. A
time-dependent dataset's config — forcing, rivers, boundaries, atmosphere — has its own
`coverage_window`, its period, which its download and prepare steps cover.

## 3. Grids (`src/Grids.jl`)

Two hooks because they are needed at different moments: `domain_grid` (bare geometry, for the prepare
steps, which have no bathymetry file yet) and `simulation_grid` (with the bathymetry immersed). They
are FjordSim generics rather than methods on `LatitudeLongitudeGrid`/`ImmersedBoundaryGrid`, whose
names state a result type a rectilinear or curvilinear config could not honour. Not named
`target_grid`, which is a parameter name throughout the pipelines and would be shadowed. The loader
still accepts legacy bathymetry files with positive depths or swapped axes.

Included right after `Utils`, before every pipeline: `Bathymetry`, `Atmospheres`, `Forcing`, `Rivers`
and `BoundaryData` all build their target grid with `domain_grid`.

**The edge vocabulary** (`LATERAL_EDGES`, `validate_open_edge`, `lateral_edges`, `open_edges`) lives
here for the same reason: `Bathymetry` clears land along open edges, `Regridding` restores their
velocity face rows, `BoundaryData` regrids along them, `OpenLateralBoundaryFromData` and
`BoundarySponge` act on them.

## 4. Plotting (`src/Plotting.jl`)

Included before the pipelines because each setup-level driver plots as its last step; `Plotting`
needs only `Configs` and `Grids`, so there is no cycle. Every `plot_*` dispatches on a config
supertype so a new source inherits it. Not tested, by rule.

Since the pipelines are included after it, `Plotting` cannot call their path helpers: each driver
passes its prepared file in (`plot_forcing(grid, config, forcing_path(config))`). The plot's own
path is `plot_path`, declared here with no method; each pipeline module adds the method for its
supertype.

## 5. Bathymetry (`src/Bathymetry/`)

`prepare_bathymetry` is regrid (NumericalEarth) → `smooth_bathymetry_gaps!` → write. The one
source-specific step is `bathymetry_dataset`; `geonorge.jl` implements it for Geonorge Sjøkart
Dybdedata and `nve_lake.jl` for NVE's lake depth maps. Both grid their samples with the shared
helpers in `Bathymetry.jl` into the same raw file shape, read back as a `RawBathymetry`.

### Gridding the soundings

Soundings are gridded by linear interpolation on their Delaunay triangulation
(`BATHYMETRY_GRIDDING_ALGORITHM`), so a basin keeps its deepest sounding. The `invdistnn` it replaced
had `smoothing=0.2` in *degrees* — kilometres, against soundings metres apart — so it was a plain
mean of 16 soundings that took 40 m off Bunnefjorden and 35 m off the Drøbak Sound before any
smoothing ran. Linear takes about a minute at `raw_resolution_factor = 2` against three hours. The
raw file's name carries `_linear`, so a cached inverse-distance file is never read as the new one.

### The smoothing stages, and why their order is forced

`smooth_bathymetry_gaps!` runs the topological cleanup every source gets (diagonal pairs, isolated
sea/land cells), then ten opt-in stages, each skipped when its `smoothing_options` parameter is
`false` or zero:

1. `clear_open_boundary_land`
2. `fill_small_islands`
3. `remove_narrow_passages`
4. `fill_shallow_spikes`
5. `snap_partial_bottom_cells` (first pass)
6. `limit_bottom_slope`
7. `limit_bottom_gradient`
8. `preserve_sill_depths`
9. `cap_depths`
10. `snap_partial_bottom_cells` (second pass)
11. `raise_open_boundary_pockets`

- Topological cleanup first: checkerboard noise would skew the neighbour medians.
- **Land-mask stages before depth stages**, or the cells about to change would already have
  contributed to a neighbour median and a slope pair. Applied after the depth stages, island
  flooding leaves `max r = 0.70` and two new spikes.
- `clear_open_boundary_land` and `fill_small_islands` only turn land into sea, so they cannot create
  a passage or strand a cell; running them first lets the passage stage judge the field as it will
  be. Closing a passage, by contrast, adds land exactly where islands sit and can bridge one to the
  mainland where the size test never sees it again.
- Despiking before slope limiting: a spike is the one-cell feature slope limiting would smear into
  its neighbours instead of removing.
- `limit_bottom_gradient` beside `limit_bottom_slope`: it moves depths the same way, bounding
  `|d₁ - d₂| / Δ` instead of `|d₁ - d₂| / (d₁ + d₂)`. The gradient is what the Winton et al. (1998)
  criterion for a resolved dense overflow is stated in: a cell on the slope drops about one level,
  `Δx · slope ≤ Δz`. The slope factor allows a far steeper drop in deep water.
- `preserve_sill_depths` after slope limiting, which would raise the channel it carves.
- `cap_depths` after `preserve_sill_depths`, which would carve the channel a structure closes back
  to the soundings' depth, and before the second snap, which clears the slivers a cap leaves.
- **The snap runs twice.** Slope limiting ignores the vertical faces, so it puts back slivers the
  first snap removed: 2628 of them — 6 % of bottom cells — at `max_slope_factor = 0.25` on the
  24-level grid. The second snap leaves none, at the cost of raising the steepest slope from 0.250 to
  0.307 on 16 pairs of 84 000. The first snap is still needed: it gives the limiter less to move, and
  is the only snap when the limiter is off.
- `raise_open_boundary_pockets` last: every depth stage can recreate a pocket on an open edge.

### Why the depth stages exist

`PartialCellBottom` bounds how *thin* a cell may be, not how much depth changes between adjacent
columns. A shallow cell beside a deep one carries the same transport in a fraction of the column, so
velocity grows until the time-step wizard goes NaN and `calculate_substeps` throws
`InexactError: Int64(NaN)` — the last symptom, not the cause. A `minimum_depth` floor alone makes
this worse by leaving a spike, so the two are configured together. `limit_bottom_slope` moves each
pair symmetrically, conserving volume, which in a narrow trench means the deep cell is raised once
per shallow neighbour: on `oslofjorden_validation`, `max_slope_factor = 0.25` took 34 m off
Vestfjorden at Fl1; 0.5 takes 8 m.

### `clear_open_boundary_land`

Floods land within `open_boundary_land_cells` rows of an open edge, so the boundary scheme sees the
clean channel it is derived for rather than a headland splitting the prescribed inflow.

- **The edges come from `open_edges(boundary_data_config)`**, passed as `prepare_bathymetry`'s `edges`
  keyword — not a bathymetry field, which could disagree.
- **Depths come by repeated relaxation**, each round computed in full before it is written, so a
  cleared headland ramps from the coast rather than stepping and the result does not depend on walk
  order.
- **The price is exterior data**: a newly wet cell has no profile in the boundary file and
  `fill_boundary_gaps!` fills it from the nearest wet cell. Keep the width to a few cells.

### `raise_open_boundary_pockets`

Raises each cell of an open edge's boundary row to no deeper than the cell inside it. A *pocket* is
a bottom cell on the edge with a wall on its interior side: the radiation condition updates the
boundary face from the two faces inside it (`radiate_west_halo!` in Oceananigans' `NormalRadiation`),
so with the first one immersed it reads zero, takes the face as outflow with no phase speed and
leaves it to the outflow nudging, while the split-explicit corrector adds to it every step.

- **Measured** on a 500 m shelf grid open to the west and north: such faces reached 3.7 m/s in a
  1.2 m bottom cell with the interior under 1.5 m/s. There were 38 western and 42 northern pockets,
  and 11 northern edge cells with land behind them, a pocket over the whole depth, which become land.
  The stage changed 127 and 236 edge cells, by a median 4.5 and 3.6 m, and took 0.7 % and 1.8 % off
  the edges' cross-sections.
- **The edge cell only.** Making the second face open too (no deeper than columns 2 and 3) doubles
  the change, and copying the inner depth across both (ROMS' zero normal gradient) rewrites almost
  every edge cell, by up to 189 m.
- **Not ROMS' parent matching** (Mason et al. 2010), which blends the edge towards the parent
  model's depth: a terrain-following grid has no pockets, and a smooth parent depth still crosses
  level faces.
- **No sliver**: every new depth is the inner neighbour's, already snapped.

### `remove_narrow_passages`

Bounds channel **width**, which the depth stages cannot see. A one-cell-wide passage usually closes a
loop between already-connected basins, and the head difference around the loop is forced through one
shallow cell. On `oslofjorden` a 2.35 m canal at 10.43°E, 59.09°N carried a 47 m/s jet and collapsed
the time step from 180 s to 0.3 s.

- **A passage that is a basin's sole link is kept** (12 of 78 on `oslofjorden`).
- **Candidates are tested one at a time against the partly closed field**, so two passages that are
  each redundant while the other is open cannot together sever a basin. Deterministic, row-major.
- **One pass, not iterated**: iterating would erode a genuine narrow arm cell by cell.
- `wet_component` is hand-rolled rather than `ImageMorphology.label_components`, which reaches
  FjordSim only transitively.

### `fill_small_islands`

The dual: floods interior land patches of at most `max_island_cells`. On `oslofjorden` a three-cell
island near Horten carried the domain's velocity maximum, 2.67 m/s.

- `fill_isolated_land_cells` is its one-cell case and cannot be stretched to it, and the depth stages
  never see an island, which agrees with its surroundings in depth.
- **A component touching the domain edge is kept**: land continuing outside the domain may have only
  a few cells inside it.
- **No cleanup pass follows**: every neighbour of a flooded component is sea by maximality.

### `snap_partial_bottom_cells`

`PartialCellBottom` never makes a cell thinner than `ϵ Δz`; it pushes the bottom *down* until the
cell is that thick, so a sounding just below a face becomes a sliver whose floor is nowhere the
sounding was. Such a cell holds a fraction of its neighbours' water and is often cut off laterally,
so it is a **tracer** hazard: on `oslofjorden`'s open southern boundary one went 33 → 65 psu and
5 → 28 °C in 4.5 days while the boundary file asked for 33.2 psu. This stage snaps the bottom *up* to
the face instead. `minimum_cell_fraction` must equal the grid's `PartialCellBottom` fraction (0.2).

- **Refining `z_faces` does not fix this**: more faces means more laterally isolated bottom cells
  (3.9 % of columns on 18 levels, 5.5 % on 24).
- **Up, not down**: up rejoins the level the neighbours are on. Cost: 0.95 % of domain volume.
- **Guards**: a column is left alone when the face above is the surface or snapping would breach
  `minimum_depth`.
- **It snaps in the file's precision.** Smoothing runs in `Float64`; the file stores `Float32`
  (`BATHYMETRY_ELTYPE`). Where a face is not representable in `Float32`, narrowing puts the column a
  hair below it and recreates a 5e-8-thick sliver — 1265 columns on `oslofjorden`. `snap_to_face`
  rounds away from the water so the value survives.

### `preserve_sill_depths`

A cell mean is the wrong statistic for a channel narrower than the cell: Svelvik (180 m wide, 11 m
deep) came out 5.6 m on a 194 m grid. Taking each cell's deepest source water instead ruins slopes
(Drøbak 43 m against ~20 m). So the stage works on connections: the source's merge tree lists every
sill and the two basins it separates; where the model grid resolves both basins but does not connect
them at sill depth, a 0-1 BFS finds the path crossing the fewest too-shallow cells — using only cells
whose deepest source water reaches the sill — and deepens it. No land changes and nothing goes
deeper than the source. On `oslofjorden_validation`: 1467 cells, Svelvik 10.8 m, mean depth changed
by under 0.1 m. It only deepens, so a connection the regrid made too *deep* is out of reach.

### `cap_depths`

For a structure the soundings miss or the regrid averages away: a `DepthCap` polyline raises every
wet cell it crosses to no deeper than its depth. The Drøbak jetty, the 1874–79 barrier from Søndre
Kaholmen to Hurum, shows in the soundings as a line of 1–2 m values, but on 160 m cells the channel it
closes came out 23.5 m deep, 2.5 m below the real sill's east channel, and the deepest route into the
Inner Oslofjord ran through it. Segments are sampled at a quarter of a cell, so every cell a segment
passes through is capped; a chain of cells touching only at corners still blocks flow, since water
crosses cell faces.

## 6. Regridding (`src/Regridding.jl`)

The core `Forcing`, `InitialState` and `BoundaryData` share; `Rivers` uses only the masks and the
file layout, and `Atmospheres` only the source-grid rotation.

- **The kernel runs where the config's `architecture` says** (`:auto`/`:cpu`/`:gpu`); `:auto` picks
  the GPU, ~12x faster than one CPU thread, and `:gpu` errors rather than falling back. A `Symbol`
  keeps config types concrete and configs loadable without a GPU. `target_grid` stays on the CPU
  regardless: building the masks walks `peripheral_node` cell by cell.
- **The land mask comes from `peripheral_node`** on the model grid, so it matches the model exactly,
  including `PartialCellBottom` and the velocity-face wall convention; open edges get their velocity
  face row restored.
- **Two library functions are deliberately not used.** NumericalEarth's dataset path always builds a
  `LatitudeLongitudeGrid`, but NorKyst's grid is rotated ~59° here, so the source is expressed as a
  `RectilinearGrid` in projected metres (`ProjectedSourceGrid`). And `inpaint_mask!` cannot fill a
  fully masked level — on this subset it never terminates or writes zeros — hence `SourceFill`.
- **Below the source's bottom the target is filled by connectivity, after the interpolation**
  (`TargetFill`). `SourceFill` fills masked source cells from the nearest valid one at the same
  depth, which for a basin deeper than the source behind a sill is the water outside the sill. So a
  target cell the source covers at a shallower level of its column but not at its own takes the
  nearest covered cell of its level joined to it through the target's water, or else the cell above:
  the basin carries its own water down. It needs the target's water, which the source does not
  have, hence a pass on the target. The map depends only on the masks, so it is built once per
  variable and applied to every interpolated step. Cells beyond the source's coastline keep
  `SourceFill`'s value.

### Time-axis padding

`pad_time_steps` extends an axis to both ends of the dataset config's own period (`coverage_window`)
by replicating the nearest step. Needed because NorKyst's daily records sit at 12:00, so a period
starting at 00:00 has no record for its first half-day, and every reader uses `Cyclical()`
indexing, which wraps instead of failing.

**Each dataset config states its own period** (`start_date`, `stop_date`), and its download and
prepare read no other config's: a download fetches the months the period touches, its end
exclusive (`coverage_months`), so a period ending at 00:00 on the 1st fetches nothing of that month
and the pad reaches it from the month before. Only the run combines them, through
`validate_time_coverage`. So one prepared file serves any run inside its period.

- It runs **after** `daily_time_steps`: a pad at the record level would break that function's
  whole-day cadence test and silently disable gap-filling.
- A pad reaches **at most one record spacing** past the data (`forcing_record_spacing`). Unbounded,
  it would manufacture the coverage `validate_time_coverage` exists to verify. Overshooting is
  reported as a missing download.
- Padding changes `Cyclical`'s inferred period. That is harmless only because the loop resets the
  clock and never leaves `[t¹, tᴺ]`, so the cycling branch is dead — **do not "fix" the period.**

## 7. Atmosphere (`src/Atmospheres/`)

The prepared file is a **contract fixed by the read side** (`MultiYearNORA3`): `Float32`
`(lon, lat, time)`, uniform 1D axes (`compute_faces` infers spacing from the first difference),
CF `time`, the eight names and units in `ATMOSPHERE_VARIABLES`. Air temperature is **Kelvin** and
both radiative fluxes are **downwelling**: `PrescribedRadiation` applies its own albedo, so a net
flux would count it twice.

`SNOWFALL_VARIABLE` is the one optional addition. NumericalEarth adds rain and snow, so a file
holding `snowfall` holds only the liquid part as `precipitation`. `NORA3Config(snowfall = true)`
reads NORA3's `snowfall_amount_acc` (snow, graupel and hail, accumulated like
`precipitation_amount_acc`, which includes them) and writes rain as the difference, floored at zero.
Its monthly files keep their names, so `nora3_month_matches` reads whether each holds `snowfall`: the
download fetches a month with the other setting again, and the prepare refuses one, since total
precipitation read as rain beside a snowfall counts the snow twice and liquid read as the total
loses it.

Interpolation is deliberately not shared with `Regridding`: that machinery is 3D, masked and
depth-oriented, atmospheric fields are 2D and defined over land, and the prepared grid is ~50x60.
The cost is ~15 duplicated lines of ArchGDAL transform.

`pad_atmosphere_records` runs after `validate_atmosphere_records`, whose hourly-gap warning is about
download integrity and would fire on the deliberately off-cadence pad.

### The NORA3 download (`nora3_source.jl`)

The download owns everything about the forecast structure and writes gap-free hourly months already
carrying the prepared names, so `prepare_atmosphere` is a pure regrid and re-running it at another
`resolution` costs no download.

- **Which lead supplies which hour**: leads 4–9 of each 6-hourly run tile the day with no overlap —
  04–09 from 00Z, …, and 00–03 from the *previous* day's 18Z.
- **De-accumulation**: flux accumulators restart every run, so `process_run` walks leads 3–9 and
  differences stay inside one run. Increments are labelled at the *end* of their interval, which puts
  fluxes on the instantaneous fields' axis (a midpoint label needs a second time axis
  `MultiYearNORA3` cannot read).
- **One DAP2 request per lead** (`read_lead`, `parse_dods`), paced by
  `NORA3_REQUEST_INTERVAL_SECONDS`: NetCDF's own OPeNDAP reader makes ~12 requests per lead and
  thredds.met.no returns 429 after ~6 rapid ones.
- **Winds are rotated on the native grid** before interpolation; `grid_rotation_angle` derives the
  angle from the 2D lon/lat fields (about −48° over Oslofjord).
- **The projection is the constant `NORA3_PROJ4`**: files from 2024 on describe it only by CF
  attributes, without the `proj4` string.
- met.no's `nora3_subset_atmos` collections are unusable: no `specific_humidity_2m`, and only *net*
  radiation, which cannot be inverted to downwelling.

## 8. NorKyst (`src/DataSources/NorKyst.jl`)

**One module for the dataset, one adapter per pipeline.** The forcing, the initial state and the
open boundaries all read NorKyst-800m, from four collections — the operational daily means and
hourly instants, and the Norkyst-v3 hindcast's `zdepth` and `sdepth` — that share one
polar-stereographic grid, projection variable and depth axis. What is the same for all of them
lives here: the endpoints, the variable names, `norkyst_source_grid`, and the download of a
longitude/latitude box (`subset_ranges`, `define_output_file`, `write_parameter_chunk!`). A config
type and its hooks belong to the adapter in the directory of the pipeline that consumes it.

`ParentRun.jl` is the same split for another FjordSim run's output, read by the nested initial-state
and boundary adapters: the section-box and snapshot readers, and the source files they write, on the
parent's longitude–latitude grid as a `ProjectedSourceGrid` whose projection is the identity.

`src/DataSources/` holds only datasets more than one pipeline reads. NORA3 (atmosphere), NVE
(rivers) and Geonorge (bathymetry) each feed one pipeline and stay in its directory.

## 9. Observations (`src/Observations/`)

Observed data, read by the validation and by any component that wants it — the Oslofjord's initial
state takes its basin water from casts. Every source writes and reads one layout: a `stations.csv`
and one `<station tag>_<variable>.csv` of `time,depth,value` rows per station and variable, so one
reader (`read_observation_series`) serves the sources that fetch and `CsvObservations` over files
downloaded some other way alike. `download_observations` hands each source in `observation_configs`
the bare grid, whose box is the region to fetch, and each fetches over its own period; a failing
source is warned about and skipped. `Station` lives here, not in Simulations, because both the
station writers and the sources place one.

`VannmiljoObservations` asks the Vannmiljø API (key in `VANNMILJO_API_KEY`) for every
registration in the box, one request per calendar year; over the Oslofjord box two years of T and S
were 106 471 values in 39 s. Its quirks, each handled in `write_vannmiljo_observations`:

- **Every contractor registers its own casts**, and the same cast can arrive through more than one
  programme, so a source keeps the `contractors` it names. NIVA's casts there were the AquaMonitor
  export's, value for value, over 2024-10 to 2025-12.
- **A station is matched by position**, to the nearest location holding data the source keeps, within
  `match_distance`: codes are spelt differently from the programmes' own (`"Ep 1"`, `"DK1"`), some
  locations have none, one code can name a CTD station and a FerryBox point, and another
  contractor's location nearby must not take a station.
- **Each value is registered at its own hour**, so a cast crossing an hour has two times; values at
  one location within two hours of a cast's first are that cast (`cast_starts`).
- **A depth is an interval**: a 1 m CTD bin registered as 70-71 m is 70.5 m, the bin's centre, as
  AquaMonitor gives it.

## 10. Forcing (`src/Forcing/`)

**There is no interior relaxation.** `prepare_forcing` writes `λ = 0` everywhere: the open boundary
nudges towards hourly exterior data *at* the boundary, and a band relaxing the same variables a few
cells inside would fight it. So nothing damps the interior near the boundary except `BoundarySponge`
(Simulations); if more is needed, the candidate is a `u`/`v`-only band, which touches no tracer the
boundary nudges.

Forcing is optional: a setup naming no `forcing_config` skips both steps, builds no forcing terms,
and needs no forcing file — only `FromForcing` initial conditions do. One that names it gets its file
read: `ForcingFromFile` dispatches on `λ` (`> 1` x-flux, `< -1` y-flux, `|λ| < 1` relaxation) for
every variable, which with `λ = 0` costs a read of two series per variable each step for no effect.

`norkyst.jl` reads the operational daily-mean collection (from 2017-02-20); `norkyst_hindcast.jl` the
Norkyst-v3 hindcast (from 2012), keeping hour 12 of its 24 hourly records to match the operational
12:00 stamp. Both share everything through `AbstractNorKystConfig`.

## 11. Initial state (`src/InitialState/`)

**Why it is not the forcing.** The forcing file has to span the whole run window, because the run
reads it as forcing terms at every step and `build_simulation` checks its coverage, and the NorKyst
forcing downloads every month of its period. A realistic start needs one record. So the initial state is its own
config, two steps and a one-record file, and a setup starting from it needs no forcing config.

- **The date is the initial-state config's own `start_date`**, so its steps read no other config,
  like every dataset's. The record is picked when the file is prepared, so the file stores the
  `start_date` it was prepared for and `FromInitialState` refuses one that is not the run's. A
  changed `start_date` therefore fails loudly instead of starting from the old day.
- The record is whatever the source holds for that instant: NorKyst's daily mean for the day
  `start_date` falls in, stamped 12:00, so a run starting at midnight starts from a mean centred half
  a day later.
- The file has the forcing file's layout (`define_forcing_dimensions!`, `forcing_dimension_names`,
  `NaN` on land) with one record and no `_lambda` twins, so it is read by the same `state_variables`
  as `FromForcing`. It regrids on the CPU: one record is cheap.
- The NorKyst adapter downloads with the `NorKyst` module's subsetting, as the forcing's does. Only
  the operational collection (from 2017-02-20) has an adapter.
- `ParentRunInitialStateConfig` starts a nested run from another FjordSim run's daily snapshot,
  extracted over the nested box with `u`, `v` averaged to the cell centres (`DataSources/ParentRun.jl`).

## 12. Rivers (`src/Rivers/`)

### Rivers as a volume source

A river is water entering the fjord, not a property of the cells it enters. Relaxing T and S towards
river values diluted the surface but added no water: no sea-level rise, no estuarine outflow, no
compensating deep inflow over the sills, so basins were diluted from above and never renewed (D-2 at
50 m fell from 32 to 27.7 g/kg against an observed 31.0–31.4).

- **The only volume hook is the surface.** Oceananigans takes `forcing = (; η = F)` (m/s); `w` is
  diagnosed from the floor with no per-cell source, and an immersed face carries no normal velocity.
  A ROMS-style level or face source would need type piracy. NumericalEarth uses the same hook.
- **The tracer correction.** The inflow enters through the surface face carrying the top cell's own
  value, so `RiverTracerSource` adds `w (c_r − c) Az / V` in the top cell and the column gains
  exactly `Q c_r`. Every model tracer gets it, and a river must carry its own value: one carrying the
  water it enters runs away under upwind-biased WENO (59 °C beside Numedalslågen before a crash). So
  `add_rivers` refuses non-finite values, an unnamed tracer enters at zero, and an ungauged NVE river
  gets the gauged rivers' mean temperature. The "river budget" test closes volume and salt on a
  closed basin.
- **Columns are spread** so no column's inflow exceeds `maximum_inflow_velocity`: one 193 m column
  taking Glomma's eastern arm would be `w ≈ 1.2 cm/s`, a vertical Courant number of 2 in a 1 m top
  cell at 180 s. Grown through edge-connected water (not a radius, which crosses peninsulas), largest
  river first, one river per column.
- **A mouth moves up its river bed.** The land mask often carries the lower river as water (both
  Glomma arms run 16–22 cells up), while NVE puts the outlet at the seaward end; entering there leaves
  the bed a stagnant dead end. `narrow_water` finds channels by morphological opening and
  `river_bed_head` moves the mouth to the channel's head.
- **A file of its own**, `(Nx, Ny, time)` and daily (the records are daily, matched by calendar
  date). Everything about *where* a river enters is decided once, against the model's own land mask.
- `RiverInflow` reads nothing but its own series: the split-explicit substep calls `forcing.η` with
  only `(; η, U, V)` for fields.
- `RiverMouthMixing` (opt-in) adds NumericalEarth's river-mouth diffusivity over the river columns,
  since CATKE does not mix down a 1 m fresh layer over salt water.
- `RiverMouthAdvection` (opt-in) upwinds the horizontal tracer fluxes around the river columns,
  where WENO overshoots across the fresh front, and optionally in coastal columns (section 14).

### NVE: HydAPI says what, the map services say where

- **HydAPI status codes each mean one thing** (404 no such series, 401 bad key with an empty body,
  400 validation errors, 429 rate limit), so `nve_request` translates them.
- **"No data" can be HTTP 200** with `observationCount: 0`; `fetch_rivers` checks
  `nve_observation_count`, or an out-of-record year would be cached as a row of `NaN`. A river with
  genuinely no temperature says `temperature_station = ""`.
- **Daily records are stamped 11:00 UTC**, so series are matched by calendar date.
- **A gauge is never the mouth** — it sits tens of km upstream — and HydAPI's outlet fields are null
  or placeholders. Discharge and temperature often come from different stations (Glomma: Solbergfoss
  and Sarpfossen).
- **Discharge precedence**: the outlet's `mean_discharge`, the daily series, the REGINE catchment
  normal, `annualRunoff`, else an error — a river is a volume and has no neutral size. The catchment
  normal is what lets most discovered rivers need no gauge.
- No salinity parameter exists, hence `S = 0`. Water speed (9 stations) and conductivity
  (16 stations) are not used.
- `/Stations?Polygon=…` takes **latitude first**; `Active` is an inverted enum; a decommissioned
  station is absent from `/Stations` but present in `/Series`.
- Sanity-check small-stream temperature: Akerselva's 2020 series averages 21.2 °C and peaks at
  31.1 °C, a dry or sun-exposed sensor.

### Outlet discovery

With a finite `minimum_discharge`, `nve_outlets` derives every NVE river mouth in the domain from the
ELVIS network, and `outlets` become overrides keyed by `vassdragsnr`. Hand-copied coordinates were
wrong in ways nothing could detect: Mosseleva 7 km off, Drammenselva 602 m from water, Glomma's
western arm missing.

- **ELVIS segments are directed downstream and share endpoints exactly**, so a mouth is an end-vertex
  that starts no segment.
- **`margin` matters**: a spatial query returns whole features, so a segment crossing the box edge
  without its downstream neighbour looks like a mouth. Query wider, filter back to the domain.
- **One mouth per catchment** (highest Strahler order). Glomma's western arm survives because NVE
  files it under its own catchment.
- **The land mask is not tested here**; `river_mouths` already drops an outlet with no coastal water
  in reach.
- **An unmatched override is an error**, as is a duplicate: a typo would otherwise silently put a
  river on its catchment normal.
- The caches record the domain they were fetched for, so a grid change re-downloads.

## 13. Boundary conditions (`src/Boundaries/BoundaryConditions/`)

A separate module from the open-boundary data pipeline beside it in `src/Boundaries/`, and
independent of it: this one says what a condition *is*, `BoundaryData` prepares and reads the
exterior state, and the only link is `model_inputs` handing `boundary_series`'s result to
`model_boundary_conditions`.

A piece (`AbstractBoundaryConditionConfig`, hook `boundary_condition_sides`) says what one part of
the boundary is; the setup names them as a tuple, `boundary_condition_configs`. How they combine is
the model's: `model_boundary_conditions(model, pieces, …)` dispatches on the model config, and its
default merges with `recursive_merge`, last wins, into `FieldBoundaryConditions`. Not a supertype of
its own, because the only thing a set could vary — the merge and the result's shape — depends on the
model consuming it. The two hooks have different names because they return different shapes, and
the per-piece hook is not `boundary_conditions` because that collides with
`Oceananigans.Fields.boundary_conditions` — which is also why the setup field is
`boundary_condition_configs`.

The six-argument `boundary_condition_sides` (with the prepared `boundaries`) forwards to the
five-argument form, so a piece that carries no exterior state implements the shorter signature.

### `QuadraticBottomDrag` needs both halves

A `bottom` condition acts at the underlying grid's `k = 1`, which is immersed everywhere because
`z_faces` reaches below the deepest sounding — so the flux is discarded. The fjord's real seabed is
the *immersed* boundary, free-slip by default. With no immersed drag there was no momentum sink below
the surface: a circulation near Horten ratcheted to a 2.84 m/s jet over four days and kept
accelerating after the wind dropped. `coupled_model` builds `HydrostaticFreeSurfaceModel`
directly, so it inherits neither half from NumericalEarth's `ocean_simulation`. Immersed side walls
stay free-slip.

### Air-sea fluxes

Only `T` and `S` get a top condition: NumericalEarth assembles heat and salt fluxes only, so a
biogeochemical tracer's surface flux belongs in its own config. The two go through NumericalEarth's
`build_tracer_top_bc` with a `FreshwaterExchange`, because `net_fluxes` reads the exchange back out of
the condition — a bare flux condition is a `MethodError`. Its volume flux stays zero on a static-z
grid.

### `OpenLateralBoundaryFromData`

Per open edge, four groups, each a generic function with one method per `Val{edge}`:

| field (south edge) | condition | scheme |
|---|---|---|
| `v` | the `v` series | `NormalFlowBoundaryCondition`, `NormalRadiation` |
| `V` | `south_boundary_transport` | `GravityWaveRadiationBoundaryCondition` (Flather) |
| every model tracer | its series | `ValueBoundaryCondition`, `NormalRadiation` |
| `u` | the `u` series | `ValueBoundaryCondition`, `NormalRadiation` |

`NormalRadiation` is Orlanski with Marchesiello nudging; `GravityWaveRadiation` is what actually
opens the boundary. NorKyst's own attributes name the same set (`Che`, `Shc`, `RadNud`).

- **Do not resolve Oceananigans below 0.110.15** (PR #5351): before it, data-driven open velocity
  boundaries were broken under `SplitExplicitFreeSurface`. There is no `[compat]` entry for it.
- **`η` is not stated here**: Oceananigans pairs a Chapman condition onto every side with a
  gravity-wave `U`/`V` condition, and naming `U`/`V` switches substepping to `LocalHaloFilling`,
  which is what makes Flather act at all.
- **Edges merge as different leaves of one nested tuple.** A corner cell is written by two edges'
  conditions in Oceananigans' halo-fill order — the part of a multi-edge run to watch.
- **The transport uses the model's own column depth** (`column_depthᶜᶠᵃ`, the scheme's operator), so
  it is in the model's bathymetry, not NorKyst's. No land guard: `fill_boundary_gaps!` made the series
  finite.
- `inflow_timescale` and `outflow_timescale` are separate fields with no defaults.

## 14. Boundary data (`src/Boundaries/BoundaryData/`)

**A separate file because it is hourly.** A Flather boundary compares the model's `η` with an
exterior one, and the daily-mean collection has no tide. Only the boundary rows need that cadence:
a few hundred MB where an hourly interior file would be hundreds of GB.

- **One file for every open edge**, variables named for their side (`south_T`), on one time axis,
  with an `open_edge` attribute listing the sides; `validate_boundary_file_edges` tells a setup that
  opened another edge to re-run the step.
- **It reuses the forcing machinery on a one-cell-thick slab**: a south edge's mask is `(Nx, 1, Nz)`.
  The three surface variables get a single-level source grid centred on `SURFACE_TARGET_DEPTH`.
- **`fill_boundary_gaps!` fills dry boundary cells on read**: the schemes do arithmetic on the
  values, and on a south edge the `u` faces at `i = 1` and `Nx + 1` are peripheral (holes in the file)
  yet not immersed, so a `NaN` would be nudged into the halo.
- **The read side returns reduced `FieldTimeSeries`** keyed by edge, then by bare name. Their
  locations are exactly what `getbc` accepts, so `OpenLateralBoundaryFromData` passes them straight
  through. `BoundaryBackend` is separate from the forcing backend to keep a rank branch out of that
  hot path.
- **A chunk cache sized from the file.** The downloads' chunks span 112–180 hours, so a cache that
  cannot hold every chunk one hour touches decompresses them all again each hour. On the Oslofjord,
  ~106 MB per hourly slab, that took 2.4 h for 640 days, and a fixed 256 MB cache brought it to
  0.7 h. A download covering a 301 x 320 NorKyst box needs 710–790 MB per slab, so under that fixed
  cache each slab took 0.9 s instead of 0.009 s, about 100 minutes per regridded month.
  `open_source_file` therefore sizes the cache from the file's own chunking (`record_chunks`), at
  twice the exact fit.
- **The run pages boundary data a day at a time.** The model waits while every series of every edge
  reads its page, so `BOUNDARY_RECORDS_IN_MEMORY` is 24 records, and `load_boundary_data` reads each
  run of consecutive records in one call. With three records paged every hour, the Moro setup's 48
  series took 13.8 s per simulated hour against about 4 s of GPU work: 13.2 s of it went to 34
  variables a setup had appended without `chunksizes`, which netCDF had chunked 1461 records deep.
  A setup appending to the prepared file should chunk one record per chunk, as
  `prepare_boundary_data` does.
- **The operational collection's `ubar`/`vbar` are grid-relative**, unlike its derotated
  `u_eastward`/`v_northward`. With NorKyst rotated ~59°, `vbar` here is nearly *eastward*: unrotated,
  `cor(vbar, depth-mean v)` was −0.034, and a run grew a ~0.5 m/s spurious band inside the southern
  boundary. `boundary_source_slab` rotates the pair with NorKyst's `angle` **on the native grid
  before interpolation** (afterwards the components sit on different rows under different masks).
  It is a hook because the pipeline prepares one variable at a time and a rotation needs both. The
  hindcast's `ubar_eastward`/`vbar_northward` are already rotated, so
  `norkyst_hindcast_boundary_data.jl` needs no such method; it reads the barotropic pair from the
  `sdepth` files and everything else from `zdepth`.
- **A nested run's boundary is its parent's hourly `SectionWriter` box** (`ParentRunBoundaryDataConfig`).
  A section file, not the parent's 3D snapshots: those are daily, and a daily `ubar`/`vbar` has no
  tide. The parent writes every cell of a box enclosing the nested domain by a cell or two, with `η`;
  the download extracts it to the parent's own grid and writes `ubar`/`vbar` as depth means of the
  centred `u`/`v`. Record times are rounded to the hour, as an adaptive step writes each one late.

## 15. Advection schemes (`src/AdvectionSchemes.jl`)

### `RiverMouthAdvection`

**The defect.** A river column is held near fresh against salt water a cell away, and WENO's
horizontal reconstruction across that front overshoots both ways. On the Møre og Romsdal setup
(500 m cells, WENO for T and S, salinity bounded to (0, 40)) a cell beside the Driva mouth reached
35.43 g/kg by day 40, saltier than any source (initial state and boundaries ≤ 35.05), and a 2 m
Surna mouth column fell to −1.0 °C. On a Larvik sub-domain of the Oslofjord the same runaway
survived WENO order 3, `GridFittedBottom` and a constant closure; switching the river off, upwinding
only the horizontal, or bounding S each removed it.

**The fix is local.** Upwinding the horizontal everywhere adds numerical diffusion of about
|u|Δx/2 (25–125 m²/s at 0.1–0.5 m/s on 500 m cells) to the whole domain. `RiverMouthAdvection`
keeps it to the mouths: a horizontal face beside a cell within `width_cells` of a river column takes
first-order upwind's flux, every other face `interior`'s.

- **One flux per face**, shared by the two cells beside it, so the tracer stays conserved exactly; it
  overrides `_advective_tracer_flux_x/y/z`, as Oceananigans' own `FluxFormAdvection` does, and
  leaves `div_Uc` generic.
- **Vertical faces are always `interior`'s**: the evidence is a horizontal overshoot.
- **A bounded `WENO` interior needs its own fluxes.** Oceananigans limits a bounded WENO only in
  that scheme's own `div_Uc`, which a wrapper never reaches, so `interior_flux_*` repeats its face
  fluxes, each side's reconstruction rescaled by the limiter of the cell it was made in, and
  `update_advection!` is forwarded so the limiter is filled each step.
- **Built at model build time.** The zone needs the river columns, so the setup's
  `RiverMouthAdvection` becomes a `RiverMouthScheme` in `model_tracer_advection`, called from
  `coupled_model` like `model_closure`. The zone is a 2D field of ones and zeros with filled halos.
- **On a grid too small for `interior`'s order** Oceananigans adapts it into a `FluxFormAdvection`,
  which drops a bounded WENO's bounds; a model grid is never that small.

**Narrow cells.** A front through a one-cell channel or a corner breaks WENO far from any mouth.
Water leaving through a face beside land is reconstructed partly from the water across the front,
so the cell exports heat it does not hold. On the Oslofjord at 160 m, cells with two wet neighbours
at a fresh/brackish front sat 3-8 K below every neighbour within a month (31 October 2024: six
surface cells; at the Numedalslågen bend, 2.4 °C under 44 m³/s of 8-11 °C throughflow). Replaying
Oceananigans' `div_Uc` on that snapshot gave −17 K/day with WENO against +397 K/day upwind. Bounded
WENO does not help: its limiter only enforces global bounds. In winter the cell reaches freezing and
WENO keeps cooling it (−51 K/day at 0 °C), which NumericalEarth's frazil reset turns into ice:
`SlabSeaIce` grew to 305 m in two cells and over 2 m in five more. `narrow_cells` adds every column
whose surface cell has at most three wet horizontal neighbours (`narrow_columns`, read on a CPU copy
of the grid) to the zone, 8.6 % of the Oslofjord's wet columns. Two neighbours are not enough:
upwinding only those (2.8 %) fixed the bend cell (−17 → +397 K/day) but moved the runaway to the
next cell along the coast, which has three; it froze on 2 January and reached 47 m by 12 February.
On that 2 January snapshot at freezing, WENO gave it −10 to −29 K/day and upwind +91 to +96 K/day.

### `SurfaceLayerAdvection`

WENO's fallback on a face too close to a boundary for its stencil is one choice for the whole
domain: `Centered(order = 2)` by default, or first-order upwind with
`minimum_buffer_upwind_order = 1`. On the Oslofjord at 160 m the two did different things at
different depths. Under the top cell the centred face carries the two-cell mean, which cooled
freezing top cells at Svelvik by 7–121 K/day. Beside the seabed and walls of the sill basins the
upwind faces mixed heat: over the first 50 days from 1 October 2024, κ_T from the heat budget below
52 m at Bn1 was 2.4·10⁻⁴ m²/s with the upwind fallback against 0.83·10⁻⁴ centred, while raising WENO's
order to 9 changed neither. `SurfaceLayerAdvection` picks a scheme by depth: `surface` on every face
of the top `surface_levels` cells, `interior` below.

- **By level, every direction.** A vertical face `k` is the bottom face of cell `k`, so one test,
  `k > Nz − surface_levels`, sorts all three; the top cells' horizontal faces beside land go with
  them. A column no deeper than the layer is `surface`'s from top to bottom.
- **Same face fluxes as `RiverMouthAdvection`**: one flux per face from `_advective_tracer_flux_x/y/z`,
  a bounded `WENO` through `interior_flux_*`, `update_advection!` forwarded to both schemes.
  Both are evaluated on every face (`ifelse`); for T on the Oslofjord at 160 m the run's wall time
  did not change (50 s per model hour on the GPU VM with either scheme).
- It is a scheme, not a config: it needs nothing from the river columns or the grid beyond `Nz`, so
  `model_tracer_advection` passes it through, or `RiverMouthAdvection` wraps it as `interior`.

## 16. Simulations (`src/Simulations.jl`)

`coupled_model` lives here, not in `src/FjordSim.jl`, because a function defined after the
`include` block cannot be imported by a module inside it.

**`build_simulation` runs in stages**, each its own function: `validate_model_inputs` (every prepared
file exists and spans the window, before the grid is built), `simulation_grid`, `model_inputs` (the
keywords `coupled_model` receives, each read from one component), `coupled_model` on the model config,
then `Simulation` and the outputs. `model_inputs` dispatches on the whole setup because it is where
the components meet, which makes it the one place a setup type with an input of a new kind extends.
A different way of running — an ensemble, a nested run — is a setup type of its own overloading
`run_simulation`; a run config that stores its values differently is a new `AbstractRunConfig`
implementing the accessors. `OceanSeaIceModel` takes the ocean as a
`Simulation` of its own, so `coupled_model` still needs `stop_time` — `run_duration`, the seconds
from `start_date` to `stop_date` — and the initial `Δt`.

**The run tag is the wall-clock launch instant** (`yyyymmddTHHMMSS`, `Simulations.LAUNCH_TAG`,
filled by `__init__` — a `const` initialized with `now()` would freeze the precompilation instant).
So it distinguishes invocations, not configurations: re-running a config never overwrites an earlier
run's snapshots or log. Seconds are in it because a crash and an immediate relaunch otherwise collide.
Consequences: which window a file covers is not in its name but in the snapshot's `start_date`
attribute, and checkpoints carry no tag at all (see Checkpointing).

**No field anywhere in this stack has a default**: a defaulted closure would be one fjord's physics
quietly applied to another's.

**Not fields, because stated elsewhere**: the forcing, river and boundary files and the atmosphere
all come from their own configs. **`start_date` is a field because it cannot be derived**: each file
has its own first record, and when each reader zeroed its own axis the forcing (12:00) and the
atmosphere (00:00) ran twelve hours out of phase. `build_simulation` passes it to every reader as
`reference_date`; a `start_date` before a file's first record is an error, not a shift.

**`validate_time_coverage`** checks every prepared file spans `[start_date, stop_date]`, which is
what makes `Cyclical()`'s wrap unreachable. One window, not `loops` of them — every loop replays the
same one. Each check goes through a hook on its own config
(`forcing_date_range`, `atmosphere_date_range`, …), so the module names no file layout.

`model_tracers(model)` is a hook because the tracer list is needed before the model exists: the
forcing terms, the open tracer boundaries and the initial conditions each build one thing per tracer.

### `extra_kwargs`

`CoupledHydrostaticModel` stores eight grid-independent model components plus `extra_kwargs`:
one `NamedTuple` per constructor `coupled_model` calls (`ocean_model`, `ocean_simulation`,
`coupled_model`), splatted after the explicit keywords. Ten fields is the ceiling; anything further
goes in `extra_kwargs`. Because a duplicate key would silently win, `validate_extra_kwargs` rejects a
key `coupled_model` already passes (`EXTRA_KWARG_SLOTS`), at construction, where the error still
points at the setup file.

`free_surface` is a config with its own hook because `SplitExplicitFreeSurface` needs the grid.

### `radiative_forcing` and `TwoColorRadiationConfig`

NumericalEarth heats the top cell with the whole transmitted shortwave unless it finds a
`TwoColorRadiation` among the ocean's temperature forcing (`get_radiative_forcing`), and its own
`ocean_simulation` adds one, which `coupled_model` does not call. `radiative_forcing` is therefore an
`AbstractRadiativeForcingConfig` or `nothing`, resolved by `model_radiative_forcing(config, grid)`
because the forcing holds a field on the grid, and added to the T forcing by `combine_forcing` after
`model_inputs`, so the boundary conditions, built from the file forcing, never see it.

### `sea_ice` and `SlabSeaIce`

`sea_ice` holds a built component or an `AbstractSeaIceConfig`, resolved by
`model_sea_ice(sea_ice, grid, ocean)` whose fallback is the identity. `SlabSeaIce` is NumericalEarth's
`sea_ice_simulation` without dynamics. Its arguments are fixed rather than defaulted:

- `internal_heat_flux` in the grid's float type: upstream's default is in
  `Oceananigans.defaults.FloatType`, and on a Float32 grid the coupled model's constructor then fails
  with a `MethodError` in `IceSnowConductiveFlux`.
- Every scalar — ice salinity, consolidation thickness (0.05 m), ice and snow density (900 and
  330 kg m⁻³, NumericalEarth's defaults) — in the grid's float type, since ClimaSeaIce keeps each
  one's own type in its `ConstantField`.
- The clock, `model_clock()`, the ocean's: Float64 time and kernel time.
- `dynamics = nothing`. The ice then exerts no stress on the water; the atmosphere's stress reaches
  only the open fraction of each cell.

On the GPU, a Float64 beside Float32 values in NumericalEarth's air–ice kernel fails the compile
with `InvalidIRError` (a dynamic `+`): the skin-temperature solve's `ifelse` then joins a Float32
and a Float64 into a `Union` inference gives up on. Float64 albedo and emissivity do this, so
`NORA3PrescribedRadiation` builds them in `FT`. The ice–ocean flux's Float64 coefficients infer
concretely and do not.

Any supercooling in the ocean before the coupled model's first step is reset to freezing without
reaching the ice, so a run must start at or above freezing. From then on frazil heat goes into ice
exactly: 20 m of fresh water 0.5 °C below freezing froze to 0.135 m, the test's balance within 1 %.

### `closure` and `BoundarySponge`

`closure` holds a built Oceananigans closure or an `AbstractClosureConfig`, resolved by
`model_closure(closure, grid, boundary_data_config, …)` whose fallback is the identity.
The setup's `biogeochemistry_config` is resolved the same way, by
`model_biogeochemistry(biogeochemistry, grid)`, for biogeochemical models that need the grid.

`BoundarySponge` appends a `HorizontalScalarDiffusivity` ramping to zero over `width_cells` from every
open edge. It exists because an open boundary radiates and nothing absorbed it: on the 2020
`oslofjorden` run the boundary row's velocities were 3–7x the interior's, and after fifty days
near-boundary bottom salinity ran away (54 → 192 psu) while the domain mean moved 1 psu and the
boundary file asked for 24–34.

- **Viscous, not a tracer band**: viscosity names no target and cannot fight the boundary nudging.
- **The edges come from `open_edges(boundary_data_config)`**; a setup naming none gets `base` back.
- **Stability bounds the coefficient**: `Δt ≤ Δx²/4ν` is 310 s at `ν = 30` and 155 s at `ν = 60` on
  a 193 m cell. Raise `ν` and check `max_time_step`.
- **The ramp is `max(0, 1 − d/w)²`**, smooth at its inner end and compactly supported.
- **It must be `discrete_form = true`.** The continuous form drops `parameters` and calls
  `ν(λ, φ, z, t)`; on GPU the resulting `MethodError` surfaces as an `InvalidIRError` naming an
  unrelated momentum-kernel frame. The "boundary sponge" testset calls the coefficient through
  Oceananigans' `νᶜᶜᶜ`/`κᶜᶜᶜ` so that is a test failure instead.

### Initial conditions

`initial_conditions` is a `NamedTuple` (passed to `set!` as is), `FromForcing(date)`,
`FromInitialState()` or `FromResults(path, date)`, resolved by `resolve_initial_conditions`. Every
file is already on the model grid, so this is a read and a type conversion, not an interpolation.

- Forcing-file and initial-state land is `NaN` and is zeroed — exact, because the prepare step wrote
  `NaN` at exactly the cells `peripheral_node` calls dry.
- Arrays are converted to `eltype(grid)`: a `Union{Missing,Float32}` array cannot become a `CuArray`.
- `FromForcing` needs the date exactly on the axis. `FromResults` takes the nearest record within
  half the writer's `interval`, because an adaptive step writes each record late (up to 35 s on a
  640-day run). A snapshot's `time` has no calendar, so the writer records `start_date` as a global
  attribute.
- What is set is `(tracers ∪ {u, v}) ∩ variables in the file` (`state_variables`). `η`, CATKE's `e`
  and the tendencies keep their defaults, so all three are a **lossy warm start**; `pickup` is the exact
  restart. Do not conflate them.
- `scripts/extract_initial_state.jl` copies one snapshot record into a small file, because a cloud
  run stages prepared inputs, not an earlier run's tens-of-GB snapshots.

### Looping

`loops` replays the window with the state carried over (a spin-up), one output file per loop.
`restart_loop!` resets every clock and nothing else. Four traps, all silent:

- **NumericalEarth's `reset_clock!` cannot be used**: it reads `sea_ice.clock`, which
  `FreezingLimitedOceanTemperature` lacks. `rewind_clock!` dispatches on `hasfield(…, :clock)`; the
  "loop restart clocks" testset asserts the upstream method still throws.
- **The atmosphere and radiation need `update_state!`**, or the first step of each loop is forced by
  the end of the window.
- **`ocean_sim.initialized` must be cleared by hand**, or the new writer never writes its `t = 0`
  record.
- **The writer is replaced and the old one closed**: a `TimeInterval` keeps its actuation count, and a
  `NetCDFWriter` holds an open file.

A monotonic clock over `loops * run_duration` was rejected: `Cyclical`'s inferred period stops matching
the loop once a file is padded, and fixing it would change the atmosphere hook signatures.

### Writers and callbacks

`validate_writers` rejects two checkpointing writers and two writers under one key;
`validate_callbacks` rejects two callbacks under one name — in each case the second silently replaces
the first.

- **`η` cannot go through Oceananigans' NetCDF writer**: a `(Center, Center, Nothing)` user output
  asks for a `z_aaf` the grid already owns, and `create_spatial_dimensions!` raises.
  `FieldSnapshotWriter` and `FieldStationWriter` write the same thing to JLD2. The split is by what a
  format can hold.
- **`SeaIceSnapshotWriter`** is `FieldSnapshotWriter` on the sea-ice simulation, whose fields (`h`,
  `ℵ`, `hs`, …) the ocean model does not hold. The coupled model steps that simulation with
  `time_step!(sea_ice, Δt)`, which runs its writers as the ocean's run.
- **`StationWriter`** writes whole-column profiles at named positions, one file per station
  (Oceananigans takes one `indices` per file), at the cadence validation needs: 150 MB of station
  series beside 59 GB of daily 3D fields on the Oslofjord validation run. A dry station cell searches
  `search_radius` cells for water and logs how far it moved; a station with none is dropped with a
  warning.
- A name the model lacks is an **error** in a writer but intersected away in `state_variables`: the
  setup wrote the writer's names down, while the reader serves two kinds of file.
- `ProgressCallback`'s `report` is a field because `Utils.progress` reads `tracers.T`, and a model
  without `T` would crash at the first report, after compiling.
- `mkpath`: `build_simulation` creates `results_root`, the snapshot writer its own file's directory —
  `NetCDFWriter` creates only a `dir` keyword, and FjordSim passes the whole path as `filename`.

### Checkpointing

A `CheckpointWriter` goes on the **coupled** simulation: its `prognostic_state` is the resumable
state, and `run!(…; pickup)` looks there for exactly one checkpointer. Only prognostic state is
serialized, so no `ForcingFromFile` or `FieldTimeSeries` backend is ever written; expect a few hundred
MB per checkpoint on the Oslofjord grid, hence `cleanup = true`.

- The prefix carries the **loop index** (`checkpoint_prefix`), which `resume_loop` reads back, or a
  pickup could not tell loop 3 from loop 1.
- It carries **no run tag**, or a later launch could not find the previous one's checkpoints. So
  there is **one resumable run per results directory**: `Checkpointer` writes with `"w"` whatever
  `overwrite_files` says, and `pickup` resumes whatever is there, even from another `start_date`.
- Snapshots *are* per launch, so a resumed run's file starts at the resume point.
- `pickup` supersedes `initial_conditions`.

## 17. Downslope (`src/Downslope.jl`)

`DownslopeFlow` is a callback config: `attach_callback!` puts a `DownslopeStep` on the coupled
simulation, run every iteration after the time step.

- **Why it exists.** A z-level model moves dense water off a step sideways, onto lighter water in the
  next column, and CATKE then overturns that column to the bottom. In the Oslofjord run archived as
  `oslofjorden_2026-11-20`, each inflow pulse over the Drøbak sill in January–February 2026 raised
  the TKE below 25 m at Hm4 from about 1e-7 to 1e-3 m²/s² with no shear and mixed 36–99 m uniform
  within a day, so the renewal arrived 0.85 kg/m³ too light. Finer levels do not remove this: each
  step down a slope steeper than Δz/Δx overturns again.
- **What it does.** MITgcm's form of Campin & Goosse (1999): across every face where the shallower
  column's bottom cell is denser than the deeper column at that level, a closed loop carries that
  water to the deeper column's neutral level, up the deeper column and back across. Transport
  `U = Δy Δz s (g Δρ / ρ₀) friction_timescale`, with the density of both waters evaluated at each
  level by the model's equation of state.
- **A callback, not a tracer forcing**, because it needs one column's water at another column's
  depth. Two passes, both read from the state before the step: the transport, source level and
  neutral level of every face, then each tracer's increment cell by cell from its four faces, so no
  cell is written while another reads it.
- **Stable and conservative by construction.** The loop is closed and upstream, so a tracer's
  content is unchanged and every value stays within the range it started the step with. Each
  face's transport is capped so no cell of its loop exchanges more than a quarter of its volume per
  step, since a cell can sit on four loops; at 160 m and a 3-minute step that caps the speed at
  0.22 m/s.
- **MITgcm's `DWNSLP_drFlow`**, a cap on the flow layer's thickness, is left out: the flow layer is
  the shallow column's bottom cell, and the volume cap already bounds the transport.

## 18. Validation (`src/Validation/`)

The only module that runs after a simulation. It reads what the setup's `observation_configs` have
on disk (`Observations`), and fetches only the Kartverket gauges `default_observations` builds from
the tide-gauge writers, which no setup names. Every stage is permissive about missing data — most
station-variable combinations in a sweep are empty, and each is a blank row, not a failure.
**Stations are matched by name** between a source and the run's station writers;
`default_observations` builds its station list from the writers, and a mismatch shows up as "no model
output", not an error.

A setup's `validation_config` (`ValidationConfig`, or `nothing`) adds three things, all from one
pass over the `SnapshotWriter` files, since NetCDF stores them one record per chunk and a column read
straight from the file reads every chunk once per station:

- **An observation no station writer recorded is scored from the snapshots**, at the wet column
  within `search_radius` cells that best reaches the station's deepest observation
  (`snapshot_column`): in a fjord the nearest wet cell beside a deep cast is often a fraction of its
  depth. The model record is the nearest within half the writer's interval plus an hour.
- **Every record is summarised over the domain** (`domain_extremes.csv`): volume mean, extremes and
  where they are, and the wet cells outside `plausible_ranges`.
- **Every profile sample is paired with the model at its own depth** (`samples.csv`) and pooled into
  bias and RMSE per depth band, for each station group, station and month, and per cast into a
  stratification difference, all after `spin_up`.

Where several files hold the same time (a resume writes under a new run tag, a loop restarts model
time) the later file wins from its own first record on (`snapshot_records`).

The figures are per station, not per scored pair: every cast beside the model's profile
(`profiles_<station>.png`), each station at 1 m and at its own deep level through the run
(`surface_drift.png`, `basin_drift.png`, `drift_depth`), and a map of every source's stations, filled
where scored, with the river outlets and the open edges (`map.png`). Tables go in `validation/data/`, figures in
`validation/plots/`.

## 19. CLI (`src/CLI.jl`)

**No setup is part of the package.** A setup is a script ending in its `FjordConfig`, and
`fjord_config(path)` `Base.include`s it into `Main` on every call. So each step gets a fresh config —
the structs are mutable and `native_region!` edits the bathymetry config, so a shared instance would
leak state between steps — built after `__init__` has filled `DybdedataConfig`'s scratch
`raw_directory`, which is still `""` during precompilation. How to write one is `docs/setups.md`;
the measurements behind a setup's values are in its own comments.

`parse_arguments` never `exit`s, so the help path is testable; exit codes are 0 success, 1 step
failed, 2 bad arguments.

**Only `run_simulation` is logged**, by `tee_output` to `fjordsim_<run_tag>.log` under
`results_root`: its failure is a stacktrace through the whole coupled model, its output is not
reproducible by re-running, and it is the only step guaranteed a `results_root`.

- `redirect_stdio` takes only fd-backed streams, so the tee is a `Pipe` (needing
  `Base.link_pipe!`) plus a copying task; output may arrive in bursts but is never lost.
- **The failure is caught inside the redirect** by `run_step`, or `Base._start` would print it after
  the redirect was torn down and the error would be missing from the log. Parsing stays outside, so a
  usage error leaves no log.
- `show_compact_error` sets `:stacktrace_types_limited`, which is what abbreviates type parameters
  to `{…}`. `STACKTRACE_WIDTH` below 120 changes nothing (`Base.type_depth_limit` floors it).
- During a run `stdout` is a `Pipe`, so `displaysize` is 24x80 and wide `show` output may wrap.

## 20. Top-level (`src/FjordSim.jl`)

**It overrides one NumericalEarth method**, `update_net_ocean_fluxes!` on `NoSeaIceInterfaceModel`,
with a copy of upstream's body. Without sea ice, NumericalEarth's zero fluxes are an untyped
`ifelse` branch that LLVM's NVPTX back-end segfaults compiling, so a GPU run dies before its first
step. The copy warns at precompile when NumericalEarth is not the version it was written against;
delete it once upstream types those zeros.

`main` is **not exported**: Julia runs `Main.main` after a script whenever it resolves to an entry
point, so exporting it would run the CLI at the end of every script that does `using FjordSim`. The
`@main` is bare and comes *after* the definition: `@main function main(args) … end` expands to a call
and would run the CLI during precompilation.
