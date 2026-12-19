# Architecture

> How FjordSim is put together: what each module does, how the modules connect, and the rules a
> change must keep. Signatures and file layout are in the code and its docstrings. Read the section
> for the module you are changing. `CLAUDE.md` has the operational essentials and a one-line summary
> of each module.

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
| forcing file | `prepare_forcing` | the `FromForcing` initial state, and forcing terms (below) |
| initial-state file | `prepare_initial_state` | the `FromInitialState` initial state: one record at `start_date` |
| a snapshot file | a previous run | the `FromResults` initial state |

When a setup names a forcing config, its file is read and its terms are built, with its coverage
validated, even for a run starting `FromResults`. `prepare_forcing` writes `λ = 0` everywhere (see
Forcing), so those `ForcingFromFile` terms are zero. Nothing else depends on the forcing config: the
initial state, rivers, open boundaries and atmosphere each have their own config and file.

Every input is dispatched through a hook on an abstract supertype, so a new source is a subtype plus
methods (`docs/adding-a-source.md`). `docs/dispatch-map.md` tabulates every supertype's hooks, which
built-in types implement them, and what each step reads; it is generated from the code.

## 1. Configs (`src/Configs.jl`)

The abstract supertypes a setup subtypes, `AbstractFjordConfig` and its accessors, and `FjordConfig`.
Nothing else: each pipeline module defines the path helpers for its own supertype (`bathymetry_path`
in `Bathymetry`, `forcing_path` in `Forcing`, …), with a default that resolves the
`data_root`/`output_file` fields, so a new source inherits them and one without those fields
overloads them.

**A config is an immutable value.** No step writes into one; what a step derives from the grid, such as
the `NativeRegion` of a raw bathymetry or the discovered rivers, it returns and passes on. A changed
copy is made with `@reset` (from Accessors, re-exported), which uses the positional constructor, so a
check that must hold for a copy too belongs in an inner constructor, as `extra_kwargs`' does.

Rivers and open-boundary data are `FjordConfig` fields of their own (`river_config`,
`boundary_data_config`), not parts of the forcing config, each written by its own pipeline.
`AbstractBoundaryDataConfig` (the exterior *values*) and `AbstractBoundaryConditionConfig` (the
*scheme* acting on them) are configured separately.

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

`progress` takes every reduction on the `Field`, never on `interior(field)`: only the `Field`
reduction excludes the immersed cells.

`coverage_window(run_config)` is the `(first, last)` interval the run needs: `build_simulation`
checks every prepared file spans it, and `validate_simulation` scores over it by default. A
time-dependent dataset's config — forcing, rivers, boundaries, atmosphere — has its own
`coverage_window`, its period, which its download and prepare steps cover.

## 3. Provenance (`src/Provenance.jl`)

`settings(name, component)` turns a component into `name => text` pairs, one per field, going into
nested configs, tuples and dictionaries.

**A prepared file stores the settings it was made with**, in its `fjordsim_settings` attribute. The
component-level work function of each prepare step (`regrid_forcing(grid_config, …)`, …) writes it
last, after a wrapper config has corrected the file. `validate_prepared_files` compares them with
the setup's before a run builds anything:

| stored settings | result |
|---|---|
| differ from the setup's | error, naming the settings and the steps to re-run |
| missing, or not the same names | warning: the file cannot be fully checked |

- The bathymetry stores the settings of the grid, of itself and of the open edges. The forcing, the
  initial state, the rivers and the boundary data store their own and **those found in
  `bathymetry.nc`**, not the setup's: a file made on an outdated bathymetry stays outdated after the
  bathymetry alone is prepared again. The atmosphere stores the domain's bounds and its own.
- `unrecorded_fields(config)` names the fields that do not count: where files are, endpoints and
  caches. It is a hook of each config type, which knows its own caches. The default leaves out the
  period too, which `validate_time_coverage` checks against the file.
- Numbers are compared to ten digits, and an absolute path by its last part, so a file prepared on
  one machine is accepted on another.
- A function is recorded by its name, and the code of a step not at all: after a change to either,
  re-run the step yourself.

**Each run writes `setup_<run_tag>.txt`** in `results_root`: the FjordSim commit, the Julia version and
every field of the setup except its `secret_fields` (`api_key`). A container image has no
repository, so `gcp/build_image.sh` passes the commit in as `FJORDSIM_COMMIT`.

## 4. Grids (`src/Grids.jl`)

Two hooks: `domain_grid` (bare geometry, for the prepare steps, which run before the bathymetry file
exists) and `simulation_grid` (with the bathymetry immersed, and `Open` on the lateral edges
`build_simulation` passes it from the boundary data config). They are FjordSim generics, not methods
on `LatitudeLongitudeGrid`/`ImmersedBoundaryGrid`, and not named `target_grid`, which is a parameter
name throughout the pipelines. The loader still accepts bathymetry files with positive depths or
swapped axes.

Included before every pipeline: `Bathymetry`, `Atmospheres`, `Forcing`, `Rivers`
and `BoundaryData` all build their target grid with `domain_grid`.

**The edge vocabulary** (`LATERAL_EDGES`, `validate_open_edge`, `lateral_edges`, `open_edges`) lives
here too: `Bathymetry` clears land along open edges, `Regridding` restores their velocity face rows,
`BoundaryData` regrids along them, `OpenLateralBoundaryFromData` and `BoundarySponge` act on them.

## 5. Plotting (`src/Plotting.jl`)

Included before the pipelines, since each setup-level driver plots as its last step; it needs only
`Configs` and `Grids`. Every `plot_*` dispatches on a config supertype so a new source inherits it.
Not tested, by rule.

`Plotting` cannot call the pipelines' path helpers: each driver passes its prepared file in
(`plot_forcing(grid, config, forcing_path(config))`). The plot's own path is `plot_path`, declared
here with no method; each pipeline module adds the method for its supertype.

## 6. Bathymetry (`src/Bathymetry/`)

`prepare_bathymetry` is regrid (NumericalEarth) → `smooth_bathymetry_gaps!` → write. The one
source-specific step is `bathymetry_dataset`; `geonorge.jl` implements it for Geonorge Sjøkart
Dybdedata and `nve_lake.jl` for NVE's lake depth maps. Both grid their samples with the shared
helpers in `Bathymetry.jl` into the same raw file shape, read back as a `RawBathymetry`. Soundings
are gridded by linear interpolation on their Delaunay triangulation
(`BATHYMETRY_GRIDDING_ALGORITHM`); the raw file's name carries the algorithm (`_linear`).

### The smoothing stages and their order

`smooth_bathymetry_gaps!` runs the topological cleanup every source gets (diagonal pairs, isolated
sea/land cells), then ten opt-in stages, each skipped when its `smoothing_options` parameter is
`false` or zero:

1. `clear_open_boundary_land`
2. `fill_small_islands`
3. `remove_narrow_passages`
4. `fill_shallow_spikes`
5. `snap_partial_bottom_cells` (first pass)
6. `limit_bottom_slope`
7. `preserve_sill_depths`
8. `cap_depths`
9. `snap_partial_bottom_cells` (second pass)
10. `fill_bottom_pockets`
11. `raise_open_boundary_pockets`

The order is fixed:

- Topological cleanup first.
- Land-mask stages (1–3) before depth stages (4–8).
- `clear_open_boundary_land` and `fill_small_islands`, which only turn land into sea, before
  `remove_narrow_passages`.
- `fill_shallow_spikes` before `limit_bottom_slope`.
- `preserve_sill_depths` after `limit_bottom_slope`, and `cap_depths` after `preserve_sill_depths`.
- The snap runs twice: before the depth stages, and after them, since they recreate slivers.
- `fill_bottom_pockets` after the second snap and before `raise_open_boundary_pockets`.
- `raise_open_boundary_pockets` last.

### The stages

- **`clear_open_boundary_land`** floods land within `open_boundary_land_cells` rows of an open edge,
  by repeated relaxation, each round computed in full before it is written. The edges come from
  `open_edges(boundary_data_config)`, passed as `prepare_bathymetry`'s `edges` keyword, not from a
  bathymetry field. A newly wet cell has no profile in the boundary file; `fill_boundary_gaps!`
  fills it from the nearest wet cell.
- **`fill_small_islands`** floods interior land patches of at most `max_island_cells`. A component
  touching the domain edge is kept.
- **`remove_narrow_passages`** closes one-cell-wide passages, except one that is a basin's sole link.
  Candidates are tested one at a time against the partly closed field, in row-major order, in one
  pass. `wet_component` is hand-rolled; `ImageMorphology` reaches FjordSim only transitively.
- **`fill_shallow_spikes`** deepens a sea cell shallower than `spike_ratio` times its sea
  neighbours' median depth to that median.
- **`snap_partial_bottom_cells`** snaps a bottom that would make a cell thinner than
  `minimum_cell_fraction` up to the face above it. `minimum_cell_fraction` must be at least the
  grid's `PartialCellBottom` fraction. A column is left alone when the face above is the surface or the snap
  would breach `minimum_depth`. It snaps in the file's precision (`BATHYMETRY_ELTYPE`, `Float32`),
  and `snap_to_face` rounds away from the water so the value survives the narrowing.
- **`limit_bottom_slope`** bounds the Beckmann–Haidvogel slope parameter `|d₁ − d₂| / (d₁ + d₂)`
  between neighbours by `max_slope_factor`, moving each pair symmetrically so volume is conserved,
  and makes no cell shallower than `minimum_depth`.
- **`preserve_sill_depths`** works on connections in the source's merge tree: where the model grid
  resolves two basins but does not connect them at sill depth, a 0-1 BFS finds the path crossing the
  fewest too-shallow cells, using only cells whose deepest source water reaches the sill, and deepens
  it. It changes no land, never goes deeper than the source and never makes a cell shallower.
- **`cap_depths`** raises every wet cell a `DepthCap` polyline crosses to no deeper than its depth,
  for a structure the soundings miss. Segments are sampled at a quarter of a cell, so every cell a
  segment passes through is capped.
- **`fill_bottom_pockets`** raises each column whose bottom cell has fewer than
  `POCKET_MIN_WET_NEIGHBOURS` wet side neighbours at its own level to the face above, in passes
  until none is left. A cell outside the domain counts as wet. It keeps `minimum_depth` and never
  dries a column.
- **`raise_open_boundary_pockets`** raises each cell of an open edge's boundary row to no deeper
  than the cell inside it, and turns one with land behind it into land. It changes the edge cell
  only.

## 7. Regridding (`src/Regridding.jl`)

The core `Forcing`, `InitialState` and `BoundaryData` share; `Rivers` uses only the masks and the
file layout, and `Atmospheres` only the source-grid rotation.

- **The kernel runs where the config's `architecture` says** (`:auto`/`:cpu`/`:gpu`); `:auto` picks
  the GPU when there is one, and `:gpu` errors rather than falling back. A `Symbol` keeps config types
  concrete and configs loadable without a GPU. `target_grid` stays on the CPU.
- **The land mask comes from `peripheral_node`** on the model grid, so it matches the model exactly,
  including `PartialCellBottom` and the velocity-face wall convention; open edges get their velocity
  face row restored.
- **The source is a `RectilinearGrid` in projected metres** (`ProjectedSourceGrid`), not
  NumericalEarth's `LatitudeLongitudeGrid` dataset path. Masked source cells are filled by
  `SourceFill` from the nearest valid one at the same depth, not by `inpaint_mask!`.
- **Below the source's bottom the target is filled by connectivity, after the interpolation**
  (`TargetFill`): a target cell the source covers at a shallower level of its column but not at its
  own takes the nearest covered cell of its level joined to it through the target's water, or else
  the cell above. The map depends only on the masks, so it is built once per variable and applied to
  every interpolated step. Cells beyond the source's coastline keep `SourceFill`'s value.

### Time-axis padding

`pad_time_steps` extends an axis to both ends of the dataset config's own period (`coverage_window`)
by replicating the nearest step.

**Each dataset config states its own period** (`start_date`, `stop_date`), and its download and
prepare read no other config's: a download fetches the months the period touches, its end
exclusive (`coverage_months`). Only the run combines them, through `validate_time_coverage`, so one
prepared file serves any run inside its period.

- It runs **after** `daily_time_steps`.
- A pad reaches **at most one record spacing** past the data (`forcing_record_spacing`); further is
  reported as a missing download.
- Padding changes `Cyclical`'s inferred period; the loop never leaves `[t¹, tᴺ]`, so the cycling
  branch is unreachable. **Do not "fix" the period.**

## 8. Atmosphere (`src/Atmospheres/`)

The prepared file is a **contract fixed by the read side** (`MultiYearNORA3`): `Float32`
`(lon, lat, time)`, uniform 1D axes, CF `time`, the eight names and units in
`ATMOSPHERE_VARIABLES`. Air temperature is **Kelvin** and both radiative fluxes are **downwelling**.

`SNOWFALL_VARIABLE` is the one optional addition. A file holding `snowfall` holds only the liquid
part as `precipitation`. `NORA3Config(snowfall = true)` reads NORA3's `snowfall_amount_acc` and
writes rain as the difference from `precipitation_amount_acc`, floored at zero. Its monthly files
keep their names, so `nora3_month_matches` reads whether each holds `snowfall`: the download fetches
a month with the other setting again, and the prepare refuses one.

Interpolation is not shared with `Regridding`: atmospheric fields are 2D, unmasked and defined over
land.

`pad_atmosphere_records` runs after `validate_atmosphere_records`.

### The NORA3 download (`nora3_source.jl`)

The download owns everything about the forecast structure and writes gap-free hourly months already
carrying the prepared names, so `prepare_atmosphere` is a pure regrid.

- **Which lead supplies which hour**: leads 4–9 of each 6-hourly run tile the day with no overlap —
  04–09 from 00Z, …, and 00–03 from the *previous* day's 18Z.
- **De-accumulation**: `process_run` walks leads 3–9 and differences stay inside one run. Increments
  are labelled at the *end* of their interval.
- **One DAP2 request per lead** (`read_lead`, `parse_dods`), paced by
  `NORA3_REQUEST_INTERVAL_SECONDS`.
- **Winds are rotated on the native grid** before interpolation; `grid_rotation_angle` derives the
  angle from the 2D lon/lat fields.
- **The projection is the constant `NORA3_PROJ4`**.
- met.no's `nora3_subset_atmos` collections are not used.

## 9. Data sources (`src/DataSources/`)

The datasets more than one pipeline reads; a dataset feeding one pipeline (NORA3, NVE, Geonorge)
stays in that pipeline's directory. A config type and its hooks belong to the adapter in the
directory of the pipeline that consumes it.

- **NorKyst-800m** (`NorKyst.jl`): the forcing, the initial state and the open boundaries read it,
  from four collections — the operational daily means and hourly instants, and the Norkyst-v3
  hindcast's `zdepth` and `sdepth` — that share one polar-stereographic grid, projection variable
  and depth axis. The module holds the endpoints, the variable names, `norkyst_source_grid`, and the
  download of a longitude/latitude box (`subset_ranges`, `define_output_file`,
  `write_parameter_chunk!`).
- **TOPAZ5-ECOSMO** (`Topaz.jl`): the biogeochemistry the initial-state and boundary adapters read.

## 10. Observations (`src/Observations/`)

Observed data, read by the validation and by any component that wants it. Every source writes and
reads one layout: a `stations.csv` and one `<station tag>_<variable>.csv` of `time,depth,value` rows
per station and variable, so one reader (`read_observation_series`) serves the sources that fetch and
`CsvObservations` over files downloaded some other way alike. `download_observations` hands each
source in `observation_configs` the bare grid, whose box is the region to fetch, and each fetches
over its own period; a failing source is warned about and skipped. `Station` lives here, since both
the station writers and the sources place one.

`VannmiljoObservations` asks the Vannmiljø API (key in `VANNMILJO_API_KEY`) for every registration
in the box, one request per calendar year. `write_vannmiljo_observations`:

- keeps the `contractors` the source names;
- matches a station by position, to the nearest location holding data the source keeps, within
  `match_distance`;
- groups values at one location within two hours of a cast's first into that cast (`cast_starts`);
- places a value registered over a depth interval at the interval's centre.

## 11. Forcing (`src/Forcing/`)

**There is no interior relaxation.** `prepare_forcing` writes `λ = 0` everywhere; the only damping
near the boundary is `BoundarySponge` (Simulations).

Forcing is optional: a setup naming no `forcing_config` skips both steps, builds no forcing terms,
and needs no forcing file — only `FromForcing` initial conditions do. One that names it gets its file
read: `ForcingFromFile` dispatches on `λ` (`> 1` x-flux, `< -1` y-flux, `|λ| < 1` relaxation) for
every variable.

`norkyst.jl` reads the operational daily-mean collection; `norkyst_hindcast.jl` the Norkyst-v3
hindcast, keeping hour 12 of its 24 hourly records to match the operational 12:00 stamp. Both share
everything through `AbstractNorKystConfig`.

## 12. Initial state (`src/InitialState/`)

Its own config, two steps and a one-record file, so a setup starting from it needs no forcing
config.

- **The date is the initial-state config's own `start_date`.** The file stores the `start_date` it
  was prepared for, and `FromInitialState` refuses one that is not the run's.
- The record is whatever the source holds for that instant: NorKyst's daily mean for the day
  `start_date` falls in, stamped 12:00.
- The file has the forcing file's layout (`define_forcing_dimensions!`, `forcing_dimension_names`,
  `NaN` on land) with one record and no `_lambda` twins, so it is read by the same `state_variables`
  as `FromForcing`. It regrids on the CPU.
- The NorKyst adapter downloads with the `NorKyst` module's subsetting. Only the operational
  collection has an adapter.

## 13. Rivers (`src/Rivers/`)

### Rivers as a volume source

A river adds water: a free-surface source and a top-cell tracer source.

- **The volume enters through the surface**: `forcing = (; η = F)` (m/s), NumericalEarth's hook.
- **The tracer correction.** The inflow enters carrying the top cell's own value, so
  `RiverTracerSource` adds `w (c_r − c) Az / V` in the top cell and the column gains exactly `Q c_r`.
  Every model tracer gets it, and every river carries its own value: `add_rivers` refuses non-finite
  values, an unnamed tracer enters at zero, and an ungauged NVE river gets the gauged rivers' mean
  temperature. The "river budget" test closes volume and salt on a closed basin.
- **Columns are spread** so no column's inflow exceeds `maximum_inflow_velocity`, grown through
  edge-connected water, largest river first, one river per column.
- **A mouth moves up its river bed**: `narrow_water` finds channels by morphological opening and
  `river_bed_head` moves the mouth to the channel's head.
- **A file of its own**, `(Nx, Ny, time)` and daily, matched by calendar date. Where a river enters
  is decided once, against the model's own land mask.
- `RiverInflow` reads nothing but its own series: the split-explicit substep calls `forcing.η` with
  only `(; η, U, V)` for fields.
- `RiverMouthMixing` (opt-in) adds NumericalEarth's river-mouth diffusivity over the river columns.
- `RiverMouthAdvection` (opt-in) upwinds the horizontal tracer fluxes around the river columns
  (section 16).

### NVE: HydAPI says what, the map services say where

- **HydAPI status codes** are translated by `nve_request` (404 no such series, 401 bad key, 400
  validation errors, 429 rate limit).
- **"No data" can be HTTP 200** with `observationCount: 0`; `fetch_rivers` checks
  `nve_observation_count`. A river with no temperature says `temperature_station = ""`.
- **Daily records are stamped 11:00 UTC**, so series are matched by calendar date.
- **Discharge and temperature may come from different stations.**
- **Discharge precedence**: the outlet's `mean_discharge`, the daily series, the REGINE catchment
  normal, `annualRunoff`, else an error.
- No salinity parameter exists, hence `S = 0`.
- `/Stations?Polygon=…` takes **latitude first**; `Active` is an inverted enum; a decommissioned
  station is absent from `/Stations` but present in `/Series`.

### Outlet discovery

With a finite `minimum_discharge`, `nve_outlets` derives every NVE river mouth in the domain from the
ELVIS network, and `outlets` become overrides keyed by `vassdragsnr`.

- **A mouth is an end-vertex that starts no segment**: ELVIS segments are directed downstream and
  share endpoints exactly.
- **The query reaches `margin` beyond the domain** and is filtered back to it.
- **One mouth per catchment** (highest Strahler order).
- **The land mask is not tested here**; `river_mouths` drops an outlet with no coastal water in reach.
- **An unmatched or duplicate override is an error.**
- The caches record the domain they were fetched for, so a grid change re-downloads.

## 14. Boundary conditions (`src/Boundaries/BoundaryConditions/`)

Independent of the open-boundary data pipeline beside it in `src/Boundaries/`: this module says what
a condition *is*, `BoundaryData` prepares and reads the exterior state, and the only link is
`model_inputs` handing `boundary_series`'s result to `model_boundary_conditions`.

A piece (`AbstractBoundaryConditionConfig`, hook `boundary_condition_sides`) says what one part of
the boundary is; the setup names them as a tuple, `boundary_condition_configs`. How they combine is
the model's: `model_boundary_conditions(model, pieces, …)` dispatches on the model config, and its
default merges with `recursive_merge`, last wins, into `FieldBoundaryConditions`. The per-piece hook
is not named `boundary_conditions`, nor the setup field, to avoid
`Oceananigans.Fields.boundary_conditions`.

The six-argument `boundary_condition_sides` (with the prepared `boundaries`) forwards to the
five-argument form, so a piece that carries no exterior state implements the shorter signature.

### `QuadraticBottomDrag`

It sets both the `bottom` condition and the immersed-boundary drag; the fjord's seabed is the
immersed boundary. Immersed side walls stay free-slip. `coupled_model` builds
`HydrostaticFreeSurfaceModel` directly, so it inherits neither from NumericalEarth's
`ocean_simulation`.

### Air-sea fluxes

Only `T` and `S` get a top condition; a biogeochemical tracer's surface flux belongs in its own
config. The two go through NumericalEarth's `build_tracer_top_bc` with a `FreshwaterExchange`, which
`net_fluxes` reads back out of the condition. Its volume flux stays zero on a static-z grid.

### `OpenLateralBoundaryFromData`

Per open edge, four groups, each a generic function with one method per `Val{edge}`:

| field (south edge) | condition | scheme |
|---|---|---|
| `v` | the `v` series | `NormalFlowBoundaryCondition`, `NormalRadiation` |
| `V` | `south_boundary_transport` | `GravityWaveRadiationBoundaryCondition` (Flather) |
| every model tracer | its series | `ValueBoundaryCondition`, `NormalRadiation` |
| `u` | the `u` series | `ValueBoundaryCondition`, `NormalRadiation` |

`NormalRadiation` is Orlanski with Marchesiello nudging.

- **Each open edge is an `Open` side of the grid**: Oceananigans accepts these schemes only there, so
  `build_simulation` passes the boundary data config's `open_edges` to `simulation_grid`.
- **`η` is not stated here**: Oceananigans pairs a Chapman condition onto every side with a
  gravity-wave `U`/`V` condition, and naming `U`/`V` switches substepping to `LocalHaloFilling`.
- **Edges merge as different leaves of one nested tuple.** A corner cell is written by two edges'
  conditions in Oceananigans' halo-fill order.
- **The transport uses the model's own column depth** (`column_depthᶜᶠᵃ`). No land guard:
  `fill_boundary_gaps!` makes the series finite.
- `inflow_timescale` and `outflow_timescale` are separate fields with no defaults.

## 15. Boundary data (`src/Boundaries/BoundaryData/`)

A file of its own, hourly, holding only the boundary rows.

- **One file for every open edge**, variables named for their side (`south_T`), on one time axis,
  with an `open_edge` attribute listing the sides; `validate_boundary_file_edges` tells a setup that
  opened another edge to re-run the step.
- **It reuses the forcing machinery on a one-cell-thick slab**: a south edge's mask is `(Nx, 1, Nz)`.
  The three surface variables get a single-level source grid centred on `SURFACE_TARGET_DEPTH`.
- **`fill_boundary_gaps!` fills dry boundary cells on read**, including the peripheral but not
  immersed `u` faces at a south edge's `i = 1` and `Nx + 1`.
- **The read side returns reduced `FieldTimeSeries`** keyed by edge, then by bare name, at the
  locations `getbc` accepts, so `OpenLateralBoundaryFromData` passes them straight through.
  `BoundaryBackend` is separate from the forcing backend.
- **The chunk cache is sized from the file** (`open_source_file`, from `record_chunks`), at twice
  the exact fit.
- **The run pages boundary data a day at a time**: `BOUNDARY_RECORDS_IN_MEMORY` is 24 records, and
  `load_boundary_data` reads each run of consecutive records in one call. A setup appending to the
  prepared file chunks one record per chunk, as `prepare_boundary_data` does.
- **The operational collection's `ubar`/`vbar` are grid-relative**: `boundary_source_slab` rotates
  the pair with NorKyst's `angle` on the native grid, before interpolation. It is a hook because the
  pipeline prepares one variable at a time and a rotation needs both. The hindcast's
  `ubar_eastward`/`vbar_northward` are already rotated; `norkyst_hindcast_boundary_data.jl` reads the
  barotropic pair from the `sdepth` files and everything else from `zdepth`.

## 16. Advection schemes (`src/AdvectionSchemes.jl`)

### `RiverMouthAdvection`

A horizontal face beside a cell in its zone takes first-order upwind's flux, every other face
`interior`'s. The zone is every cell within `width_cells` of a river column and, with `narrow_cells`,
every column whose surface cell has at most three wet horizontal neighbours (`narrow_columns`, read
on a CPU copy of the grid).

- **One flux per face**, shared by the two cells beside it, so the tracer is conserved exactly; it
  overrides `_advective_tracer_flux_x/y/z`, as Oceananigans' own `FluxFormAdvection` does, and
  leaves `div_Uc` generic.
- **Vertical faces are always `interior`'s.**
- **A bounded `WENO` interior gets its own fluxes**: Oceananigans limits a bounded WENO only in that
  scheme's own `div_Uc`, so `interior_flux_*` repeats its face fluxes with the limiter, and
  `update_bounds_preserving_limiter!` and `update_adaptive_timestep!` are forwarded so the limiter
  is filled each step.
- **Built at model build time**: the setup's `RiverMouthAdvection` becomes a `RiverMouthScheme` in
  `model_tracer_advection`, called from `coupled_model` like `model_closure`. The zone is a 2D field
  of ones and zeros with filled halos.
- **On a grid too small for `interior`'s order** Oceananigans adapts it into a `FluxFormAdvection`,
  which drops a bounded WENO's bounds.

### `SurfaceLayerAdvection`

One scheme, `surface`, on every face of the top `surface_levels` cells, another, `interior`, below.

- **By level, every direction.** A vertical face `k` is the bottom face of cell `k`, so one test,
  `k > Nz − surface_levels`, sorts all three. A column no deeper than the layer is `surface`'s from
  top to bottom.
- **Same face fluxes as `RiverMouthAdvection`**: one flux per face from `_advective_tracer_flux_x/y/z`,
  a bounded `WENO` through `interior_flux_*`, the same two hooks forwarded to both schemes. Both are
  evaluated on every face (`ifelse`).
- It is a scheme, not a config: `model_tracer_advection` passes it through, or `RiverMouthAdvection`
  wraps it as `interior`.

## 17. Simulations (`src/Simulations/`)

| File | Holds |
|---|---|
| `Simulations.jl` | the exports, the imports and the include list |
| `model_components.jl` | free surface, sea ice, radiative forcing and biogeochemistry: their configs and hooks |
| `closures.jl` | `model_closure`, `BoundarySponge`, `RiverMouthMixing` |
| `coupled_model.jl` | `CoupledHydrostaticModel`, `coupled_model` |
| `run_config.jl` | `RunConfig`, `AdaptiveTimeStep`, the run tag |
| `writers.jl` | the writer configs, their output paths, `attach_writers!`, `validate_writers` |
| `snapshot_output.jl`, `station_output.jl` | `attach_writer!` for the snapshot writers and for the station and section writers |
| `checkpoints.jl` | `CheckpointWriter`, `resume_loop` |
| `callbacks.jl` | `ProgressCallback`, `attach_callback!`, `validate_callbacks`, `validate_required_fields` |
| `initial_conditions.jl` | `FromForcing`, `FromInitialState`, `FromResults`, `resolve_initial_conditions` |
| `prepared_files.jl` | the prepared files a run reads, `validate_model_inputs`, `validate_time_coverage` |
| `build_simulation.jl` | `build_simulation`, `model_inputs` |
| `run_simulation.jl` | `run_simulation`, `run_loops`, `restart_loop!` |

`coupled_model` lives here, not in `src/FjordSim.jl`: a function defined after the `include` block
cannot be imported by a module inside it.

**`build_simulation` runs in stages**, each its own function: `validate_model_inputs` (every prepared
file exists, was made with the setup's settings and spans the window, before the grid is built), `simulation_grid`, `model_inputs` (the
keywords `coupled_model` receives, each read from one component), `validate_required_fields`,
`coupled_model` on the model config, then `Simulation` and the outputs. Building the model is the slow
stage, so what can be checked is checked before it: the writers, the callbacks, the checkpoints in
`results_root` and the field names. `model_inputs` dispatches on the whole setup, so it is the one
place a setup type with an input of a new kind extends. A different way of running — an ensemble, a
nested run — is a setup type of its own overloading `run_simulation`; a run config that stores its
values differently is a new `AbstractRunConfig` implementing the accessors. `OceanSeaIceModel` takes
the ocean as a `Simulation` of its own, so `coupled_model` needs `stop_time` — `run_duration`, the
seconds from `start_date` to `stop_date` — and the initial `Δt`.

**The run tag is the wall-clock launch instant** (`yyyymmddTHHMMSS`, `Simulations.LAUNCH_TAG`,
filled by `__init__`, not a `const` initialized at precompilation). It distinguishes invocations, not
configurations: re-running a config never overwrites an earlier run's snapshots or log. Which window
a file covers is in the snapshot's `start_date` attribute, not its name, and checkpoints carry no tag
(see Checkpointing).

**No field anywhere in this stack has a default.**

**The forcing, river and boundary files and the atmosphere come from their own configs**, not run
fields. **`start_date` is a run field**: `build_simulation` passes it to every reader as
`reference_date`, and a `start_date` before a file's first record is an error, not a shift.

**`validate_time_coverage`** checks every prepared file spans `[start_date, stop_date]`, once for all
`loops`. Each check goes through a hook on its own config (`forcing_date_range`,
`atmosphere_date_range`, …), so the module names no file layout.

`model_tracers(model)` is a hook because the tracer list is needed before the model exists: the
forcing terms, the open tracer boundaries and the initial conditions each build one thing per tracer.

### `extra_kwargs`

`CoupledHydrostaticModel` stores eight grid-independent model components plus `extra_kwargs`:
one `NamedTuple` per constructor `coupled_model` calls (`ocean_model`, `ocean_simulation`,
`coupled_model`), splatted after the explicit keywords. Ten fields is the ceiling; anything further
goes in `extra_kwargs`. `validate_extra_kwargs` rejects, at construction, a key `coupled_model`
already passes (`EXTRA_KWARG_SLOTS`).

`free_surface` is a config with its own hook because `SplitExplicitFreeSurface` needs the grid.

### `radiative_forcing` and `TwoColorRadiationConfig`

NumericalEarth heats the top cell with the whole transmitted shortwave unless it finds a
`TwoColorRadiation` among the ocean's temperature forcing (`get_radiative_forcing`). `radiative_forcing`
is an `AbstractRadiativeForcingConfig` or `nothing`, resolved by `model_radiative_forcing(config, grid)`
and added to the T forcing by `combine_forcing` after `model_inputs`, so the boundary conditions,
built from the file forcing, never see it.

### `sea_ice` and `SlabSeaIce`

`sea_ice` holds a built component or an `AbstractSeaIceConfig`, resolved by
`model_sea_ice(sea_ice, grid, ocean)` whose fallback is the identity for a built component and an
error for a config without the hook (`prebuilt`). `SlabSeaIce` is NumericalEarth's
`sea_ice_simulation` without dynamics. Its arguments are fixed rather than defaulted:

- `internal_heat_flux` and every scalar (ice salinity, consolidation thickness, ice and snow
  density) in the grid's float type.
- The clock, `model_clock()`, the ocean's: Float64 time and kernel time.
- `dynamics = nothing`: the ice exerts no stress on the water, and the atmosphere's stress reaches
  only the open fraction of each cell.

`NORA3PrescribedRadiation` builds albedo and emissivity in `FT`: a Float64 beside Float32 values in
NumericalEarth's air–ice kernel fails the GPU compile.

Supercooling in the ocean before the coupled model's first step is reset to freezing without
reaching the ice, so a run starts at or above freezing. From then on frazil heat goes into ice.

### `closure` and `BoundarySponge`

`closure` holds a built Oceananigans closure or an `AbstractClosureConfig`, resolved by
`model_closure(closure, grid, boundary_data_config, …)` with the same fallback.
The setup's `biogeochemistry_config` is resolved the same way, by
`model_biogeochemistry(biogeochemistry, grid)`, for biogeochemical models that need the grid.

`BoundarySponge` appends a `HorizontalScalarDiffusivity` ramping to zero over `width_cells` from every
open edge.

- **Viscous only**, no tracer band.
- **The edges come from `open_edges(boundary_data_config)`**; a setup naming none gets `base` back.
- **The coefficient is bounded by stability**, `Δt ≤ Δx²/4ν`: check `max_time_step` against it.
- **The ramp is `max(0, 1 − d/w)²`.**
- **It must be `discrete_form = true`.** The "boundary sponge" testset calls the coefficient through
  Oceananigans' `νᶜᶜᶜ`/`κᶜᶜᶜ`.

### Initial conditions

`initial_conditions` is a `NamedTuple` (passed to `set!` as is), `FromForcing(date)`,
`FromInitialState()` or `FromResults(path, date)`, resolved by `resolve_initial_conditions`. Every
file is already on the model grid, so this is a read and a type conversion, not an interpolation.

- Forcing-file and initial-state land is `NaN` and is zeroed, at exactly the cells `peripheral_node`
  calls dry.
- Arrays are converted to `eltype(grid)`.
- `FromForcing` needs the date exactly on the axis. `FromResults` takes the nearest record within
  half the writer's `interval`. A snapshot's `time` has no calendar, so the writer records
  `start_date` as a global attribute.
- What is set is `(tracers ∪ {u, v}) ∩ variables in the file` (`state_variables`). `η`, CATKE's `e`
  and the tendencies keep their defaults, so all three are a **lossy warm start**; `pickup` is the exact
  restart.
- `scripts/extract_initial_state.jl` copies one snapshot record into a small file.

### Looping

`loops` replays the window with the state carried over (a spin-up), one output file per loop.
`restart_loop!` resets every clock and nothing else, and:

- **uses NumericalEarth's `reset_clock!`**, which also refills the atmosphere;
- **calls `update_state!` on the radiation**;
- **clears `ocean_sim.initialized`**, so the new writer writes its `t = 0` record;
- **replaces each writer and closes the old one.**

The clock restarts at zero each loop; it is not monotonic over `loops * run_duration`.

### Writers and callbacks

`validate_writers` rejects two checkpointing writers and two writers under one key;
`validate_callbacks` rejects two callbacks under one name. `validate_required_fields` rejects one
whose `required_fields` names a field the model will not have, against the config's
`model_field_names`: the velocities, the free surface, the tracers (those the closure adds included)
and the auxiliary fields.

- **`η` goes through JLD2**, not Oceananigans' NetCDF writer: `FieldSnapshotWriter`,
  `SurfaceSnapshotWriter` and `FieldStationWriter` write to JLD2. `SurfaceSnapshotWriter` writes the
  level containing its `depth`.
- **`SeaIceSnapshotWriter`** is `FieldSnapshotWriter` on the sea-ice simulation, whose fields (`h`,
  `ℵ`, `hs`, …) the ocean model does not hold. The coupled model steps that simulation with
  `time_step!(sea_ice, Δt)`, which runs its writers as the ocean's run.
- **`StationWriter`** writes whole-column profiles at named positions, one file per station. A dry
  station cell searches `search_radius` cells for water and logs how far it moved; a station with
  none is dropped with a warning.
- A name the model lacks is an **error** in a writer but intersected away in `state_variables`.
- `ProgressCallback`'s `report` is a field, so a model without `T` can report.
- `mkpath`: `build_simulation` creates `results_root`, the snapshot writer its own file's directory.

### Checkpointing

A `CheckpointWriter` goes on the **coupled** simulation: its `prognostic_state` is the resumable
state, and `run!(…; pickup)` looks there for exactly one checkpointer. Only prognostic state is
serialized.

- The prefix carries the **loop index** (`checkpoint_prefix`), which `resume_loop` reads back.
- It carries **no run tag**, so there is **one resumable run per results directory**: `Checkpointer`
  writes with `"w"` whatever `overwrite_files` says, and `pickup` resumes whatever is there, even
  from another `start_date`.
- Snapshots *are* per launch, so a resumed run's file starts at the resume point.
- `pickup` supersedes `initial_conditions`.

## 18. Downslope (`src/Downslope.jl`)

`DownslopeFlow` is a callback config: `attach_callback!` puts a `DownslopeStep` on the coupled
simulation, run every iteration after the time step. It extends `Simulations.attach_callback!`, so it
is included after `Simulations`.

- **What it does.** MITgcm's form of Campin & Goosse (1999): across every face where the shallower
  column's bottom cell is denser than the deeper column at that level, a closed loop carries that
  water to the deeper column's neutral level, up the deeper column and back across. Transport
  `U = Δy Δz s (g Δρ / ρ₀) friction_timescale`, with the density of both waters evaluated at each
  level by the model's equation of state.
- **Two passes**, both reading the state before the step: the transport, source level and neutral
  level of every face, then each tracer's increment cell by cell from its four faces.
- **Closed and upstream**, so a tracer's content is unchanged and every value stays within the range
  it started the step with. Each face's transport is capped so no cell of its loop exchanges more
  than a quarter of its volume per step.
- MITgcm's `DWNSLP_drFlow` is not implemented: the flow layer is the shallow column's bottom cell.
- **`DownslopeFlowWithStateUpdate`** wraps a `DownslopeFlow` and calls the ocean model's
  `update_state!` after it, so the next step mixes with diffusivities from the column the flow left.

## 19. Validation (`src/Validation/`)

The only module that runs after a simulation. It reads what the setup's `observation_configs` have
on disk (`Observations`), and fetches only the Kartverket gauges `default_observations` builds from
the tide-gauge writers. Every stage is permissive about missing data: an empty station-variable
combination is a blank row, not a failure. **Stations are matched by name** between a source and the
run's station writers; a mismatch shows up as "no model output", not an error.

A setup's `validation_config` (`ValidationConfig`, or `nothing`) adds three things, all from one
pass over the `SnapshotWriter` files:

- **An observation no station writer recorded is scored from the snapshots**, at the wet column
  within `search_radius` cells that best reaches the station's deepest observation
  (`snapshot_column`). The model record is the nearest within half the writer's interval plus an hour.
- **Every record is summarised over the domain** (`domain_extremes.csv`): volume mean, extremes and
  where they are, and the wet cells outside `plausible_ranges`.
- **Every profile sample is paired with the model at its own depth** (`samples.csv`) and pooled into
  bias and RMSE per depth band, for each station group, station and month, and per cast into a
  stratification difference, all after `spin_up`.

Where several files hold the same time (a resume writes under a new run tag, a loop restarts model
time) the later file wins from its own first record on (`snapshot_records`).

The figures are per station: every cast beside the model's profile (`profiles_<station>.png`), each
station at 1 m and at its own deep level through the run (`surface_drift.png`, `basin_drift.png`,
`drift_depth`), and a map of every source's stations, filled where scored, with the river outlets and
the open edges (`map.png`). Tables go in `validation/data/`, figures in `validation/plots/`.

## 20. CLI (`src/CLI.jl`)

**No setup is part of the package.** A setup is a script ending in its `FjordConfig`, and
`fjord_config(path)` `Base.include`s it into `Main` on every call, so each step gets a fresh config,
built after `__init__` has filled `DybdedataConfig`'s scratch `raw_directory`. How to write one is
`docs/setups.md`.

`parse_arguments` never `exit`s; exit codes are 0 success, 1 step failed, 2 bad arguments.

**Only `run_simulation` is logged**, by `tee_output` to `fjordsim_<run_tag>.log` under
`results_root`.

- `redirect_stdio` takes only fd-backed streams, so the tee is a `Pipe` (needing
  `Base.link_pipe!`) plus a copying task.
- **The failure is caught inside the redirect** by `run_step`, so it reaches the log. Parsing stays
  outside, so a usage error leaves no log.
- `show_compact_error` sets `:stacktrace_types_limited`, which abbreviates type parameters to `{…}`.
- During a run `stdout` is a `Pipe`, so `displaysize` is 24x80.

## 21. Top-level (`src/FjordSim.jl`)

`main` is **not exported**, and the `@main` is bare and comes *after* the definition: Julia runs
`Main.main` after any script where it resolves to an entry point, and `@main function main(args) … end`
would run the CLI during precompilation.
