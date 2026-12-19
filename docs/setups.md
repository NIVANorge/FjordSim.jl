# Adding a simulation setup

> Read this before writing a new setup or changing an existing one's parameters. The worked setups
> are in `examples/`; the rationale behind each of their values is in a short comment beside it and
> in the setup folder's `README.md`.

## What a setup is

A setup is a Julia script whose last expression is a `FjordConfig`. It is not part of the package:
it is passed by path to every step, and `fjord_config` evaluates it afresh each time.

```julia
using FjordSim

data_root = fjord_data_root("hardangerfjorden")

FjordConfig(
    grid_config = EvenGrid(...),
    bathymetry_config = DybdedataConfig(data_root = data_root, ...),
    # every other field is optional
)
```

```bash
julia --project -m FjordSim prepare_bathymetry --config path/to/hardangerfjorden.jl
```

Two ways to write one:

- **From scratch**, or by copying the example closest to the new domain:
  `examples/oslofjorden/oslofjorden.jl` (inner fjord, open southern edge),
  `examples/drammensfjorden/drammensfjorden.jl` (a small sub-domain on 99 m cells),
  `examples/sandvika/sandvika.jl` (an inner-fjord sub-domain on 50 m cells, open southern and
  eastern edges),
  `examples/lista/lista.jl` (open coast, three open edges), `examples/moro/moro.jl` (coast, shelf
  and continental slope, open western and northern edges), `examples/roho/roho.jl` (coast and
  sill fjords, open western, southern and northern edges), `examples/mjosa/mjosa.jl` (a closed
  freshwater lake: NVE depth-map bathymetry, no open edge, an outflowing river closing the water
  budget).
- **As a variant of another setup**: `setup = include("oslofjorden.jl")` resolves beside the
  including file and returns that setup's config. Configs are immutable: `@reset` makes a copy with
  one field changed, at any depth, and gives it the old name. Everything the variant does not name
  stays the base's, so do not build a config again by copying its fields.

  ```julia
  setup = include("oslofjorden.jl")
  @reset setup.run_config.results_root = fjord_results_root("oslofjorden_weak_drag")
  @reset setup.run_config.stop_date = DateTime(2025, 11, 1)
  setup
  ```

  `@reset` does not go through a config's keyword constructor: give a value in the field's declared
  type (`open_edges = [:south]`, not `:south`). Examples: `examples/oslofjorden/oslofjorden_npzd.jl`;
  `examples/roho/roho_ecosmo.jl`, which loads NivaEcosmo and so runs in its own environment,
  `examples/roho/Project.toml`.

  The included script's top-level names (`data_root`, `FT`) become the variant's globals too, so
  assign the variant's own after the `include`. `gcp/fjordsim-gcp` uploads every `.jl` file beside
  the config, so the include works on the VM as well.

A setup's own config types and hooks — a wrapper that corrects a prepared file, say — go in
`<setup>_hooks.jl` beside it, which the setup `include`s (`examples/oslofjorden/oslofjorden_hooks.jl`).
The suffix is what tells the "Example setups" test that the file is not a setup to load.

Name the file after the fjord, lowercase, the same name `fjord_data_root` gets: `gcp/fjordsim-gcp`
takes the basename as the fjord whose data and results directories it stages.

## What it must and may contain

Only the grid and the bathymetry are required. Every other field defaults to `nothing`, and every
step whose config is `nothing` is a no-op. A setup naming a `run_config` must also name a
`model_config` and its `boundary_condition_configs`:

| Field | Built-in config | Steps | Prepared file | Needed for |
|---|---|---|---|---|
| `grid_config` | `EvenGrid` | — | — | always |
| `bathymetry_config` | `DybdedataConfig` (Geonorge, sea), `NVELakeBathymetryConfig` (NVE, one lake) | `prepare_bathymetry` | `bathymetry.nc` | always: it *is* the model grid |
| `forcing_config` | `NorKystConfig`, `NorKystHindcastConfig` | `download_forcing`, `prepare_forcing` | `forcing.nc` | `FromForcing` initial conditions |
| `initial_state_config` | `NorKystInitialStateConfig`, `NorKystV3InitialStateConfig`, `TopazInitialStateConfig` | `download_initial_state`, `prepare_initial_state` | `initial_state.nc` | `FromInitialState` initial conditions |
| `river_config` | `NVERiversConfig` | `add_rivers` | `rivers_nve.nc` | river inflow; `RiverMouthMixing`, `RiverMouthAdvection` |
| `boundary_data_config` | `NorKystBoundaryDataConfig`, `NorKystHindcastBoundaryDataConfig`, `NorKystV3BoundaryDataConfig`, `TopazBoundaryDataConfig` | `download_boundary_data`, `prepare_boundary_data` | `boundaries.nc` | any open edge; `OpenLateralBoundaryFromData` |
| `atmosphere_config` | `NORA3Config` | `download_atmosphere`, `prepare_atmosphere` | `atmosphere.nc` | the prescribed atmosphere and radiation the surface fluxes are computed from |
| `model_config` | `CoupledHydrostaticModel` | `run_simulation` | — | running at all: what the model is |
| `biogeochemistry_config` | none (`examples/oslofjorden/oslofjorden_npzd.jl` has one) | `run_simulation` | — | a biogeochemical model |
| `boundary_condition_configs` | a tuple of `AirSeaFluxes`, `QuadraticBottomDrag`, `OpenLateralBoundaryFromData` | `run_simulation` | — | running at all; `()` for the model's defaults |
| `run_config` | `RunConfig` | `run_simulation`, `validate_simulation` | results | running at all: how the model is run |

NorKyst's operational archive (`NorKystConfig`, `NorKystInitialStateConfig`,
`NorKystBoundaryDataConfig`) runs from 2017-02-20 to 2025-10-05; a window before that needs the
hindcast configs, which cover 2012 to 2025-08-02 (there is no hindcast initial-state config), and a
later one the operational Norkyst-v3 configs, from 2024-01-01 (`NorKystV3BoundaryDataConfig`,
`NorKystV3InitialStateConfig`, which merges a 160 m nest into an 800 m member; no forcing config).
The TOPAZ5-ECOSMO configs (`TopazInitialStateConfig`, `TopazBoundaryDataConfig`, daily from 2019)
carry biogeochemistry only, under TOPAZ's own names and units, so a setup prepares them beside a
physical one and combines the two, as NivaEcosmo's FjordSim extension does. Each field is a type
parameter of `FjordConfig`, so it is chosen when the config is built and cannot be set to `nothing`
on an existing instance afterwards.

A new data source is a new config type, not an edit to the pipeline: `docs/adding-a-source.md`.

## Paths

- **Roots.** Build the data root with `fjord_data_root("<fjord>")` and the run config's
  `results_root` with `fjord_results_root("<fjord>")`, never from `homedir()`. Both read
  `FJORDSIM_DATA_ROOT` / `FJORDSIM_RESULTS_ROOT`, which is how one setup runs unchanged on a laptop
  and on the cloud VM. Results are never under the data root.
- **File names** (`output_file`, `plot_file`, `output_directory`, `geodatabase_file`) are relative
  to the config's own `data_root`; an absolute path relocates just that one.
- **Sharing a download** with another fjord is an absolute path into that fjord's root, built from
  `fjord_data_root("<other>")` so a relocation moves both. Share only from a domain that
  *contains* the new one, over the same period: a month missing from the shared directory is
  downloaded subset to the smaller box and then shrinks the larger setup's own prepare step. The
  examples share nothing: each downloads into its own root, so any one prepares and runs alone.
- **Never shared:** prepared files (their names carry no fjord, so two setups would overwrite each
  other), the NVE caches (they record the domain they were fetched for under a fixed name), and the
  open-boundary band (it is cut along that setup's own edges).
- One results directory holds one run (`docs/running.md`, "One run per results directory"); a
  variant that is a different experiment gets its own `fjord_results_root` name.

## The grid

`EvenGrid` takes `size`, `halo`, `longitude`, `latitude`, `z_faces` and `float_type`, all required.

- **Float type.** Define `FT = Float32` (or `Float64`) once, give it to `EvenGrid(float_type = FT)`
  and to every model component that takes one — `WENO(FT)`, `WENOVectorInvariant(FT)`,
  `CATKEVerticalDiffusivity(FT; ...)`, `SeawaterBuoyancy(FT, ...)`, `TEOS10EquationOfState(FT)`,
  `HydrostaticSphericalCoriolis(FT)`, `FreezingLimitedOceanTemperature(FT)`. Never set
  `Oceananigans.defaults.FloatType`: it is process-wide.
- **Box.** A closed edge should be land along its whole length; an edge cutting open water must be
  opened (`boundary_data_config.open_edges`) or the domain moved. Check the plotted bathymetry after the
  first `prepare_bathymetry`.
- **`z_faces`** run bottom to top, end at `0.0`, and number `size[3] + 1`.
  - Fit the deepest face to the deepest cell `prepare_bathymetry` writes (read it from
    `bathymetry.nc`), not to a round number: deeper wastes levels and shortens the barotropic
    substep (`sqrt(g·Lz)`), shallower silently truncates the basin.
  - Avoid thick bottom layers. A geometric stretch from a ~1 m surface cell, with no two adjacent
    layers differing by more than a factor ~1.33, keeps a column's floor in a thin layer; a 25 m
    bottom cell holds a site's whole near-bottom water in one cell, and that is where tracer
    extremes collect.
  - More levels give the seabed more faces to cross, so more laterally isolated bottom cells.
- **Changing `size`, `z_faces` or the box is a data change**: `simulation_grid` reads
  `bathymetry.nc`, not the config. Re-run the prepare steps `docs/running.md` lists.

## The bathymetry

`DybdedataConfig` requires `data_root`, `output_file`, `plot_file` and the fields marked "required"
below. Its defaults leave every optional smoothing stage off:

| Field | Default | What it does |
|---|---|---|
| `geodatabase_file` | `GEONORGE_DYBDEDATA_GDB` | the national FileGDB, downloaded (4.5 GB) into `data_root` if missing |
| `raw_resolution_factor` | required | native gridding resolution, as a multiple of the model resolution |
| `padding_cells` | `0` | model-cell widths of soundings read around the box |
| `include_contours`, `contour_stride` | required | use depth contours besides soundings, and every n-th of their vertices |
| `max_sounding_distance` | `Inf` | turn wet cells farther than this many metres from any sounding into land |
| `interpolation_passes` | required | passed to `NumericalEarth.regrid_bathymetry` |
| `major_basins` | `1` | keep this many largest connected water bodies (drops lakes) |
| `minimum_depth` | `0.0` | deepen every wet cell shallower than this, m |
| `open_boundary_land_cells` | `0` | flood land within this many rows of an open edge |
| `max_island_cells` | `0` | remove interior land components up to this size |
| `close_narrow_passages` | `false` | turn one-cell-wide passages into land where both sides stay connected |
| `spike_ratio` | `0.0` | replace a cell shallower than this fraction of its neighbours' median depth by that median |
| `minimum_cell_fraction` | `0.0` | snap partial bottom cells thinner than this fraction of their layer; at least `0.2`, `PartialCellBottom`'s `minimum_fractional_cell_height` |
| `max_slope_factor` | `0.0` | limit the bottom slope between neighbours |
| `preserve_sills` | `false` | restore sills the regrid averaged away |
| `depth_caps` | `DepthCap[]` | structures the soundings miss, such as a submerged dam: `DepthCap(; longitude, latitude, depth)` |
| `raise_bottom_pockets` | `false` | raise each bottom cell with fewer than two wet side neighbours at its level to the face above |
| `raise_boundary_pockets` | `false` | raise each open-edge cell to no deeper than the cell inside it |
| `geonorge_cache`, `regrid_cache` | `true`, `true` | reuse intermediate files |

`DybdedataConfig`'s docstring states the failure each stage prevents and `docs/architecture.md`
(Bathymetry) their fixed order. Check that `max_island_cells` stays below the smallest real
island, and that a known sill comes out at its real depth.

## The model and run configs

`CoupledHydrostaticModel`, `RunConfig` and every config they nest have **no defaults**: each
field is a scientific choice
about one fjord, stated in the setup, so a field added later breaks every setup until each names it.
`README.md` lists the fields; the examples state all of them. Coefficients that depend on the grid
spacing have to be worked out for the new grid rather than copied:

- **Explicit diffusion stability.** `AdaptiveTimeStep` measures only the advective CFL. A biharmonic
  `ν₄` needs `Δt ≤ Δx⁴ / (32 ν₄)` and damps the 2Δx mode with e-folding time `Δx⁴ / (16 ν₄)`; a
  harmonic `ν` (including `BoundarySponge`'s `viscosity` and `diffusivity`) needs
  `Δt ≤ Δx² / (4 ν)`. Keep both limits well above `max_time_step`, or the diffusion, not the CFL,
  sets the time step. Taking a value from a setup with a different cell size means scaling it by
  `(Δx_new / Δx_old)⁴` for biharmonic and `(Δx_new / Δx_old)²` for harmonic coefficients.
- **`tracer_advection`** is one scheme for every tracer, not a `NamedTuple`: tracers a `NamedTuple`
  omits, such as CATKE's `e`, fall back to an unbounded `Centered()` scheme.
- **`RiverMouthAdvection(interior = ..., width_cells = ..., narrow_cells = ...)`** in place of a
  tracer's scheme upwinds its horizontal fluxes within `width_cells` of every river column, and with
  `narrow_cells` in every column with land beside it (at most three wet neighbours), and uses
  `interior` elsewhere, a bounded `WENO` included. It needs a `river_config`. Turn `narrow_cells`
  on where a front runs along the coast or through one-cell channels: WENO leaves such a cell below
  every neighbour, and with sea ice that becomes runaway ice growth.
- **`SurfaceLayerAdvection(surface = ..., interior = ..., surface_levels = ...)`** uses `surface` on
  every face of the top `surface_levels` cells and `interior` below, for example a `WENO` with
  `minimum_buffer_upwind_order = 1` near the surface and the default centred fallback beside the
  seabed. It can be a `RiverMouthAdvection`'s `interior`.
- **`CATKEVerticalDiffusivity`'s `minimum_tke`** sets the background `κ = 0.098·e_min/N` wherever the
  prognostic TKE is below it, which in a stratified fjord is most of the column, so it is effectively
  the vertical-mixing knob.
- **River inflow.** `NVERiversConfig` requires `data_root`, `outlets`, `start_date`, `stop_date`,
  `search_radius` and `maximum_inflow_velocity`. `search_radius` is how many cells out from a mouth
  on land `add_rivers` looks for a coastal water cell. `maximum_inflow_velocity` bounds the vertical
  Courant number `w·Δt/Δz` through the top cell: at 1e-3 m/s, a 1 m top cell and a 180 s
  `max_time_step` it is 0.18. `minimum_discharge` defaults to `Inf`, meaning no discovery: `outlets`
  must then state every river and its mouth. A discharge in m³/s instead discovers every mouth at or
  above it from NVE's river network, and `outlets` become overrides that attach gauges. Discovery
  finds only mouths draining to the sea, so a lake states its rivers. A river naming a
  `level_station` and `level_area` is a lake's outlet: its discharge is negative, removing what the
  other rivers bring in less what the observed level says the lake stored. A river temperature below
  0 °C, a sensor under ice, is raised to 0 °C.
- **Sea ice.** `sea_ice = FreezingLimitedOceanTemperature(FT)` only holds the water at or above
  freezing. `SlabSeaIce(ice_salinity = ..., conductivity = ...)` grows ice that insulates the water
  and shields it from the wind, without drifting. In fresh water `ice_salinity` must be 0, or freezing
  drives the salinity negative. Without snow the ice grows too thick, so set
  `NORA3Config(snowfall = true)` too, which needs its own download.
- **Snowfall.** `NORA3Config` requires `snowfall`. `true` lets snow fall as snow, and open water
  supplies the heat that melts it. `false` counts all precipitation as rain.
- **Shortwave below the surface.** `radiative_forcing = nothing` heats the top cell with all of the
  transmitted shortwave. `TwoColorRadiationConfig(...)` spreads it down in two bands; the second
  band's `second_decay_scale` is the water's clarity, a few metres in a turbid fjord against
  NumericalEarth's 23 m open-ocean default.
- **Open boundaries.** `OpenLateralBoundaryFromData`'s `inflow_timescale` relaxes by `Δt/τ` per step;
  compare that with the advective rate into the boundary cell, `u/Δx`, or the nudging does nothing.
  Too strong an inflow nudge reflects. A `BoundarySponge` damps what the open edges radiate.
- **Initial conditions.** `FromInitialState()` needs an `initial_state_config` whose `start_date` is
  the run's, and downloads one day for it; `FromForcing()` needs a `forcing_config`, whose download
  covers its whole period;
  `FromResults(path)` continues from an earlier run's snapshot; a `NamedTuple` of constants or
  functions needs nothing.
- **Periods.** Every dataset config — forcing, rivers, open-boundary data, atmosphere — states its
  own `start_date` and `stop_date`: the months its download fetches, its end exclusive, and the
  interval its prepared file is padded to. The run config states its own `start_date` and
  `stop_date`, and `build_simulation` checks every prepared file spans them. A dataset's period may
  be longer than the run, so one download and prepare serves several runs; changing a dataset's
  period is a data change, changing the run's inside it is not. A setup wanting them all equal
  states the two dates once as variables and passes them everywhere, as the examples do.

## Bringing a new setup up

1. Load it: `fjord_config("path/to/it.jl")` must return a `FjordConfig`.
2. `prepare_bathymetry`, then inspect `bathymetry.png` and `bathymetry.nc`: closed edges are land,
   the deepest cell matches `z_faces`, sills and channels survive.
3. The other prepare steps the setup names, in the order `docs/running.md` lists.
4. A short run first (days, not the full window), on the GPU it will run on, before the long one.
