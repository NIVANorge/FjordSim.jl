# CLAUDE.md

> This file holds what's needed on every task: commands, hard rules, and gotchas. Everything else
> lives in the docs below and is read on demand.

## Docs — read before the matching task

| Doc | Read it before |
|---|---|
| [`docs/running.md`](docs/running.md) | running any pipeline step; changing a `start_date`/`stop_date`, `z_faces`, the grid `size` or a bathymetry knob; a fresh rerun into a used results directory; resuming |
| [`gcp/README.md`](gcp/README.md) | anything with `gcp/fjordsim-gcp` or the cloud VM |
| [`docs/architecture.md`](docs/architecture.md) | changing a module in `src/` — its section only (what it does, how it connects, the rules it imposes) |
| [`docs/dispatch-map.md`](docs/dispatch-map.md) | looking up which hooks a supertype has and who implements them; it is generated — after changing a hook, a supertype docstring or a step, rerun `julia --project docs/make_dispatch_map.jl` |
| [`docs/adding-a-source.md`](docs/adding-a-source.md) | adding a grid, bathymetry, forcing, river, boundary, atmosphere or observation source |
| [`docs/setups.md`](docs/setups.md) | writing a new setup or changing a setup's parameters |
| [`README.md`](README.md) | user-facing overview, quick start, `run_simulation` fields |
| [`KNOWN_ISSUES.md`](KNOWN_ISSUES.md), and a setup folder's own `KNOWN_ISSUES.md` and `README.md` | relying on a setup's results, or on a component working for a new kind of grid or writer |

The `run-simulation` skill (`.claude/skills/run-simulation/`) is the checklist for running steps,
and the `new-setup` skill (`.claude/skills/new-setup/`) the one for writing a new setup.

## Commands

```bash
julia --project -e 'using Pkg; Pkg.test()'                        # all tests (see Tests first)
julia --project -m FjordSim --help                                 # subcommands
julia --project -m FjordSim <step> --config <setup.jl>             # one pipeline step
```

The steps, in order: `prepare_bathymetry`, `download_observations` (Vannmiljø needs
`VANNMILJO_API_KEY`), `download_forcing`, `prepare_forcing`,
`download_initial_state`, `prepare_initial_state`, `add_rivers` (needs `NVE_API_KEY`),
`download_boundary_data`, `prepare_boundary_data`, `download_atmosphere`, `prepare_atmosphere`,
`run_simulation` (needs a GPU), `validate_simulation`. `--config` is the only
option and is required. From the REPL each step is a function of the same name on a setup (any
`AbstractFjordConfig`); `build_simulation(config)` assembles a `Simulation` without running it. Details: `docs/running.md`.

`run_simulation` on a cloud GPU goes through `gcp/fjordsim-gcp`; read `gcp/README.md` first.

`-m` is Julia 1.12's package entry point, which is why `Project.toml` has `[compat] julia = "1.12"`.

## Hard rules for runs

- **One run per results directory.** Checkpoints carry no run tag. A finished run is archived as
  `<name>_<YYYY-MM-DD>`, in the bucket and locally, and the next run — rerun, test or changed
  parameter — uses the same config file, edited, not a new one. Procedure in `docs/running.md`.
- **A changed config needs its prepare steps re-run.** Changing `z_faces`/`size`/a bathymetry knob or
  a dataset config's setting does nothing until they are: `simulation_grid` reads `bathymetry.nc`,
  not the config. Each prepared file stores the settings it was made with, and `build_simulation`
  refuses one whose settings differ from the setup's, naming the steps to run; a file that stores
  none gets only a warning. Each dataset config states its own period; only the run reads them all,
  and checks its own window lies inside each. Lists in `docs/running.md`.

## Branches

- **Never change code on `main`.** Before the first edit for a task, check the current branch
  (`git branch --show-current`). If it is `main`, create a branch named for the task
  (e.g. `river-mouth-salinity`) and switch to it with `git switch -c <name>`; every change for the
  task goes there.
- When the work is ready, ask before merging the branch back into `main` — never merge on your own.
- Once the merge has succeeded, delete the merged branch (`git branch -d <name>`).

## Architecture

FjordSim wraps [Oceananigans.jl](https://github.com/CliMA/Oceananigans.jl) and
[NumericalEarth.jl](https://github.com/NumericalEarth/NumericalEarth.jl) to set up regional ocean
simulations of Norwegian fjords. A simulation reads prepared files only. The bathymetry (which
defines the grid) is the one every setup needs; the forcing, initial state, rivers, open-boundary
data and atmosphere are each optional — a `FjordConfig` field defaulting to `nothing`, whose steps are then
no-ops (`docs/architecture.md`, "What a run is assembled from").

**A new grid, bathymetry source, forcing dataset, initial-state dataset, river dataset,
open-boundary dataset or atmosphere dataset is added by subtyping the matching `Abstract*Config` supertype and overloading
methods on it — never by editing the generic pipeline.** Read `docs/adding-a-source.md` first.

**A step has one method, on the setup type, and holds no logic.** Every pipeline step and
`build_simulation` is defined only as `step(config::AbstractFjordConfig)`, which picks out the
components it reads through the accessors (`grid_config(config)`, …) and calls a work function of
another name (`regrid_forcing`, `place_rivers`, …) that dispatches on those components, typing only
its own; a missing component is a `::Nothing` method, not an `isnothing` branch. Never add a method
of a step's own name on anything but a setup type. The model (`model_config`), its biogeochemistry,
its boundary conditions and the run (`run_config`, read only through its accessors) are separate
setup components (`docs/architecture.md`, Configs).

**Component configs are independent of each other.** Each states its own values — a dataset config
(forcing, rivers, open-boundary data, atmosphere) its own `start_date`/`stop_date` period, an
initial-state config its own `start_date` — and no download or prepare step derives anything from
another component, the run config included. Only `build_simulation`/`run_simulation` combine them,
checking the run window lies inside every prepared file, so one prepared dataset can serve any run
inside its period.

The modules, in `include` order from `src/FjordSim.jl`:

1. **Configs** (`src/Configs.jl`) — the abstract supertypes, `AbstractFjordConfig` and its
   accessors, and `FjordConfig`.
2. **Utils** (`src/Utils.jl`) — `progress` callback, `recursive_merge`, time-step helpers,
   `coverage_window`, `fjord_data_root`/`fjord_results_root`.
3. **Provenance** (`src/Provenance.jl`) — the settings a prepared file was made with: stored in the
   file, compared by `build_simulation`; and the record of the setup and commit each run writes.
4. **Grids** (`src/Grids.jl`) — `EvenGrid`, the `domain_grid`/`simulation_grid` hooks, and the edge
   vocabulary (`LATERAL_EDGES`, `open_edges`).
5. **Plotting** (`src/Plotting.jl`) — one `plot_*` function per pipeline, dispatching on config
   supertypes, and the `plot_path` generic each pipeline adds a method to.
6. **Bathymetry** (`src/Bathymetry/`) — `prepare_bathymetry` and the nine-stage
   `smooth_bathymetry_gaps!` pipeline (order is forced; see the doc before reordering).
7. **Regridding** (`src/Regridding.jl`) — the core `Forcing`, `InitialState` and `BoundaryData`
   share: source records and time axes, water masks, the projected source grid and its rotation,
   the interpolation kernel, and the prepared files' layout.
8. **Atmosphere** (`src/Atmospheres/`) — `prepare_atmosphere`, NORA3 read/download.
9. **Data sources** (`src/DataSources/`) — the datasets the adapters share: NorKyst-800m
   (`NorKyst.jl`: endpoints, variable names, source grid, subset download) and TOPAZ5-ECOSMO
   (`Topaz.jl`, biogeochemistry for the initial-state and boundary adapters).
10. **Observations** (`src/Observations/`) — `Station`, the observation sources
   (`KartverketSeaLevel`, `VannmiljoObservations`, `CsvObservations`), the one file layout they all
   write and read, and `download_observations`, which fetches the setup's `observation_configs` over
   its grid's box.
11. **Forcing** (`src/Forcing/`) — the interior forcing pipeline (`prepare_forcing`,
    `download_forcing`) and its NorKyst adapters.
12. **Initial state** (`src/InitialState/`) — `download_initial_state`, `prepare_initial_state`:
    one source record at its config's `start_date` for `FromInitialState`, and its NorKyst adapter.
13. **Rivers** (`src/Rivers/`) — the river pipeline (`add_rivers`) and its NVE adapter.
14. **Boundary conditions** (`src/Boundaries/BoundaryConditions/`) — the `boundary_condition_sides`
    hook, `model_boundary_conditions` (the default merge on any model config), `AirSeaFluxes`,
    `QuadraticBottomDrag`, and `OpenLateralBoundaryFromData`, the condition that reads the prepared
    open-boundary data.
15. **Boundary data** (`src/Boundaries/BoundaryData/`) — the open-boundary data pipeline
    (`download_boundary_data`, `prepare_boundary_data`, `boundary_series`) and its NorKyst adapters.
    Independent of `BoundaryConditions`; `build_simulation` hands one's output to the other.
16. **Advection schemes** (`src/AdvectionSchemes.jl`) — `RiverMouthAdvection` (first-order upwind
    horizontally around the river mouths and, optionally, in coastal columns),
    `SurfaceLayerAdvection` (one scheme in the top cells, another below) and
    `model_tracer_advection`, the hook `coupled_model` builds the tracer advection through.
17. **Simulations** (`src/Simulations.jl`) — `CoupledHydrostaticModel` and `coupled_model`,
    `RunConfig`, `build_simulation` (staged in `assemble_simulation`: `validate_model_inputs`,
    `model_inputs`, `coupled_model`)/`run_simulation` (`run_loops`), writers, callbacks, looping,
    checkpointing, initial conditions, the run tag.
18. **Downslope** (`src/Downslope.jl`) — `DownslopeFlow`, a callback that takes dense water on a
    step down the slope to its own level (Campin & Goosse 1999, as MITgcm's `down_slope`).
19. **Validation** (`src/Validation/`) — the only module that runs *after* a simulation: skill
    and tidal statistics, and the comparison figures; with a
    `ValidationConfig`, columns and domain statistics from the 3D snapshots and depth-band tables.
    It reads the observations `download_observations` fetched; `StationWriter` (in `Simulations`) is
    what a run writes for it.
20. **CLI** (`src/CLI.jl`) — `fjord_config` (loads a config file), subcommand dispatch, logging.
21. **Top-level** (`src/FjordSim.jl`) — re-exports and `main`.

## Setups

No setup is part of the package. A setup is a script whose last expression is a `FjordConfig`,
passed by path to `--config` and loaded by `fjord_config`; `examples/` holds the worked ones, one
folder per fjord, the variants beside the setup they `include` (`oslofjorden/oslofjorden_npzd.jl`), and a setup's own
config types and hooks in `<setup>_hooks.jl` beside it. Adding a fjord is one new folder with one file. `CoupledHydrostaticModel`, `RunConfig` and everything they nest have
**no defaults** — every field is a scientific choice a setup must state. How to write one is
`docs/setups.md`; why a setup has the values it has goes in a one-line comment beside each value,
the measurements behind it in the folder's `README.md`.

## GPU & Kernel Compatibility

Forcing callables (e.g. `ForcingFromFile`) and any function called inside an Oceananigans
kernel must follow these rules:

- Mark with `@inline`
- Use `ifelse` — never short-circuiting `&&`/`||` or ternary `?:` inside kernels
- Must be type-stable and allocation-free
- Never loop over grid points outside kernels — use `launch!` via KernelAbstractions
- Use literal zeros: `max(0, a)` not `max(zero(FT), a)`
- Never hardcode `Float64` literals (`0.0`, `1.0`) in kernels or constructors — use `zero(grid)`,
  `one(grid)`, `convert(FT, val)`, or rational literals like `1//2`
- Use `on_architecture` for CPU↔GPU data transfers — never call `Array()` or `CuArray()` directly
- Always index fields with three indices: `field[i, j, k]` — 2D indexing appears to work on some
  fields by coincidence but is unsupported and will break

`src/Forcing/Forcing.jl` already demonstrates the correct pattern; match it when adding new
forcings.

## Type Stability

- All structs must have concrete field types — no `Any`, no abstract field types
- Configs are immutable: a step returns what it derives, and a variant is a copy made with `@reset`
- User-facing constructors may accept flexible arguments, but the returned struct must be
  fully typed (follow the materialization pattern from NumericalEarth if needed)
- Type annotations are for dispatch only, not documentation
- Profile with `@code_warntype` when touching GPU-executed paths

## Import Conventions

- Extend functions via `function Mod.foo(...) ... end` — never `import Mod: foo` to extend
- Exports go at the top of each module file, before other code
- Export only what a setup names: built-in configs, writers, boundary conditions, pipeline steps.
  Abstract supertypes, hooks and internals stay unexported and are reached through their module
  (`using FjordSim.Configs: AbstractRiverConfig`, `Rivers.river_series(config::MyRivers, times)`).
  A submodule exports nothing the top level does not re-export
- Keep imports explicit so the dependency surface stays auditable

## Tests

- **Ask before running the suite.** `Pkg.test` forces `--check-bounds=yes`, as PkgEval does, which
  catches out-of-bounds reads that `@inbounds` hides; it recompiles every package, and its first model
  build exceeds 30 GB of RAM on Julia 1.12 but peaks at 6 GB on 1.13 (about 70 min on 4 vCPU). Check free memory first and say whether
  it fits. Without bounds checks,
  `julia --project test/runtests.jl` needs about 5 GB.
- **Tests are general, never setup-specific.** Never assert a value a setup states — a grid size, a
  box, a year, a `start_date`, a station list, which dataset it picks. Those are the setup author's
  to change, and a test that pins them turns every scientific choice into a test failure. The one
  test reading `examples/` is "Example setups", which checks only that each setup still loads.
- Build fixtures from `test/utilities.jl` (`test_run_config`, `immersed_test_grid`, ...).
  A config file a test writes is evaluated in `Main`, so it can call those fixtures too.
- **Do not test plotting.** No test asserts that a figure was drawn or how it looks.
- The suite is offline: write a fixture file rather than fetching one. Anything needing the network
  is a manual integration check, not a test.

## Code Style

- Avoid abbreviations: `latitude` not `lat`, `temperature` not `temp` (exception: physics
  symbols `T`, `S`, `u`, `v`, `λ`, `φ` are conventional)
- Keyword args: no-space inline `f(x=1)`, single-space multiline `f(\n    a = 1,\n    b = 2\n)`
- No trailing whitespace, no trailing blank lines; files end with exactly one newline
- Always use explicit `return` in functions longer than one expression
- Delete commented-out code — git is the history; no debugging artifacts or stale copy-paste
- Comments are for any reader, on any machine, at any later time: state what holds for everyone —
  what the code does and why, and measured numbers with what they were measured on. Never the
  author's situation or the file's history: not "the FileGDB is already on this machine", "Lista
  has no run yet", "the 42 m layers this file had", "from your environment". A machine's state
  belongs nowhere in the repo; an open problem goes in `KNOWN_ISSUES.md`; history goes in the commit
  message.

## Writing docs, CLAUDE.md and KNOWN_ISSUES.md

- **No user- or account-specific information in any checked-in file** — no names, email addresses,
  personal account permissions ("this account cannot …"), local paths of one machine, or one
  person's preferences. Describe what the code or workflow does ("the workflow starts the VM through
  two Cloud Run jobs"), not who can do what. Personal facts and preferences go in Claude's memory.
- **CLAUDE.md holds only what every task needs.** Procedures and rationale go in `docs/` or
  `gcp/README.md`, with a row in the docs table above; don't copy their content here.
- **A setup's notes live in its folder.** A problem with one setup's simulation goes in
  `examples/<fjord>/KNOWN_ISSUES.md`; a fact about the data it uses (a gauge gap, a station the grid
  does not resolve, a dataset from another period) in `examples/<fjord>/README.md`. Create either
  file when the setup gets its first such entry. The root `KNOWN_ISSUES.md` holds only issues of the
  package itself.
- **Remove fixed issues from `KNOWN_ISSUES.md`** when fixing them — don't mark them and leave them.
  If an open issue needs a result the fix produced, fold that result into the open issue in a line
  or two; the full record of what was done goes in the commit message.

## Common Pitfalls

- Never set `Oceananigans.defaults.FloatType` in a setup: it is process-wide, so every config built
  after it — other setups, test fixtures — silently changes precision. The simulation's float type
  is `EvenGrid`'s `float_type` (default `Float32`, for GPU speed), and a setup passes that same `FT`
  to every model component that takes one (`WENO(FT)`, `CATKEVerticalDiffusivity(FT; ...)`,
  `FreezingLimitedOceanTemperature(FT)`, ...), since those read the global when not given one. The
  model clock stays `Float64` whatever the grid is (`coupled_model`): a `Float32` kernel time
  rounds to a different `FieldTimeSeries` slice than the host near an exact hour and faults on GPU.
- Never extend `getproperty` to fix undefined-property bugs — fix the caller instead
- A variable named the same as a function produces "type is not callable" — rename the variable
- Never add/remove/change `[deps]` in `Project.toml` on your own initiative; only touch
  `[compat]` when explicitly asked. But if a dependency would meaningfully simplify the
  implementation, *ask* — do not silently contort the design to avoid it. This applies to packages
  already present transitively (e.g. `KernelAbstractions` via Oceananigans), where a direct
  `[deps]` entry costs nothing but is still required to `using` them.
- `Pkg.resolve()` only *checks* the manifest against `[compat]`; it will not move a version to
  satisfy a widened bound, and reports `empty intersection between X@old and project compatibility`
  instead. Use `Pkg.update()` after raising a compat bound. (`Pkg.up` is not a name in current Pkg.)
- `Base.@kwdef` on a *parametric* struct does not convert its arguments, unlike on a
  non-parametric one: the generated constructor keeps the declared field types in its signature,
  so `RunConfig(loops = 1.0, ...)` is a `MethodError` where `loops = 1` is fine: give every
  field in its declared type, `start_date`/`stop_date` as `DateTime`s. `RunConfig` is now the
  **only** config the rule reaches: every other one is either non-parametric, or — like `SnapshotWriter`, `ProgressCallback` and
  `CoupledHydrostaticModel`, all of which *are* parametric — has a hand-written keyword
  constructor that converts. `Regridding.PreparedVariable` is the one internal type the rule reaches
  too, for the same reason.

## Key conventions

- Bathymetry convention: `h < 0` = below sea level (bottom height), `h >= 0` = land.
- Data files default to `~/FjordSim_data/<fjord>/` and results to `~/FjordSim_results/<fjord>/`,
  the latter from the run config's `results_root`. A setup must build both with
  `fjord_data_root("<fjord>")` / `fjord_results_root("<fjord>")` (`src/Utils.jl`) rather than
  `joinpath(homedir(), ...)`: those read `FJORDSIM_DATA_ROOT` / `FJORDSIM_RESULTS_ROOT`, which is
  what lets one setup run unchanged on a laptop and on a cloud VM's staging disk. A setup sharing
  another fjord's downloads passes that other name, so a relocation moves both.
- Open-boundary convention: the domain is open on any subset of its four lateral edges — none, one,
  or all four for a region in the open ocean — named once by the boundary data config's `open_edges`
  and read through the `open_edges` accessor as a `Vector{Symbol}`, empty for a setup naming no
  boundary data config, whose lateral boundaries are then all closed walls. Everything that acts on an edge
  dispatches on `Val(edge)` and every consumer *iterates*, so the four edges are independent; the
  prepared boundary file names every variable for its side (`south_T`), which is how they all fit in
  one file on one time axis.
