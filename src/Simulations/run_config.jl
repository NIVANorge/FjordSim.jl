# The run config, its time step and the run tag.

"""
    AdaptiveTimeStep(; initial_time_step, cfl, max_time_step, max_time_step_change)

An Oceananigans time-step wizard: the step is chosen each iteration from the advective CFL, starting
from `initial_time_step` and growing by at most `max_time_step_change` per step.

The wizard uses `cell_advection_timescale_coupled_model`, which reaches through the coupled model to
the ocean — the coupled model has no advective timescale of its own.
"""
struct AdaptiveTimeStep <: AbstractTimeSteppingConfig
    initial_time_step::Float64
    cfl::Float64
    max_time_step::Float64
    max_time_step_change::Float64
end

AdaptiveTimeStep(; initial_time_step, cfl, max_time_step, max_time_step_change) = AdaptiveTimeStep(
    Float64(initial_time_step),
    Float64(cfl),
    Float64(max_time_step),
    Float64(max_time_step_change),
)

"""
    initial_time_step(config)

The `Δt` a simulation starts at, in seconds.

Separate from `attach_time_stepping!` because the two happen at different moments: the step is needed
when the `Simulation` is constructed, the policy only once it exists.
"""
initial_time_step(config::AdaptiveTimeStep) = config.initial_time_step

"""
    attach_time_stepping!(simulation, config::AdaptiveTimeStep)

Install an Oceananigans time-step wizard on `simulation`.

Deliberately does not touch `simulation.Δt`: the starting step is `initial_time_step`, applied once
when the `Simulation` is constructed, and `restart_loop!` leaves `Δt` alone so a repetition keeps the
step the previous one converged on rather than re-ramping.
"""
function attach_time_stepping!(simulation, config::AdaptiveTimeStep)
    conjure_time_step_wizard!(
        simulation;
        cfl = config.cfl,
        max_Δt = config.max_time_step,
        max_change = config.max_time_step_change,
        cell_advection_timescale = cell_advection_timescale_coupled_model,
    )

    return simulation
end

"""
    RunConfig(; results_root, architecture, writers, callbacks, time_stepping, ...)

Run configuration: how a model built from a setup's prepared data is run.

**No field has a default**, here and in each of the three nested configs. Every knob is a scientific
choice about a particular fjord, and a default would let one setup silently inherit another's — so a
setup that forgets one gets an `UndefKeywordError` naming it rather than a plausible-looking run.
The setup file is the complete statement of what the simulation is; nothing about it is hidden here.

The fields split into three nested configs and the run control that ties them together, and the
split is by *what dispatches on what*: each writer by `attach_writer!`, each callback by
`attach_callback!`, and `time_stepping` by `attach_time_stepping!`, so another kind of output or a
different diagnostic is a new subtype rather than an edit to `build_simulation`. What the model is,
and its boundary conditions, are not here: they are the setup's `model_config` and
`boundary_condition_configs`.

# Fields
- `results_root`: the directory every writer, and the run log, resolves against.
- `architecture`: `:auto`, `:cpu` or `:gpu`, resolved by `run_architecture`. A `Symbol`
  rather than a live `CPU()`/`GPU()` so this config's field types stay concrete and a setup file
  loads on a machine with no GPU.
- `writers`: a tuple of `AbstractWriterConfig`s. `()` writes nothing.
- `callbacks`: a tuple of `AbstractCallbackConfig`s. `()` reports nothing.
- `time_stepping`: an `AbstractTimeSteppingConfig`.
- `initial_conditions`: where the ocean state starts from — a `NamedTuple` of constants, fields or
  functions, a `FromForcing`, a `FromInitialState`, or a `FromResults`. `build_simulation` puts it through
  `resolve_initial_conditions`, so what reaches `coupled_model` is always a `NamedTuple` `set!`
  accepts.
- `start_date`: the calendar instant model time zero stands for.
- `stop_date`: the calendar instant the run window ends at, so one pass lasts `run_duration`.
- `loops`: how many times to run that window, carrying the ocean state across each restart. `1`
  runs it once. See `run_simulation`.
- `pickup`: resume from the newest checkpoint under `results_root` instead of starting fresh.
  Requires a `CheckpointWriter`.

Nothing that could be derived from another config is a field at all: which forcing, river and
open-boundary files and which atmosphere reader all come from `forcing_config`, `river_config`,
`boundary_data_config` and `atmosphere_config`.

`start_date` is a field rather than something derived from an input file because every prepared
file has its *own* first record, and zeroing each reader's axis there would run files with different
first records out of phase. One stated instant is the only thing they can all agree on, and
`validate_time_coverage` checks each file actually spans `[start_date, stop_date]` rather than
letting `Cyclical()` wrap the shortfall.

`Base.@kwdef` on a *parametric* struct generates a constructor that does not convert, so every
field has to be given in its declared type — `loops = 1`, not `1.0`. The nested configs are the
exception: each has a hand-written keyword constructor that converts, so an integer duration is fine
in a writer or a time-stepping config.
"""
Base.@kwdef struct RunConfig{W,CB,TS,I} <: AbstractRunConfig
    results_root::String
    architecture::Symbol
    writers::W
    callbacks::CB
    time_stepping::TS
    initial_conditions::I
    start_date::DateTime
    stop_date::DateTime
    loops::Int
    pickup::Bool
end

Configs.results_root(config::RunConfig) = config.results_root
Configs.writers(config::RunConfig) = config.writers
Configs.callbacks(config::RunConfig) = config.callbacks
Configs.time_stepping(config::RunConfig) = config.time_stepping
Configs.initial_conditions(config::RunConfig) = config.initial_conditions
Configs.start_date(config::RunConfig) = config.start_date
Configs.stop_date(config::RunConfig) = config.stop_date

"""
    run_duration(config)

Seconds of simulated time one pass through the run window lasts: `start_date` to `stop_date`. The
`stop_time` Oceananigans' `Simulation` takes.
"""
run_duration(config) = (stop_date(config) - start_date(config)) / Second(1)
Configs.loops(config::RunConfig) = config.loops
Configs.pickup(config::RunConfig) = config.pickup

"""
    run_architecture(config)

Resolve `config.architecture` to a live `CPU()` or `GPU()`.

Shares the `Val`-dispatched methods of `interpolation_architecture`, so `:auto` picks the GPU when
`CUDA.functional()` and `:gpu` errors rather than silently falling back — the same behavior, and
the same message, as the forcing interpolation.
"""
run_architecture(config::RunConfig) =
    interpolation_architecture(Val(config.architecture))

"""
The wall-clock instant this process started, as the fragment `run_tag` names a run's files with.

Filled in by `__init__` rather than by a `const` initialized with `now()`, which would freeze the
moment the package was precompiled into every later run.
"""
const LAUNCH_TAG = Ref("")

__init__() = LAUNCH_TAG[] = format(now(), "yyyymmddTHHMMSS")

"""
    run_tag(config)

The run's identity as a filename fragment: the wall-clock instant this process started, as
`yyyymmddTHHMMSS`.

The launch instant rather than the simulated `start_date`, so it distinguishes *invocations* and a
re-run cannot overwrite an earlier one's output. Which simulated window a file covers is recorded in
the snapshot's `start_date` global attribute rather than in its name. Seconds are in the format so a
crash and an immediate relaunch do not collide.

Constant for the life of the process, so `results_path`, `FjordSim.CLI.log_path` and the checkpointer
all agree however often they ask. `config` is taken only so a simulation-config subtype can name its
runs differently.
"""
run_tag(::AbstractRunConfig) = LAUNCH_TAG[]
