# Where a run starts from: the initial-conditions configs, and reading the state each one names.

"""
    FromForcing(date = nothing)

Initial conditions read from the prepared forcing file the simulation is already reading, at
`date` — or at the simulation's `start_date` when `date` is `nothing`.

The file is on the model grid by construction (`prepare_forcing` regrids onto it), so this is a
plain read: no regridding, no inpainting, no `NumericalEarth` dataset wrapper.
"""
struct FromForcing{D} <: AbstractInitialConditionsConfig
    date::D
end

FromForcing() = FromForcing(nothing)

"""
    FromInitialState()

Initial conditions read from the file `prepare_initial_state` wrote: a single record on the model
grid, at the initial-state config's `start_date`. Needs an `initial_state_config`, and the file must
have been prepared for the run's own `start_date` — see `initial_state_variables`.
"""
struct FromInitialState <: AbstractInitialConditionsConfig end

"""
    FromResults(path, date = nothing)

Initial conditions read from a previous run's snapshot file, at `date` — or from its last record
when `date` is `nothing`.

A relative `path` resolves against `results_root`, like `output_file` does. Naming a `date` requires
the file to carry the `$RESULTS_START_DATE_ATTRIBUTE` attribute `build_simulation` writes, since a
snapshot's time axis is seconds from its own model zero; a file without it can only be read by its
last record. The date takes the nearest record within half the snapshot
interval, so any record is reachable by its scheduled instant although an adaptive time step writes
it a little late — see `results_record_index`.
"""
struct FromResults{D} <: AbstractInitialConditionsConfig
    path::String
    date::D
end

FromResults(path::String) = FromResults(path, nothing)

"""
    initial_conditions_date(initial_conditions, start_date)

Which instant to read, defaulting an unnamed date to the run's own `start_date`.
"""
initial_conditions_date(::FromForcing{Nothing}, start_date) = start_date
initial_conditions_date(initial_conditions::FromForcing, start_date) = initial_conditions.date

"""
    resolve_initial_conditions(initial_conditions, grid, config, tracers)

Turn a run config's `initial_conditions` into the `NamedTuple` `set!(model; ...)` consumes. `config`
is the whole setup, so each kind of source reads the component its data comes from: `FromForcing`
the prepared forcing, `FromInitialState` the prepared initial state, `FromResults` the run's
`results_root`.

Dispatched on the kind of source, so `coupled_model` receives something splattable and applies it
with a single `set!`. A `NamedTuple` — constants, functions or fields — passes straight through.

What gets set is every tracer in `tracers` (the model config's `model_tracers`) plus `u` and `v`,
intersected with what the source file actually carries — see `state_variables`.

The free surface `η` and any closure-owned tracer the config does not name (CATKE's `e`) keep their
defaults, so reading a state in is a *warm start*, not a restart: the barotropic mode and the
turbulence field re-adjust over the first hours. Use `pickup` for an exact continuation.
"""
resolve_initial_conditions(initial_conditions::NamedTuple, grid, config, tracers) = initial_conditions

function resolve_initial_conditions(initial_conditions::FromForcing, grid, config, tracers)
    date = initial_conditions_date(initial_conditions, start_date(run_config(config)))
    return forcing_state(resolve_forcing_file(forcing_config(config)), grid, date, tracers)
end

resolve_initial_conditions(::FromInitialState, grid, config, tracers) = initial_state_variables(
    simulation_initial_state_path(initial_state_config(config)),
    grid,
    start_date(run_config(config)),
    tracers,
)

function resolve_initial_conditions(initial_conditions::FromResults, grid, config, tracers)
    filepath = results_state_path(initial_conditions, run_config(config))
    isfile(filepath) || error("Results file $filepath does not exist.")
    @info "Initial conditions from results $filepath"
    return results_state(filepath, grid, initial_conditions.date, tracers)
end

"""
    results_state_path(initial_conditions, config)

Where `FromResults` reads from: its `path` as given when absolute, resolved against `results_root`
when relative — the same rule `output_file` follows, so a previous run's output can be named by its
filename alone.
"""
results_state_path(initial_conditions::FromResults, config) =
    isabspath(initial_conditions.path) ? initial_conditions.path :
    joinpath(results_root(config), initial_conditions.path)

"""
    forcing_state(filepath, grid, date, tracers)

The state variables a prepared forcing file holds at `date`.

The `_lambda` twins are relaxation rates rather than state, so only the bare names are read.
"""
function forcing_state(filepath, grid, date, tracers)
    @info "Initial conditions from forcing $filepath at $date"
    return NCDataset(filepath) do ds
        validate_state_dimensions(filepath, ds, grid, ("Nx", "Ny", "Nz"))
        dates = ds["time"][:]
        index = findfirst(==(date), dates)
        isnothing(index) && error(
            "No forcing record at $date in $filepath, whose axis runs $(first(dates)) to " *
            "$(last(dates)). Name a date on that axis, or prepare forcing covering $date.",
        )
        return state_variables(ds, index, eltype(grid), tracers)
    end
end

# There is no forcing file because the setup names no forcing config at all — `resolve_forcing_file`
# returns `nothing` for one. Stated here rather than left to fail inside `NCDataset(nothing)` after
# the grid has been built.
forcing_state(::Nothing, grid, date, tracers) = error(
    "Initial conditions are `FromForcing`, but this setup names no `forcing_config`, so there is no " *
    "prepared forcing file to read a state from. Name one, give `initial_conditions` a `NamedTuple` " *
    "of constants, start from one day of source data with `FromInitialState`, or from a previous " *
    "run's snapshot with `FromResults`.",
)

"""
    initial_state_variables(filepath, grid, start_date, tracers)

The state variables a prepared initial-state file holds, refusing a file prepared for another
`start_date`: the record is chosen when the file is prepared, so a changed `start_date` would
otherwise start the run from the old one.
"""
function initial_state_variables(filepath, grid, start_date, tracers)
    isfile(filepath) || error(
        "Initial state $filepath does not exist. Run `julia --project -m FjordSim " *
        "download_initial_state` and `prepare_initial_state` for this setup first.",
    )
    @info "Initial conditions from initial state $filepath"
    return NCDataset(filepath) do ds
        validate_state_dimensions(filepath, ds, grid, ("Nx", "Ny", "Nz"))
        prepared_date = DateTime(ds.attrib[INITIAL_STATE_DATE_ATTRIBUTE])
        prepared_date == start_date || error(
            "$filepath was prepared for start_date $prepared_date, but this run starts at $start_date. " *
            "Set the initial-state config's `start_date` to the run's and re-run " *
            "download_initial_state and prepare_initial_state.",
        )
        @info "Reading the initial state recorded at $(only(ds["time"][:]))"
        return state_variables(ds, 1, eltype(grid), tracers)
    end
end

initial_state_variables(::Nothing, grid, start_date, tracers) = error(
    "Initial conditions are `FromInitialState`, but this setup names no `initial_state_config` to " *
    "read a state from. Name one, or give `initial_conditions` a `NamedTuple` of constants.",
)

"""
    results_state(filepath, grid, date, tracers)

The state variables a previous run's snapshot file holds at `date`, or at its last record when
`date` is `nothing`.
"""
function results_state(filepath, grid, date, tracers)
    return NCDataset(filepath) do ds
        validate_state_dimensions(filepath, ds, grid, ("λ_caa", "φ_aca", "z_aac"))
        return state_variables(ds, results_record_index(filepath, ds, date), eltype(grid), tracers)
    end
end

"""
    results_record_index(filepath, ds, date)

Which record of a snapshot file `date` names. Its time axis is seconds from the run's own model
zero, so the instant that zero stood for has to come from the file's own
`$RESULTS_START_DATE_ATTRIBUTE` attribute; `nothing` takes the last record and needs no attribute.

`date` names the nearest record, which must lie within `record_tolerance` of it: under an adaptive
time step a `TimeInterval` writer fires on the first step past each scheduled instant, so its
records drift off the schedule by up to a step. The instant actually read is logged, since it is not
quite the one asked for.
"""
results_record_index(filepath, ds, ::Nothing) = ds.dim["time"]

"""
    record_tolerance(ds)

How far from a named date a snapshot record may lie and still be the one that date names: half the
writer's `interval`, which Oceananigans records for a `TimeInterval` schedule, so every record is
reachable and no date is ambiguous between two. A file with no `interval` — another schedule, or one
cut down to a few records by hand — has no schedule to be near, so its dates must match to 1 s.
"""
record_tolerance(ds) = haskey(ds.attrib, "interval") ? ds.attrib["interval"] / 2 : 1

function results_record_index(filepath, ds, date::DateTime)
    haskey(ds.attrib, RESULTS_START_DATE_ATTRIBUTE) || error(
        "$filepath carries no `$RESULTS_START_DATE_ATTRIBUTE` attribute, so its time axis " *
        "(seconds from that run's model zero) cannot be turned into a date. Read its last record " *
        "with `FromResults(path)` instead, or re-run the simulation that wrote it.",
    )

    source_start = DateTime(ds.attrib[RESULTS_START_DATE_ATTRIBUTE])
    seconds = Second(date - source_start).value
    times = ds["time"][:]
    index = argmin(abs.(times .- seconds))
    tolerance = record_tolerance(ds)

    abs(times[index] - seconds) <= tolerance || error(
        "No record within $tolerance s of $date in $filepath, whose axis runs $source_start to " *
        "$(source_start + Second(round(Int, last(times)))).",
    )

    @info "Reading record $index, $(source_start + Millisecond(round(Int, 1000 * times[index])))"
    return index
end

"""
    state_variables(ds, index, FT, tracers)

The state variables `ds` carries at time `index`, as a `NamedTuple` of `FT` arrays.

Which variables those are comes from the run config's `tracers` plus the two horizontal
velocities — never a list written out here, so a setup that adds a biogeochemical tracer gets it read
back without this module being touched. The rule is
`(map(String, tracers) ∪ ("u", "v")) ∩ keys(ds)`, the same one `forcing_from_file` uses to decide
which forcing terms to build, so the two cannot disagree about what the state is.

Intersecting with the file's own variables is what lets one reader serve a forcing file and a
snapshot file: they need not carry the same set, and a tracer the source lacks is simply left at its
default rather than being an error.
"""
function state_variables(ds, index, FT, tracers)
    names = (map(String, tracers) ∪ ("u", "v")) ∩ keys(ds)
    return (; (Symbol(name) => finite_slab(ds[name][:, :, :, index], FT) for name in names)...)
end

"""
    finite_slab(data, FT)

`data` as `FT` with every missing or non-finite cell replaced by zero.

Both sources mark land that way, and in both it is exactly the cells this grid immerses — the
forcing file's mask comes from `peripheral_node` on this very grid, and a snapshot was written from
a field on it — so zeroing them fills only cells the model never reads.

`FT` is the grid's element type, not the file's: `set!` moves the array to the model's architecture
and `copyto!`s it into the field, and a `Union{Missing,Float32}` array cannot become a `CuArray` at
all while a mismatched element type need not convert on the device.
"""
finite_slab(data, FT) =
    map(value -> ismissing(value) || !isfinite(value) ? zero(FT) : convert(FT, value), data)

"""
    validate_state_dimensions(filepath, ds, grid, names)

Check the file's horizontal and vertical extents are the grid's, so a state file from another setup
is a clear error rather than a silent misread.
"""
function validate_state_dimensions(filepath, ds, grid, names)
    expected = size(grid)
    found = ntuple(index -> ds.dim[names[index]], 3)
    found == expected || throw(
        DimensionMismatch("$filepath is $found but the simulation grid is $expected"),
    )
    return nothing
end
