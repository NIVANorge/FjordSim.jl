# The prepared files a run reads: where they are, and the checks that each one exists, was made with the
# setup's settings and covers the run's period.

"""
    simulation_forcing_path(config)

Which prepared forcing file the simulation reads: the one `prepare_forcing` wrote, or `nothing`
for a setup naming no forcing at all. The rivers are not in it — they have a file of their own,
`resolve_river_file`.
"""
simulation_forcing_path(::Nothing) = nothing
simulation_forcing_path(config::AbstractForcingConfig) = forcing_path(config)

"""
    simulation_initial_state_path(config)

Where `FromInitialState` reads from, or `nothing` for a setup naming no initial state. Not checked to
exist here, since only `FromInitialState` reads it.
"""
simulation_initial_state_path(::Nothing) = nothing
simulation_initial_state_path(config::AbstractInitialStateConfig) = initial_state_path(config)

"""
    resolve_river_file(rivers)

The river file `build_simulation` reads: `river_forcing_path(rivers)`, checked to exist and reported
by the step that writes it if it does not — or `nothing`, for a setup naming no rivers.
"""
resolve_river_file(::Nothing) = nothing

function resolve_river_file(rivers::AbstractRiverConfig)
    river_file = river_forcing_path(rivers)
    isfile(river_file) || error(
        "River file $river_file does not exist. Run `julia --project -m FjordSim add_rivers` for " *
        "this setup first.",
    )
    return river_file
end

"""
    resolve_forcing_file(forcing_config)

The prepared forcing file `build_simulation` reads: `simulation_forcing_path(forcing_config)`,
checked to exist and reported by the step that writes it if it does not — or `nothing`, for a setup
naming no forcing at all, which is not a prerequisite to check.
"""
resolve_forcing_file(::Nothing) = nothing

function resolve_forcing_file(forcing_config::AbstractForcingConfig)
    forcing_file = simulation_forcing_path(forcing_config)
    isfile(forcing_file) || error(
        "Prepared forcing $forcing_file does not exist. Run `julia --project -m FjordSim " *
        "prepare_forcing` for this setup first.",
    )
    return forcing_file
end

"""
    validate_time_coverage(label, range, start_date, stop_date, remedy)

Check a prepared file's date `range` contains the run's whole interval.

Both readers use `Cyclical()` time indexing, which does not fail outside the data it was given —
it wraps, so a run that outlasts its forcing quietly replays the beginning and a run that starts
before it quietly reads the end. This is what makes that unreachable instead of merely unlikely.
A `nothing` range is a source that cannot report its dates, and is skipped.
"""
validate_time_coverage(label, ::Nothing, start_date, stop_date, remedy) = nothing

function validate_time_coverage(label, range, start_date, stop_date, remedy)
    first_available, last_available = range

    start_date >= first_available || error(
        "The run starts at $start_date but the $label only begins at $first_available. Move the " *
        "run config's `start_date` to $first_available or later, or $remedy.",
    )
    stop_date <= last_available || error(
        "The run ends at $stop_date but the $label stops at $last_available. Move the run " *
        "config's `stop_date` to $last_available or earlier, or $remedy.",
    )

    return nothing
end

"""
    validate_model_inputs(config, run)

Check every prepared file the model reads exists, was made with the settings the setup has
(`prepared_files`) and spans the run window, before the grid is built.

One window, not `loops` of them: every repetition replays the same interval, so what the prepared
files have to span does not grow with the loop count. Each check goes through a hook on its own
config (`forcing_date_range`, `atmosphere_date_range`, …), so nothing here names a file layout.
"""
function validate_model_inputs(config::AbstractFjordConfig, run)
    forcing_file = resolve_forcing_file(forcing_config(config))
    rivers = river_config(config)
    river_file = resolve_river_file(rivers)
    first_date = start_date(run)
    last_date = stop_date(run)

    validate_prepared_files(prepared_files(config, run))

    validate_time_coverage(
        "forcing $forcing_file",
        forcing_date_range(forcing_config(config), forcing_file),
        first_date,
        last_date,
        "widen the forcing config's `start_date`/`stop_date` and download and prepare it again",
    )
    validate_time_coverage(
        "rivers $river_file",
        river_date_range(rivers),
        first_date,
        last_date,
        "widen the river config's `start_date`/`stop_date` and re-run add_rivers",
    )
    validate_time_coverage(
        "atmosphere",
        atmosphere_date_range(atmosphere_config(config)),
        first_date,
        last_date,
        "widen the atmosphere config's `start_date`/`stop_date` and download and prepare it again",
    )
    validate_time_coverage(
        "open-boundary data",
        boundary_date_range(boundary_data_config(config)),
        first_date,
        last_date,
        "widen the boundary data config's `start_date`/`stop_date` and download and prepare it again",
    )

    return nothing
end

"""
    prepared_files(config, run)

The prepared files the run reads, as `FjordSim.Provenance.validate_prepared_files` takes them: the
step that writes each, its path and the settings it should have been made with, in the order the
steps run. The initial state only for a run that starts from it.
"""
function prepared_files(config::AbstractFjordConfig, run)
    grid = grid_config(config)
    bathymetry = bathymetry_config(config)
    on_grid = bathymetry_settings(grid, bathymetry, boundary_data_config(config))
    atmosphere = atmosphere_config(config)

    return [
        (; step = "prepare_bathymetry", filepath = bathymetry_path(bathymetry), settings = on_grid)
        prepared_file("prepare_forcing", forcing_path, forcing_config(config), on_grid)
        prepared_file(
            "prepare_initial_state", initial_state_path,
            initial_state_source(initial_conditions(run), config), on_grid,
        )
        prepared_file("add_rivers", river_forcing_path, river_config(config), on_grid)
        prepared_file("prepare_boundary_data", boundary_data_path, boundary_data_config(config), on_grid)
        prepared_atmosphere(grid, atmosphere)
    ]
end

prepared_file(step, path, ::Nothing, on_grid) = []
prepared_file(step, path, dataset, on_grid) =
    [(; step, filepath = path(dataset), settings = dataset_settings(on_grid, dataset))]

prepared_atmosphere(grid, ::Nothing) = []
prepared_atmosphere(grid, atmosphere) = [(;
    step = "prepare_atmosphere",
    filepath = atmosphere_path(atmosphere),
    settings = atmosphere_settings(grid, atmosphere),
)]

initial_state_source(initial_conditions, config) = nothing
initial_state_source(::FromInitialState, config) = initial_state_config(config)
