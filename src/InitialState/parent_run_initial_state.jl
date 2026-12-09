# Nested-run adapter for the initial state: another FjordSim run's daily `SnapshotWriter` record at
# `start_date` (`DataSources/ParentRun.jl`). The download step extracts the box around this domain
# into one source file on the parent's own grid.

using Dates: DateTime, Millisecond, @dateformat_str
import Dates
using Oceananigans.Grids: x_domain, y_domain

using ..ParentRun:
    parent_source_grid,
    write_source_file,
    results_start_date,
    snapshot_record,
    snapshot_box,
    snapshot_profiles,
    snapshot_depths

const PARENT_RUN_STATE_VARIABLES = ["T", "S", "u", "v"]

"""
    ParentRunInitialStateConfig

The state of another FjordSim run at `start_date`, for a domain nested inside it, from the parent's
`SnapshotWriter` files. The record nearest `start_date`, within half the writer's interval, is used.
`u` and `v` are averaged to the parent's cell centres before the regridding, as a `StationWriter`
does.

# Fields
- `data_root`: Directory holding this setup's initial-state files. Required.
- `output_directory`: Name of the directory the extracted record is written to. Required.
- `output_file`: Name of the prepared NetCDF written by `prepare_initial_state`.
- `snapshot_files`: The parent's snapshot files (every part), absolute or relative to `data_root`.
  Required.
- `margin`: Degrees of longitude/latitude the extracted box reaches past the domain on every side.
- `parameters`: Which of `$(join(PARENT_RUN_STATE_VARIABLES, ", "))` to extract. Required.
- `start_date`: The instant the state is for, independent of the run's. Required.
"""
Base.@kwdef mutable struct ParentRunInitialStateConfig <: AbstractInitialStateConfig
    data_root::String
    output_directory::String
    output_file::String = "initial_state.nc"
    snapshot_files::Vector{String}
    margin::Float64 = 0.02
    parameters::Vector{String}
    start_date::DateTime
end

initial_state_filename(config::ParentRunInitialStateConfig, date) =
    "parent_run_$(Dates.format(date, dateformat"yyyymmddTHHMM")).nc"

initial_state_variable_names(config::ParentRunInitialStateConfig) =
    Dict(name => name for name in PARENT_RUN_STATE_VARIABLES)

initial_state_source_grid(config::ParentRunInitialStateConfig, filepath) = parent_source_grid(filepath)

function initial_state_record(config::ParentRunInitialStateConfig, date)
    filepath = joinpath(initial_state_directory(config), initial_state_filename(config, date))
    isfile(filepath) || error(
        "No parent-run initial state for $date at $filepath. " *
        "Run `julia --project -m FjordSim download_initial_state` for this setup first.",
    )
    return NCDataset(filepath) do ds
        SourceRecord(DateTime(first(ds["time"][:])), filepath, 1)
    end
end

"""
    fetch_initial_state(target_grid, config::ParentRunInitialStateConfig, date)

Extract the parent's snapshot record at `date` over `target_grid`'s box widened by `margin` into
`initial_state_directory(config)`. A record already extracted is skipped.
"""
function fetch_initial_state(target_grid, config::ParentRunInitialStateConfig, date)
    output_path = joinpath(initial_state_directory(config), initial_state_filename(config, date))
    if isfile(output_path)
        @info "Skipping $date (already extracted)"
        return output_path
    end

    filepaths = [joinpath(config.data_root, file) for file in config.snapshot_files]
    filepath, index = snapshot_record(filepaths, date)
    longitude = (x_domain(target_grid)[1] - config.margin, x_domain(target_grid)[2] + config.margin)
    latitude = (y_domain(target_grid)[1] - config.margin, y_domain(target_grid)[2] + config.margin)
    @info "Extracting the parent run's state at $date from $(basename(filepath)), record $index"

    NCDataset(filepath) do ds
        is, js, λ, φ = snapshot_box(ds, longitude, latitude)
        instant = results_start_date(ds) + Millisecond(round(Int, 1000 * ds["time"][index]))
        variables = [name => snapshot_profiles(ds, name, is, js, index) for name in config.parameters]
        write_source_file(output_path, λ, φ, snapshot_depths(ds), [instant],
            [name => reshape(values, size(values)..., 1) for (name, values) in variables])
    end

    @info "Initial-state extract saved to $output_path"
    return output_path
end
