# Nested-run adapter for the open-boundary pipeline: the exterior state from another FjordSim run, its
# hourly `SectionWriter` file over a box of whole cells around this domain (`DataSources/ParentRun.jl`).
# The download step extracts the box into monthly source files on the parent's own grid; `ubar`/`vbar`
# are the depth means of the parent's centred `u`/`v` over each column's water depth (`depth_mean`).

using Dates: Month, Second
import Dates
using Oceananigans.Grids: x_domain, y_domain
using ..Regridding: depth_mean
using ..ParentRun:
    parent_source_grid,
    write_source_file,
    results_start_date,
    section_box,
    widen_box,
    box_profiles,
    box_surface,
    box_water_depth

# What the extracted files hold, under the boundary names, and the section variable each comes from.
const PARENT_RUN_PROFILE_VARIABLES = Dict("T" => "T", "S" => "S", "u" => "u", "v" => "v")
const PARENT_RUN_SURFACE_VARIABLES = Dict("eta" => "η")
const PARENT_RUN_DEPTH_MEANS = Dict("ubar" => "u", "vbar" => "v")
const PARENT_RUN_BOUNDARY_VARIABLES = ["T", "S", "u", "v", "eta", "ubar", "vbar"]

"""
    ParentRunBoundaryDataConfig

The open-boundary state from another FjordSim run, for a domain nested inside it. The parent writes
it with an hourly `SectionWriter` whose stations are every cell of a box enclosing this domain by at
least one parent cell, naming `T`, `S`, `u`, `v` and `η`; `search_radius = 0`, so a land cell is
left out rather than moved.

`download_boundary_data` extracts the months of the period from that file into
`boundary_data_directory`, on the parent's grid; `ubar`/`vbar` are written there as the depth means
of `u`/`v`. Record times are rounded to the hour, the cadence of the prepared file, since an adaptive
time step writes each record slightly late.

# Fields
- `data_root`: Directory holding this setup's boundary files. Required.
- `output_directory`: Name of the directory the extracted monthly files are written to. Required.
- `output_file`: Name of the prepared boundary NetCDF written by `prepare_boundary_data`.
- `plot_file`: Name of the diagnostic boundary plot.
- `open_edges`: Lateral boundaries the domain is open on. One `Symbol` or a collection. Required.
- `architecture`: Where `prepare_boundary_data` interpolates — `:auto`, `:cpu` or `:gpu`.
- `section_file`: The parent's section file, absolute or relative to `data_root`. Required.
- `parameters`: Which of `$(join(PARENT_RUN_BOUNDARY_VARIABLES, ", "))` to extract. Required.
- `start_date`, `stop_date`: The period extracted and prepared, independent of the run's. Required.
"""
mutable struct ParentRunBoundaryDataConfig <: AbstractBoundaryDataConfig
    data_root::String
    output_directory::String
    output_file::String
    plot_file::String
    open_edges::Vector{Symbol}
    architecture::Symbol
    section_file::String
    parameters::Vector{String}
    start_date::DateTime
    stop_date::DateTime
end

# Hand-written for the reason `NorKystBoundaryDataConfig`'s is: `open_edges` may be one `Symbol`.
function ParentRunBoundaryDataConfig(;
    data_root,
    output_directory,
    output_file = "boundaries.nc",
    plot_file = "boundaries.png",
    open_edges,
    architecture = :auto,
    section_file,
    parameters,
    start_date,
    stop_date,
)
    edges = lateral_edges(open_edges)
    isempty(edges) && throw(
        ArgumentError(
            "ParentRunBoundaryDataConfig names no `open_edges`. A closed domain names no boundary config.",
        ),
    )
    unknown = setdiff(parameters, PARENT_RUN_BOUNDARY_VARIABLES)
    isempty(unknown) || throw(
        ArgumentError(
            "ParentRunBoundaryDataConfig cannot supply $(join(unknown, ", ")); it supplies " *
            "$(join(PARENT_RUN_BOUNDARY_VARIABLES, ", ")).",
        ),
    )

    return ParentRunBoundaryDataConfig(
        data_root,
        output_directory,
        output_file,
        plot_file,
        edges,
        architecture,
        section_file,
        parameters,
        start_date,
        stop_date,
    )
end

boundary_monthly_filename(config::ParentRunBoundaryDataConfig, year, month) =
    "parent_run_boundary_$(year)$(lpad(month, 2, '0')).nc"

boundary_variable_names(config::ParentRunBoundaryDataConfig) =
    Dict(name => name for name in PARENT_RUN_BOUNDARY_VARIABLES)

boundary_source_grid(config::ParentRunBoundaryDataConfig, filepath) = parent_source_grid(filepath)

"""
    section_path(config::ParentRunBoundaryDataConfig)

`config.section_file` resolved against `config.data_root`.
"""
section_path(config::ParentRunBoundaryDataConfig) = joinpath(config.data_root, config.section_file)

"""
    boundary_time_steps(config::ParentRunBoundaryDataConfig)

Every record of every extracted monthly file of the config's period, sorted by date with duplicates
dropped. Errors, naming the step, when none has been extracted.
"""
function boundary_time_steps(config::ParentRunBoundaryDataConfig)
    directory = boundary_data_directory(config)
    months = coverage_months(coverage_window(config))
    records = SourceRecord[]
    for (year, month) in months
        filepath = joinpath(directory, boundary_monthly_filename(config, year, month))
        isfile(filepath) || continue
        NCDataset(filepath) do ds
            for (index, date) in enumerate(ds["time"][:])
                push!(records, SourceRecord(DateTime(date), filepath, index))
            end
        end
    end

    isempty(records) && error(
        "No parent-run boundary files for $(month_span(months)) in $directory. " *
        "Run `julia --project -m FjordSim download_boundary_data` for this setup first.",
    )
    sort!(records; by = record -> record.date)
    return unique(record -> record.date, records)
end

"""
    fetch_boundary_data(target_grid, config::ParentRunBoundaryDataConfig)

Extract each month the config's period touches from the parent's section file into
`boundary_data_directory(config)`. A month already extracted is skipped. The interpolation needs the
box to reach past `target_grid` by at least one parent cell: on an open side it errors if the box does
not, and on a closed side it adds land columns.
"""
function fetch_boundary_data(target_grid, config::ParentRunBoundaryDataConfig)
    directory = boundary_data_directory(config)
    months = coverage_months(coverage_window(config))
    spacing = Dates.value(Second(boundary_record_spacing(config)))
    @info "Extracting $(month_span(months)) of the parent run's boundary state from $(section_path(config))"

    NCDataset(section_path(config)) do ds
        closed = setdiff(LATERAL_EDGES, config.open_edges)
        box = widen_box(section_box(ds), closed, x_domain(target_grid), y_domain(target_grid))
        check_encloses(box, target_grid)
        start = results_start_date(ds)
        dates = [start + Second(spacing * round(Int, seconds / spacing)) for seconds in ds["time"][:]]

        for (year, month) in months
            filepath = joinpath(directory, boundary_monthly_filename(config, year, month))
            if isfile(filepath)
                @info "Skipping $year-$(lpad(month, 2, '0')) (already extracted)"
                continue
            end
            first_day = DateTime(year, month, 1)
            records = findall(date -> first_day <= date < first_day + Month(1), dates)
            if isempty(records)
                @info "  The section has no record in $year-$(lpad(month, 2, '0')), skipping."
                continue
            end
            records = unique(index -> dates[index], records)
            write_source_file(filepath, box.longitude, box.latitude, box.depths, dates[records],
                parent_run_variables(ds, box, records, config.parameters))
            @info "  Wrote $(length(records)) records to $filepath"
        end
    end

    return directory
end

"""
    parent_run_variables(ds, box, records, parameters)

`parameters` at `records` of the section `ds`, as `name => array` over `box`.
"""
function parent_run_variables(ds, box, records, parameters)
    # Read as one contiguous span, then keep the records asked for.
    span = first(records):last(records)
    keep = records .- first(records) .+ 1
    profiles(name) = box_profiles(box, coalesce.(ds[name][:, :, span][:, :, keep], NaN32))
    variables = Pair{String,Array{Float32}}[]
    for name in parameters
        values = if haskey(PARENT_RUN_PROFILE_VARIABLES, name)
            profiles(PARENT_RUN_PROFILE_VARIABLES[name])
        elseif haskey(PARENT_RUN_SURFACE_VARIABLES, name)
            box_surface(box, coalesce.(ds[PARENT_RUN_SURFACE_VARIABLES[name]][:, span][:, keep], NaN32))
        else
            depth_mean(profiles(PARENT_RUN_DEPTH_MEANS[name]), box.depths, box_water_depth(box))
        end
        push!(variables, name => values)
    end
    return variables
end

"""
    check_encloses(box, target_grid)

Error unless `box`'s cell centres reach past `target_grid`'s domain on every side.
"""
function check_encloses(box, target_grid)
    longitude, latitude = x_domain(target_grid), y_domain(target_grid)
    inside = box.longitude[1] < longitude[1] && longitude[2] < box.longitude[end] &&
             box.latitude[1] < latitude[1] && latitude[2] < box.latitude[end]
    inside || error(
        "The parent's section box (longitude $(box.longitude[1])–$(box.longitude[end]), latitude " *
        "$(box.latitude[1])–$(box.latitude[end]) at cell centres) does not enclose the domain " *
        "(longitude $longitude, latitude $latitude) by at least one parent cell.",
    )
    return nothing
end
