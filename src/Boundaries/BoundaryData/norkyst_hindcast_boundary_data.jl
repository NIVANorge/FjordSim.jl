# Norkyst-v3 hindcast adapter for the open-boundary pipeline: the same exterior state as
# `norkyst_boundary_data.jl`, from the collection that reaches back to 2012 instead of the operational
# one that starts 2017-02-20. Shares every read-side hook with it through
# `AbstractNorKystBoundaryDataConfig`; what this file states is where the files are and how the
# barotropic pair is obtained.
#
# The hindcast splits what the operational collection keeps in one file. `zdepth` carries the
# z-interpolated fields — `temperature`, `salinity`, `u_eastward`, `v_northward`, `zeta` — on 25
# levels, and `sdepth` carries the same run on its native 40 terrain-following levels. The
# barotropic pair lives only in `sdepth`, so a day's download opens one file from each. They share
# the grid exactly, so the two halves land in one subset with no regridding, and no s-level
# transform is needed because the barotropic fields are two-dimensional.
#
# The pair is `ubar_eastward`/`vbar_northward` here, already rotated to geographic axes by met.no,
# where the operational collection publishes ROMS' grid-relative `ubar`/`vbar`. So this config needs
# no `boundary_source_slab` method; the generic `blended_slab` default applies to all seven variables.

using ..NorKyst:
    NORKYST_HINDCAST_CATALOG_URL,
    NORKYST_HINDCAST_OPENDAP_URL,
    NORKYST_HINDCAST_BAROTROPIC_CATALOG_URL,
    NORKYST_HINDCAST_BAROTROPIC_OPENDAP_URL,
    NorKystSubset,
    list_hindcast_files,
    open_remote,
    subset_ranges,
    time_length,
    define_output_file,
    write_parameter_chunk!,
    write_time_dependent_coordinates!,
    decoded_attributes

# The two variables that come from the `sdepth` file rather than the `zdepth` one.
const NORKYST_HINDCAST_BAROTROPIC_VARIABLES = ("ubar_eastward", "vbar_northward")

# Source variable names and the FjordSim boundary names they become; this renames the derotated
# barotropic pair to the `ubar`/`vbar` the read side expects.
const NORKYST_HINDCAST_BOUNDARY_VARIABLE_NAMES = Dict(
    "temperature" => "T",
    "salinity" => "S",
    "u_eastward" => "u",
    "v_northward" => "v",
    "zeta" => "eta",
    "ubar_eastward" => "ubar",
    "vbar_northward" => "vbar",
)

"""
    NorKystHindcastBoundaryDataConfig

Configuration for downloading and subsetting hourly Norkyst-v3 hindcast data along the open lateral
boundaries. The counterpart of [`NorKystBoundaryDataConfig`](@ref) for a run window predating
2017-02-20.

Every record is kept, unlike the interior forcing's one-a-day: a daily sample would alias the tide
the Flather condition needs.

# Fields
- `data_root`: Directory holding this setup's boundary files. Required.
- `output_directory`: Name of the directory the monthly downloads are written to. Required.
- `output_file`: Name of the prepared boundary NetCDF written by `prepare_boundary_data`.
- `plot_file`: Name of the diagnostic boundary plot.
- `open_edges`: Lateral boundaries the domain is open on, each one of `:south`, `:north`, `:west` or
  `:east`. One `Symbol` or a collection; the constructor normalizes either to a `Vector{Symbol}`.
  Required, and stated only here.
- `margin`: Degrees of latitude/longitude the download reaches past the boundary row, on both sides.
  Must leave room for the source cells the bilinear interpolation reads around the row.
- `architecture`: Where `prepare_boundary_data` interpolates — `:auto`, `:cpu` or `:gpu`.
- `catalog_url`, `opendap_url`: the `zdepth` collection, which supplies all five full-field
  variables. Defaulted.
- `barotropic_catalog_url`, `barotropic_opendap_url`: the `sdepth` collection, which supplies
  `ubar_eastward` and `vbar_northward` and nothing else. Defaulted.
- `parameters`: Source variable names to extract. Required.
- `start_date`, `stop_date`: The period downloaded and prepared, independent of the run's: every
  month it touches is downloaded, its end exclusive (`coverage_months`), and the prepared axis is
  padded to its ends. Required.
"""
mutable struct NorKystHindcastBoundaryDataConfig <: AbstractNorKystBoundaryDataConfig
    data_root::String
    output_directory::String
    output_file::String
    plot_file::String
    open_edges::Vector{Symbol}
    margin::Float64
    architecture::Symbol
    catalog_url::String
    opendap_url::String
    barotropic_catalog_url::String
    barotropic_opendap_url::String
    parameters::Vector{String}
    start_date::DateTime
    stop_date::DateTime
end

# Hand-written for the same reason as `NorKystBoundaryDataConfig`'s: `open_edges` may be one
# `Symbol` or a collection.
function NorKystHindcastBoundaryDataConfig(;
    data_root,
    output_directory,
    output_file = "boundaries.nc",
    plot_file = "boundaries.png",
    open_edges,
    margin = 0.05,
    architecture = :auto,
    catalog_url = NORKYST_HINDCAST_CATALOG_URL,
    opendap_url = NORKYST_HINDCAST_OPENDAP_URL,
    barotropic_catalog_url = NORKYST_HINDCAST_BAROTROPIC_CATALOG_URL,
    barotropic_opendap_url = NORKYST_HINDCAST_BAROTROPIC_OPENDAP_URL,
    parameters,
    start_date,
    stop_date,
)
    edges = lateral_edges(open_edges)
    isempty(edges) && throw(
        ArgumentError(
            "NorKystHindcastBoundaryDataConfig names no `open_edges`. A boundary dataset exists to " *
            "supply the exterior state along at least one open edge; a closed domain names no " *
            "boundary config at all.",
        ),
    )

    return NorKystHindcastBoundaryDataConfig(
        data_root,
        output_directory,
        output_file,
        plot_file,
        edges,
        Float64(margin),
        architecture,
        catalog_url,
        opendap_url,
        barotropic_catalog_url,
        barotropic_opendap_url,
        parameters,
        start_date,
        stop_date,
    )
end

"""
    boundary_monthly_filename(config::NorKystHindcastBoundaryDataConfig, year, month)

Name of the combined monthly Norkyst-v3 boundary NetCDF written for `year` and `month`. Distinct
from the operational collection's name, so the two can share one directory.
"""
boundary_monthly_filename(config::NorKystHindcastBoundaryDataConfig, year, month) =
    "Norkyst-v3_boundary_$(year)$(lpad(month, 2, '0')).nc"

"""
    boundary_variable_names(config::NorKystHindcastBoundaryDataConfig)

The Norkyst-v3 variables this dataset can supply along a boundary and the FjordSim names they
become. This is where `ubar_eastward`/`vbar_northward` become the `ubar`/`vbar` the read side reads.
"""
boundary_variable_names(config::NorKystHindcastBoundaryDataConfig) =
    NORKYST_HINDCAST_BOUNDARY_VARIABLE_NAMES

# --- Download ---

"""
    fetch_boundary_data(target_grid, config::NorKystHindcastBoundaryDataConfig)

Download the Norkyst-v3 hindcast months the config's period touches, each combined into one NetCDF file
in `boundary_data_directory(config)` subset to the box `boundary_domain` derives from
`open_edges(config)` and `target_grid`. A month whose file already exists is skipped, so an
interrupted download resumes.
"""
function fetch_boundary_data(target_grid, config::NorKystHindcastBoundaryDataConfig)
    output_directory = boundary_data_directory(config)
    mkpath(output_directory)

    edges = open_edges(config)
    longitude, latitude = boundary_domain(edges, target_grid, config.margin)
    months = coverage_months(coverage_window(config))
    @info "Downloading Norkyst-v3 hindcast $(month_span(months)) along the " *
          "$(join(edges, ", ")) boundary to $output_directory"
    @info "  Band: longitude $longitude, latitude $latitude"

    for (year, month) in months
        process_hindcast_boundary_month(year, month, longitude, latitude, config)
    end

    @info "Finished downloading Norkyst-v3 hindcast boundary data"
    return output_directory
end

"""
    define_extra_parameters!(output, template, subset)

Define `subset.parameters` on an already-open output file from a second template.

`define_output_file` builds the file from one template, and a Norkyst-v3 day has two: the `zdepth`
file (dimensions and the five full fields) and the `sdepth` file (the barotropic pair alone). The
pair's dimensions `X`, `Y` and `time` are already defined, so only the variables are missing.
"""
function define_extra_parameters!(output, template, subset::NorKystSubset)
    for name in subset.parameters
        haskey(output, name) && continue
        variable = template[name]
        defVar(
            output,
            name,
            nonmissingtype(eltype(variable)),
            dimnames(variable);
            deflatelevel = 5,
            attrib = decoded_attributes(variable),
        )
    end

    return output
end

"""
    process_hindcast_boundary_month(year, month, longitude, latitude, config)

Download one month of hourly Norkyst-v3 into a single NetCDF, subset to the boundary band.

Two source collections per day: the output file is defined from the `zdepth` template and extended
with the `sdepth` variables, each day's records are written from whichever file holds them, and the
`sdepth` files are opened one at a time to limit open handles.
"""
function process_hindcast_boundary_month(
    year,
    month,
    longitude,
    latitude,
    config::NorKystHindcastBoundaryDataConfig,
)
    year_month = "$(year)-$(lpad(month, 2, '0'))"
    output_path =
        joinpath(boundary_data_directory(config), boundary_monthly_filename(config, year, month))

    if isfile(output_path)
        @info "Skipping $year_month (already exists)"
        return output_path
    end

    files = list_hindcast_files(config.catalog_url, year, month)
    if isempty(files)
        @info "  No Norkyst-v3 files found for $year_month, skipping."
        return nothing
    end

    month_directory = join((string(year), lpad(month, 2, '0')), "/")
    barotropic_names =
        [name for name in config.parameters if name in NORKYST_HINDCAST_BAROTROPIC_VARIABLES]
    full_names = [name for name in config.parameters if name ∉ NORKYST_HINDCAST_BAROTROPIC_VARIABLES]

    @info "Processing $year_month ($(length(files)) daily files)..."

    datasets = NCDataset[]
    try
        for file in files
            push!(datasets, open_remote(join((config.opendap_url, month_directory, file), "/")))
        end

        full_subset = subset_ranges(first(datasets), longitude, latitude, full_names)
        total_time = sum(time_length, datasets)
        @info "  Subset $(join(("$dimension=$(length(range))" for (dimension, range) in sort(collect(full_subset.ranges))), ", ")), $total_time records"

        @info "  Writing output to: $output_path"
        # Written under a temporary name and renamed once complete, so a month interrupted
        # mid-write is redone on the next run rather than skipped as already present.
        temporary_path = output_path * ".tmp"
        output = define_output_file(temporary_path, first(datasets), full_subset, total_time)
        try
            barotropic_subset = NorKystSubset(
                full_subset.ranges,
                full_subset.mask,
                full_subset.spatial_dimensions,
                barotropic_names,
            )

            # Define the barotropic pair before any data is written: defining a variable afterwards
            # only works for NetCDF-4.
            if !isempty(barotropic_names)
                url = join((config.barotropic_opendap_url, month_directory, first(files)), "/")
                open_remote(url) do barotropic
                    define_extra_parameters!(output, barotropic, barotropic_subset)
                end
            end

            time_start = 1
            for (file, ds) in zip(files, datasets)
                write_time_dependent_coordinates!(output, ds, full_subset, time_start)
                for name in full_names
                    write_parameter_chunk!(output, ds, name, full_subset, time_start)
                end

                if !isempty(barotropic_names)
                    url = join((config.barotropic_opendap_url, month_directory, file), "/")
                    open_remote(url) do barotropic
                        time_length(barotropic) == time_length(ds) || error(
                            "Norkyst-v3 sdepth file $url has $(time_length(barotropic)) records " *
                            "against the matching zdepth file's $(time_length(ds)). The two " *
                            "collections are written from one run and are expected to agree.",
                        )

                        for name in barotropic_names
                            write_parameter_chunk!(
                                output,
                                barotropic,
                                name,
                                barotropic_subset,
                                time_start,
                            )
                        end
                    end
                end

                time_start += time_length(ds)
            end
        finally
            close(output)
        end
        mv(temporary_path, output_path; force = true)
    finally
        foreach(close, datasets)
    end

    @info "Finished $year_month"
    return output_path
end
