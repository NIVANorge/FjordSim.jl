# Attaching the writers at stations: one file per station, or one file per section.

# One station snapped to the grid: where it asked to be, where it landed, how far that moved it
# and how deep the model is there. Concretely typed, like every other record in this module.
const PlacedStation = @NamedTuple{
    station::Station,
    i::Int,
    j::Int,
    offset::Float64,
    water_depth::Float64,
    level_depth::Float64,
}

"""
    station_cells(writer, grid)

Snap each of `writer.stations` to a wet surface cell of `grid`, as a vector of
`(station, i, j, offset, water_depth, level_depth)`. Stations with no water within
`writer.search_radius` cells are dropped with a warning.

The two depths differ under `PartialCellBottom`: `water_depth` is the model's own `-h` at the
column, while `level_depth` is the bottom face of its deepest wet level — the full-cell depth that
level would have, which is deeper than `h` whenever that cell is a partial one. The first is what
to compare with a sounding; the second says which levels of the written profile are water.

`column_wet_levels` is what decides what "wet" means, which is the same `water_mask` that
`prepare_forcing` writes the forcing file against and that `river_cells` places river mouths with —
so a station, a river and a forcing cell all agree on where the coastline is.

Unlike a river, a station is *not* required to be coastal. A river has to enter at the shoreline or
its freshwater appears in the middle of the fjord; an ADCP mooring in the deepest part of a transect
has the opposite requirement. So the search is over water rather than over coastline, and the two
helpers stay separate for that reason rather than by accident.
"""
function station_cells(writer, grid)
    # `column_wet_levels` loops over cells on the host, which on a GPU grid is scalar indexing.
    cpu_grid = on_architecture(CPU(), grid)
    surface, levels = column_wet_levels(cpu_grid)
    bottom_height = cpu_grid.immersed_boundary.bottom_height
    longitudes = Array(λnodes(grid, Center()))
    latitudes = Array(φnodes(grid, Center()))
    depths = Array(znodes(grid, Face()))
    longitude_bounds = x_domain(grid)
    latitude_bounds = y_domain(grid)

    placed = PlacedStation[]
    for station in writer.stations
        label = "station $(station.name)"

        # Against the grid's own face bounds, not the centre nodes: a station in the outer half
        # of an edge cell is inside the domain, and comparing it to `first(longitudes)` — the
        # centre of that cell — would reject it as outside.
        if !(longitude_bounds[1] <= station.longitude <= longitude_bounds[2]) ||
           !(latitude_bounds[1] <= station.latitude <= latitude_bounds[2])
            @warn "Skipping $label: position is outside the grid" station.longitude station.latitude
            continue
        end

        i = argmin(abs.(longitudes .- station.longitude))
        j = argmin(abs.(latitudes .- station.latitude))

        nearest = nearest_water_cell(surface, i, j, writer.search_radius)
        if isnothing(nearest)
            @warn "Skipping $label: no water cell within $(writer.search_radius) cells of ($i, $j)"
            continue
        end

        wet = levels[nearest[1], nearest[2]]
        push!(
            placed,
            (
                station = station,
                i = nearest[1],
                j = nearest[2],
                offset = nearest[3],
                water_depth = -bottom_height[nearest[1], nearest[2], 1],
                level_depth = -depths[length(depths) - wet],
            ),
        )
    end

    isempty(placed) && @warn "Station writer :$(writer.name) placed none of its stations."
    return placed
end

"""
    station_outputs(writer, ocean_model)

`snapshot_outputs`, with every field that is staggered in the horizontal interpolated to the cell
centre — so `u` and `v` come out at the station's tracer point, beside `T` and `S`.

A station writes one column, `indices = (i, j, :)`, and on a C grid that column of `u` is the west
face of the cell and of `v` the south face. Next to the coast one of those faces is often closed,
and a closed face holds zero. The centre value is the mean of
the two opposite faces, so a closed one halves the velocity rather than hiding it. The vertical
location is left alone; `w` stays on its faces, as the profile depths say.
"""
station_outputs(writer, ocean_model) =
    map(centred_horizontally, snapshot_outputs(writer, ocean_model))

centred_horizontally(field) = centred_horizontally(field, location(field)...)
centred_horizontally(field, ::Type{Center}, ::Type{Center}, LZ) = field
centred_horizontally(field, LX, LY, LZ) = @at (Center, Center, LZ()) field

"""
    nearest_water_cell(mask, i, j, radius)

The water cell closest to `(i, j)`, as `(i, j, distance)`, searching rings of growing radius out to
`radius` cells. Returns `nothing` when no ring holds one.

`nearest_coastal_cell`'s counterpart for a site that wants open water rather than shoreline; ties
break the same way, by the iteration order.
"""
function nearest_water_cell(mask, i, j, radius)
    checkbounds(Bool, mask, i, j) && mask[i, j] && return (i, j, 0.0)

    for ring = 1:radius
        best = nothing

        for dj = -ring:ring, di = -ring:ring
            distance = sqrt(di^2 + dj^2)
            ring - 1//2 <= distance <= ring + 1//2 || continue
            checkbounds(Bool, mask, i + di, j + dj) || continue
            mask[i + di, j + dj] || continue
            if isnothing(best) || distance < best[3]
                best = (i + di, j + dj, distance)
            end
        end

        isnothing(best) || return best
    end

    return nothing
end

"""
    station_output_path(writer, config, loop, station)

Where one station's file goes: the writer's own run-tagged path with the station's tag appended to
the stem, so `moorings.nc` becomes `moorings_<run tag>_Km1.nc`.
"""
function station_output_path(writer, config::AbstractRunConfig, loop, station::Station)
    base = loop_output_path(writer, config, loop)
    directory, file = splitdir(base)
    stem, extension = splitext(file)
    return joinpath(directory, string(stem, "_", station_tag(station), extension))
end

"""
    report_station_cells(writer, placed, grid)

Log where every station actually landed: its grid indices, the model's water depth there, and how
far the snap moved it in cells and in metres.

The offset is the number a reader of the validation needs and the one no other record holds: on a
coarse grid a station in a narrow sound can be placed far from where its instrument sat, and a
disagreement that large is a property of the comparison rather than of the model.
"""
function report_station_cells(writer, placed, grid)
    isempty(placed) && return nothing

    longitudes = Array(λnodes(grid, Center()))
    latitudes = Array(φnodes(grid, Center()))

    @info "Station writer :$(writer.name) placed $(length(placed))/$(length(writer.stations)) stations"
    for site in placed
        longitude = longitudes[site.i]
        latitude = latitudes[site.j]
        metres = haversine_distance(site.station.longitude, site.station.latitude, longitude, latitude)
        @info @sprintf(
            "  %-16s (%3d, %3d)  %7.4fN %7.4fE  depth %6.1f m  moved %4.1f cells, %5.0f m",
            site.station.name, site.i, site.j, latitude, longitude, site.water_depth, site.offset,
            metres
        )
    end

    return nothing
end

"""
    attach_writer!(simulation, writer::StationWriter, config, loop)

Attach one `NetCDFWriter` per placed station to the ocean sub-simulation, each writing the whole
water column at that station's `(i, j)`.

The run's `start_date` goes in as a global attribute exactly as `SnapshotWriter` records it, since a
station file's `time` is seconds from its own run's zero and carries no calendar either. The
station's own metadata goes in beside it, so a file can be matched to observations without the
config that produced it.
"""
function attach_writer!(simulation, writer::StationWriter, config::AbstractRunConfig, loop)
    ocean_sim = simulation.model.ocean
    grid = ocean_sim.model.grid
    placed = station_cells(writer, grid)
    report_station_cells(writer, placed, grid)

    for site in placed
        key = station_writer_key(writer, site.station)
        haskey(ocean_sim.output_writers, key) && close(pop!(ocean_sim.output_writers, key))

        filepath = station_output_path(writer, config, loop, site.station)
        mkpath(dirname(filepath))

        ocean_sim.output_writers[key] = NetCDFWriter(
            ocean_sim.model,
            station_outputs(writer, ocean_sim.model);
            filename = filepath,
            schedule = TimeInterval(writer.interval),
            indices = (site.i, site.j, :),
            overwrite_files = writer.overwrite_existing,
            global_attributes = station_attributes(config, site, grid),
        )
    end

    return simulation
end

"""
    attach_writer!(simulation, writer::FieldStationWriter, config, loop)

`StationWriter`'s attach in JLD2. `JLD2Writer` takes the same `indices`, so the only differences are
the format and that Oceananigans' JLD2 layout has nowhere to put the station metadata — it is
logged by `report_station_cells` and recoverable from the filename's station tag.
"""
function attach_writer!(
    simulation,
    writer::FieldStationWriter,
    config::AbstractRunConfig,
    loop,
)
    ocean_sim = simulation.model.ocean
    grid = ocean_sim.model.grid
    placed = station_cells(writer, grid)
    report_station_cells(writer, placed, grid)

    for site in placed
        key = station_writer_key(writer, site.station)
        haskey(ocean_sim.output_writers, key) && close(pop!(ocean_sim.output_writers, key))

        filepath = station_output_path(writer, config, loop, site.station)
        mkpath(dirname(filepath))

        ocean_sim.output_writers[key] = JLD2Writer(
            ocean_sim.model,
            station_outputs(writer, ocean_sim.model);
            filename = filepath,
            schedule = TimeInterval(writer.interval),
            indices = (site.i, site.j, :),
            overwrite_files = writer.overwrite_existing,
            with_halos = false,
        )
    end

    return simulation
end

"""
    SectionOutputWriter

The Oceananigans output writer a `SectionWriter` attaches: its file, its schedule, the outputs it
samples, the placed stations' indices on the model's architecture, and one `(station, level)` buffer
per output that the gather kernel fills there before the copy to the host.
"""
struct SectionOutputWriter{S,O,I,C} <: Oceananigans.AbstractOutputWriter
    filepath::String
    schedule::S
    outputs::O
    i::I
    j::I
    columns::C
end

"""
    attach_writer!(simulation, writer::SectionWriter, config, loop)

Attach one `SectionOutputWriter` for all of `writer.stations` to the ocean sub-simulation, under
`writer.name`, after creating its file (`create_section_file`).
"""
function attach_writer!(simulation, writer::SectionWriter, config::AbstractRunConfig, loop)
    ocean_sim = simulation.model.ocean
    grid = ocean_sim.model.grid
    placed = station_cells(writer, grid)
    report_station_cells(writer, placed, grid)
    isempty(placed) && return simulation

    outputs = station_outputs(writer, ocean_sim.model)
    filepath = loop_output_path(writer, config, loop)
    mkpath(dirname(filepath))
    if writer.overwrite_existing || !isfile(filepath)
        create_section_file(filepath, outputs, placed, config, grid)
    end

    arch = architecture(grid)
    columns = map(output -> zeros(grid, length(placed), size(output, 3)), outputs)
    ocean_sim.output_writers[writer.name] = SectionOutputWriter(
        filepath,
        TimeInterval(writer.interval),
        outputs,
        on_architecture(arch, [site.i for site in placed]),
        on_architecture(arch, [site.j for site in placed]),
        columns,
    )

    return simulation
end

# Oceananigans' names for the vertical coordinate of a centre and a face, as station files use.
vertical_dimension(::Type{Center}) = "z_aac"
vertical_dimension(::Type{Face}) = "z_aaf"

"""
    create_section_file(filepath, outputs, placed, config, grid)

Create a section file: `station`, the vertical dimensions the outputs sit on and an unlimited `time`;
every output as `(station, level, time)`; and `station_attributes`' per-station metadata, with `i`
and `j`, as variables along `station`.
"""
function create_section_file(filepath, outputs, placed, config::AbstractRunConfig, grid)
    records = [station_attributes(config, site, grid) for site in placed]

    NCDataset(filepath, "c") do ds
        ds.attrib[RESULTS_START_DATE_ATTRIBUTE] = string(start_date(config))
        defDim(ds, "station", length(placed))
        defDim(ds, "time", Inf)
        defVar(ds, "time", Float64, ("time",), attrib = Dict("units" => "seconds"))
        defVar(ds, "i", [site.i for site in placed], ("station",))
        defVar(ds, "j", [site.j for site in placed], ("station",))
        for key in keys(first(records))
            key == RESULTS_START_DATE_ATTRIBUTE && continue
            defVar(ds, key, [record[key] for record in records], ("station",))
        end

        for (name, output) in pairs(outputs)
            LZ = location(output)[3]
            dimension = vertical_dimension(LZ)
            if !haskey(ds.dim, dimension)
                defVar(ds, dimension, collect(znodes(grid, LZ())), (dimension,))
            end
            defVar(ds, string(name), Float32, ("station", dimension, "time"); deflatelevel = 1)
        end
    end

    return filepath
end

@kernel function _gather_columns!(columns, output, @Const(i), @Const(j))
    n, k = @index(Global, NTuple)
    @inbounds columns[n, k] = output[i[n], j[n], k]
end

"""
    write_output!(writer::SectionOutputWriter, simulation)

Gather every output's columns at the stations into its buffer, one kernel per output, and append
them to the file as one record at the model time in seconds.
"""
function Oceananigans.write_output!(writer::SectionOutputWriter, simulation)
    model = simulation.model
    grid = model.grid

    for (output, columns) in zip(writer.outputs, writer.columns)
        launch!(architecture(grid), grid, size(columns), _gather_columns!, columns, output, writer.i, writer.j)
    end

    NCDataset(writer.filepath, "a") do ds
        record = length(ds["time"]) + 1
        ds["time"][record] = model.clock.time
        for (name, columns) in pairs(writer.columns)
            ds[string(name)][:, :, record] = on_architecture(CPU(), columns)
        end
    end

    return nothing
end

# A checkpoint keeps only the schedule, as for Oceananigans' own file writers; the buffers and the
# outputs are rebuilt on attach.
Oceananigans.prognostic_state(writer::SectionOutputWriter) = (; schedule = prognostic_state(writer.schedule))

function Oceananigans.restore_prognostic_state!(writer::SectionOutputWriter, from)
    restore_prognostic_state!(writer.schedule, from.schedule)
    return writer
end

Oceananigans.restore_prognostic_state!(::SectionOutputWriter, ::Nothing) = nothing

"""
    station_attributes(config, site, grid)

The global attributes a station NetCDF carries: the run's `start_date`, and where the station asked
to be against where it ended up — including both of `station_cells`' depths, `model_water_depth`
and `model_level_depth`.
"""
function station_attributes(config::AbstractRunConfig, site, grid)
    longitude = Array(λnodes(grid, Center()))[site.i]
    latitude = Array(φnodes(grid, Center()))[site.j]

    return Dict(
        RESULTS_START_DATE_ATTRIBUTE => string(start_date(config)),
        "station_name" => site.station.name,
        "station_longitude" => site.station.longitude,
        "station_latitude" => site.station.latitude,
        "model_longitude" => longitude,
        "model_latitude" => latitude,
        "model_water_depth" => site.water_depth,
        "model_level_depth" => site.level_depth,
        "snap_offset_cells" => site.offset,
        "snap_offset_metres" =>
            haversine_distance(site.station.longitude, site.station.latitude, longitude, latitude),
    )
end

"""
    station_writer_key(writer, station)

The `output_writers` key one station occupies: the writer's name and the station's tag.
"""
station_writer_key(writer, station::Station) =
    Symbol(writer.name, :_, station_tag(station))
