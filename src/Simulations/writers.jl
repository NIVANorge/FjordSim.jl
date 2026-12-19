# The writer configs, the paths of the files they name, and the hooks every writer shares. How each one
# is attached is in `snapshot_output.jl`, `station_output.jl` and `checkpoints.jl`.

"""
The global attribute a snapshot file records its `start_date` in.

The snapshot writer's own time axis is seconds from model zero, which says nothing about the
calendar instant zero stood for, so `FromResults(path, date)` needs it recorded in the file to turn a
date into a record.
"""
const RESULTS_START_DATE_ATTRIBUTE = "start_date"

"""
    results_path(writer, config)
    results_path(writer, config, loop)

Resolve `writer.output_file` against `results_root(config)`: the file that writer writes to. Results
are rooted separately from the input data, which is why this reads `results_root` rather than
`data_root`. An absolute `output_file` keeps its own directory.

`run_tag(config)` is inserted before the extension so separate runs do not overwrite each other, and
the three-argument form appends the loop index on top of it, which is how a looped run gives each
repetition its own file.

The filename is the *writer's* rather than the run config's, so a setup can name several
outputs at different intervals. A writer that names no product file has no `output_file` and gets an
error saying so, rather than a `getproperty` failure — see `AbstractWriterConfig`.
"""
results_path(writer::AbstractWriterConfig, config::AbstractRunConfig) =
    tagged_path(writer, config, run_tag(config))

results_path(writer::AbstractWriterConfig, config::AbstractRunConfig, loop::Int) =
    tagged_path(writer, config, string(run_tag(config), "_loop", lpad(loop, 2, '0')))

"""
    tagged_path(writer, config, tag)

`writer.output_file` with `_tag` inserted before its extension, resolved against `results_root`
unless it is absolute — so an absolute `output_file` still relocates just that file, and the tag
lands on the basename either way.
"""
function tagged_path(writer::AbstractWriterConfig, config::AbstractRunConfig, tag)
    hasproperty(writer, :output_file) || throw(
        ArgumentError(
            "$(typeof(writer)) names no `output_file`, so it has no `results_path`. Only a writer " *
            "whose `output_path_trait` is `NamesOutputFile` resolves to one.",
        ),
    )

    directory, file = splitdir(writer.output_file)
    stem, extension = splitext(file)
    tagged = string(stem, "_", tag, extension)
    isabspath(writer.output_file) && return joinpath(directory, tagged)
    return joinpath(results_root(config), directory, tagged)
end

"""
    SnapshotWriter(; name, output_file, variables, interval, split_times, overwrite_existing)

A NetCDF snapshot of named ocean fields, on a `TimeInterval` schedule.

# Fields
- `name`: the key it lives under in the ocean sub-simulation's `output_writers`, and what makes two
  snapshot writers distinguishable. Stated rather than derived, so a test or a post-processing step
  can name the writer it wants.
- `output_file`: resolved by `results_path`, which inserts the run tag and, for a looped run, the
  loop index.
- `variables`: the field names to write, as `Symbol`s, resolved against the model by
  `snapshot_outputs`. Anything `Oceananigans.fields` exposes — velocities, tracers, the free
  surface, auxiliaries — so a setup that adds a biogeochemical tracer writes it by naming it.
- `interval`, `overwrite_existing`: the schedule and the clobber policy.
- `split_times`: model times, in seconds, at which a new file part starts, as Oceananigans names
  them: the first part is renamed `<name>_part1.nc` at the first split and the next is
  `<name>_part2.nc`. Empty for one file.
"""
struct SnapshotWriter{V<:Tuple{Vararg{Symbol}}} <: AbstractWriterConfig
    name::Symbol
    output_file::String
    variables::V
    interval::Float64
    split_times::Vector{Float64}
    overwrite_existing::Bool
end

function SnapshotWriter(; name, output_file, variables, interval, split_times, overwrite_existing)
    interval > 0 || throw(
        ArgumentError("A snapshot writer's `interval` must be positive, got $interval."),
    )
    isempty(variables) &&
        throw(ArgumentError("Snapshot writer :$name names no `variables` to write."))

    return SnapshotWriter(
        Symbol(name),
        String(output_file),
        Tuple(Symbol(variable) for variable in variables),
        Float64(interval),
        Float64.(split_times),
        Bool(overwrite_existing),
    )
end

"""
    FieldSnapshotWriter(; name, output_file, variables, interval, overwrite_existing)

The same idea as `SnapshotWriter`, written to JLD2 instead of NetCDF.

It exists for the fields NetCDF cannot take. Oceananigans' NetCDF writer cannot emit a
`(Center, Center, Nothing)` *user output*: the free surface `η` asks for a singleton `z_aaf = [0.0]`
while the grid's own vertical coordinate already owns that name with the real faces, and the writer
raises rather than reconciling them. JLD2 serializes the array and has no dimension table to
collide with.

Use it for `η` and for anything else z-reduced; keep the 3D fields in `SnapshotWriter`, whose NetCDF
output is what every downstream reader here expects.

The file layout is Oceananigans', not FjordSim's: `timeseries/<name>/<iteration>` holds one
`Float32` array per record, `timeseries/t` the model times in seconds, and the writer stores no grid.
`with_halos = false`, so an array is exactly the interior — `(Nx, Ny, 1)` for `η`.
"""
struct FieldSnapshotWriter{V<:Tuple{Vararg{Symbol}}} <: AbstractWriterConfig
    name::Symbol
    output_file::String
    variables::V
    interval::Float64
    overwrite_existing::Bool
end

function FieldSnapshotWriter(; name, output_file, variables, interval, overwrite_existing)
    interval > 0 || throw(
        ArgumentError("A field snapshot writer's `interval` must be positive, got $interval."),
    )
    isempty(variables) &&
        throw(ArgumentError("Field snapshot writer :$name names no `variables` to write."))

    return FieldSnapshotWriter(
        Symbol(name),
        String(output_file),
        Tuple(Symbol(variable) for variable in variables),
        Float64(interval),
        Bool(overwrite_existing),
    )
end

"""
    SurfaceSnapshotWriter(; name, output_file, variables, depth, interval, split_times, overwrite_existing)

`FieldSnapshotWriter` for one level only: each 3D field of `variables` is written as the level that
contains `depth` (in m, positive down; 0 is the top level), `(Nx, Ny, 1)` or `(Nx + 1, Ny, 1)` for
`u`, and a z-reduced one such as `η` whole. Hourly fields of one level cost 1/Nz of the whole ones.

A new file part, `<name>_part<n>.jld2`, starts at each of `split_times`, in seconds of model time.
The layout is `FieldSnapshotWriter`'s.
"""
struct SurfaceSnapshotWriter{V<:Tuple{Vararg{Symbol}}} <: AbstractWriterConfig
    name::Symbol
    output_file::String
    variables::V
    depth::Float64
    interval::Float64
    split_times::Vector{Float64}
    overwrite_existing::Bool
end

function SurfaceSnapshotWriter(;
    name,
    output_file,
    variables,
    depth,
    interval,
    split_times,
    overwrite_existing,
)
    interval > 0 || throw(
        ArgumentError("A surface snapshot writer's `interval` must be positive, got $interval."),
    )
    depth >= 0 || throw(
        ArgumentError("A surface snapshot writer's `depth` is positive down, got $depth."),
    )
    isempty(variables) &&
        throw(ArgumentError("Surface snapshot writer :$name names no `variables` to write."))

    return SurfaceSnapshotWriter(
        Symbol(name),
        String(output_file),
        Tuple(Symbol(variable) for variable in variables),
        Float64(depth),
        Float64(interval),
        Float64.(split_times),
        Bool(overwrite_existing),
    )
end

"""
    SeaIceSnapshotWriter(; name, output_file, variables, interval, split_times, overwrite_existing)

`FieldSnapshotWriter` for the sea-ice component, with the same JLD2 layout: `variables` name fields
of the sea-ice model, such as ClimaSeaIce's ice thickness `h`, ice concentration `ℵ` and snow
thickness `hs`. Needs a sea-ice component that is a simulation, such as `SlabSeaIce`'s. A new file
part starts at each of `split_times`, as for `SurfaceSnapshotWriter`.
"""
struct SeaIceSnapshotWriter{V<:Tuple{Vararg{Symbol}}} <: AbstractWriterConfig
    name::Symbol
    output_file::String
    variables::V
    interval::Float64
    split_times::Vector{Float64}
    overwrite_existing::Bool
end

function SeaIceSnapshotWriter(; name, output_file, variables, interval, split_times, overwrite_existing)
    interval > 0 || throw(
        ArgumentError("A sea-ice snapshot writer's `interval` must be positive, got $interval."),
    )
    isempty(variables) &&
        throw(ArgumentError("Sea-ice snapshot writer :$name names no `variables` to write."))

    return SeaIceSnapshotWriter(
        Symbol(name),
        String(output_file),
        Tuple(Symbol(variable) for variable in variables),
        Float64(interval),
        Float64.(split_times),
        Bool(overwrite_existing),
    )
end

"""
    StationWriter(; name, output_file, variables, stations, interval, overwrite_existing, search_radius)

A NetCDF time series of whole water-column profiles at named positions, on a `TimeInterval`
schedule. One file per station.

The counterpart of `SnapshotWriter` for validation rather than for maps. A snapshot of the full
domain costs `Nx * Ny * Nz` per record, so the cadence a model-observation comparison needs — hourly
for a current meter, ten-minutely for a tide gauge — is unaffordable over a long window, while the
same cadence at a dozen points is cheap.

One `NetCDFWriter` per station rather than one for all of them, because Oceananigans takes a single
`indices` per file and a station is `indices = (i, j, :)`. So this writer occupies one
`output_writers` key per station — `writer_keys` reports them all, which is what keeps
`validate_writers` able to catch a collision.

# Fields
- `name`: the stem of the `output_writers` keys, each suffixed with the station's `station_tag`.
- `output_file`: resolved by `results_path` and then suffixed per station, so one writer named
  `moorings.nc` writes `moorings_<tag>_Km1.nc`, `moorings_<tag>_Kn2.nc` and so on.
- `variables`: field names as `Symbol`s, resolved against the model by `snapshot_outputs` exactly as
  a `SnapshotWriter`'s are.
- `stations`: the positions to write at.
- `interval`, `overwrite_existing`: the schedule and the clobber policy.
- `search_radius`: how many cells out to look for water when a station's own cell is dry. Stations
  sit at the coast, so on a coarse grid some land on the wrong side of the model coastline. A
  station with no water in reach is dropped with a warning rather than failing the run.
"""
struct StationWriter{V<:Tuple{Vararg{Symbol}}} <: AbstractWriterConfig
    name::Symbol
    output_file::String
    variables::V
    stations::Vector{Station}
    interval::Float64
    overwrite_existing::Bool
    search_radius::Int
end

function StationWriter(;
    name,
    output_file,
    variables,
    stations,
    interval,
    overwrite_existing,
    search_radius,
)
    return StationWriter(
        validate_station_writer(name, output_file, variables, stations, interval, search_radius)...,
        Bool(overwrite_existing),
        Int(search_radius),
    )
end

"""
    FieldStationWriter(; name, output_file, variables, stations, interval, overwrite_existing, search_radius)

The same idea as `StationWriter`, written to JLD2 instead of NetCDF.

It exists for the same reason `FieldSnapshotWriter` does: Oceananigans' NetCDF writer cannot emit a
`(Center, Center, Nothing)` user output at all, so the free surface `η` — the one field a tide gauge
comparison is *about* — has to go somewhere else. The split is by what a format can hold, not by
subject.
"""
struct FieldStationWriter{V<:Tuple{Vararg{Symbol}}} <: AbstractWriterConfig
    name::Symbol
    output_file::String
    variables::V
    stations::Vector{Station}
    interval::Float64
    overwrite_existing::Bool
    search_radius::Int
end

function FieldStationWriter(;
    name,
    output_file,
    variables,
    stations,
    interval,
    overwrite_existing,
    search_radius,
)
    return FieldStationWriter(
        validate_station_writer(name, output_file, variables, stations, interval, search_radius)...,
        Bool(overwrite_existing),
        Int(search_radius),
    )
end

"""
    SectionWriter(; name, output_file, variables, stations, interval, overwrite_existing, search_radius)

`StationWriter`'s whole-column profiles, all stations in one NetCDF file with a `station`
dimension. For many stations, such as a section along a fjord.

A `StationWriter` costs per station: Oceananigans compiles a kernel for each window it computes
into, because `KernelParameters` carries the window's offset in its type, so every station compiles
its own centred-velocity, grid-metric and immersed-boundary kernels. Here the station indices are
data, so one gather kernel per variable serves every station.

Stations are placed (`station_cells`) and `u`, `v` centred (`station_outputs`) exactly as by a
`StationWriter`. The file holds each variable as `(station, level, time)`, the per-station metadata a
station file carries as global attributes (`station_attributes`) as variables along `station`, plus
the grid indices `i` and `j`, and the run's `start_date` as a global attribute. Levels below
`model_level_depth` are inside the bottom.

`validate_simulation` reads `StationWriter` files, so stations to score against observations go
there. The fields are `StationWriter`'s.
"""
struct SectionWriter{V<:Tuple{Vararg{Symbol}}} <: AbstractWriterConfig
    name::Symbol
    output_file::String
    variables::V
    stations::Vector{Station}
    interval::Float64
    overwrite_existing::Bool
    search_radius::Int
end

function SectionWriter(;
    name,
    output_file,
    variables,
    stations,
    interval,
    overwrite_existing,
    search_radius,
)
    return SectionWriter(
        validate_station_writer(name, output_file, variables, stations, interval, search_radius)...,
        Bool(overwrite_existing),
        Int(search_radius),
    )
end

"""
    validate_station_writer(name, output_file, variables, stations, interval, search_radius)

The five fields both station writers share, checked and converted. Returns them in field order, so
each constructor splats this and appends its own remaining two.

Duplicate station tags are rejected here rather than at attach time: two stations whose names
reduce to one tag would write to one file and occupy one `output_writers` key, and the second would
silently replace the first.
"""
function validate_station_writer(name, output_file, variables, stations, interval, search_radius)
    interval > 0 ||
        throw(ArgumentError("A station writer's `interval` must be positive, got $interval."))
    isempty(variables) &&
        throw(ArgumentError("Station writer :$name names no `variables` to write."))
    isempty(stations) &&
        throw(ArgumentError("Station writer :$name names no `stations` to write at."))
    search_radius >= 0 || throw(
        ArgumentError("A station writer's `search_radius` must not be negative, got $search_radius."),
    )

    sites = collect(Station, stations)
    tags = map(station_tag, sites)
    allunique(tags) || throw(
        ArgumentError(
            "Station writer :$name has stations whose names reduce to the same tag: " *
            "$(join(sort(tags), ", ")). Two stations under one tag write to one file.",
        ),
    )

    return (
        Symbol(name),
        String(output_file),
        Tuple(Symbol(variable) for variable in variables),
        sites,
        Float64(interval),
    )
end

"""
    loop_output_path(writer, config, loop)

One writer's file for one repetition: the plain run-tagged name for a setup that runs its window
once, and the loop-indexed one when it repeats. A single run therefore keeps the shorter name
rather than gaining a `_loop01` nobody asked for.
"""
loop_output_path(writer::AbstractWriterConfig, config::AbstractRunConfig, loop) =
    loops(config) == 1 ? results_path(writer, config) : results_path(writer, config, loop)

"""
    station_output(writer)

Whether a writer records one series per station that `validate_simulation` scores: files named by
`station_tag` beside its `output_file`, holding its `variables` at its `stations`. `false` for a
writer that does not say otherwise.
"""
station_output(::AbstractWriterConfig) = false
station_output(::StationWriter) = true
station_output(::FieldStationWriter) = true

"""
    OutputPathTrait

Whether a writer names a file the run should report — `NamesOutputFile()` or
`NamesNoOutputFile()`, defaulting to the latter.

Not simply the negation of `CheckpointTrait`: a checkpointer does write files, but they are
scratch rather than product — they carry no run tag, `cleanup` prunes them, and a `pickup` finds
them by scanning rather than by being told a path. A writer could reasonably be both or neither.
"""
abstract type OutputPathTrait end
struct NamesOutputFile <: OutputPathTrait end
struct NamesNoOutputFile <: OutputPathTrait end

output_path_trait(::AbstractWriterConfig) = NamesNoOutputFile()
output_path_trait(::SnapshotWriter) = NamesOutputFile()
output_path_trait(::FieldSnapshotWriter) = NamesOutputFile()
output_path_trait(::SurfaceSnapshotWriter) = NamesOutputFile()
output_path_trait(::SeaIceSnapshotWriter) = NamesOutputFile()
output_path_trait(::StationWriter) = NamesOutputFile()
output_path_trait(::FieldStationWriter) = NamesOutputFile()
output_path_trait(::SectionWriter) = NamesOutputFile()

"""
    reported_paths(writer, config, loop)

The files `writer` writes for repetition `loop` that `run_simulation` should report, as a tuple —
empty for a writer that names none, so flattening over the whole tuple is total.
"""
reported_paths(writer::AbstractWriterConfig, config::AbstractRunConfig, loop) =
    reported_paths(output_path_trait(writer), writer, config, loop)

reported_paths(::NamesOutputFile, writer, config, loop) =
    (loop_output_path(writer, config, loop),)

reported_paths(::NamesNoOutputFile, writer, config, loop) = ()

"""
    loop_output_paths(config, loop)

Every product file one repetition writes.
"""
loop_output_paths(config::AbstractRunConfig, loop) = String[
    path for writer in writers(config) for path in reported_paths(writer, config, loop)
]

"""
    writer_keys(writer)

The `output_writers` keys a writer occupies, as a tuple. Used to reject a setup naming two writers
that would silently replace one another in the same dictionary.
"""
writer_keys(writer::AbstractWriterConfig) = writer_keys(output_path_trait(writer), writer)
writer_keys(::NamesOutputFile, writer) = (writer.name,)
writer_keys(::NamesNoOutputFile, ::AbstractWriterConfig) = ()

# One key per station rather than one per writer, so `validate_writers` still catches two writers
# that would replace each other — a station writer occupies as many slots as it places stations.
writer_keys(writer::Union{StationWriter,FieldStationWriter}) =
    Tuple(station_writer_key(writer, station) for station in writer.stations)

"""
    attach_writers!(simulation, config, loop)

Point every writer the config names at `loop`'s own files.

Called once by `build_simulation` and again by `restart_loop!` for each subsequent repetition. What
each writer does with that is `attach_writer!`'s business — including which simulation it attaches
to, which is not the same for all of them.
"""
function attach_writers!(simulation, config::AbstractRunConfig, loop)
    for writer in writers(config)
        attach_writer!(simulation, writer, config, loop)
    end

    return simulation
end

"""
    validate_writers(config)

Reject a writers tuple the simulation cannot honour, before anything is read or allocated.

Two failure modes, both silent otherwise. More than one checkpointing writer: `run!(…; pickup)`
requires exactly one to resume from, and `checkpoint_at_end` with several writes its file behind a
`@warn`. And two writers under the same key: the second simply replaces the first in the
`output_writers` dictionary, so one of the files the setup asked for is never written.
"""
function validate_writers(config::AbstractRunConfig)
    checkpointing = count(checkpoints, writers(config))
    checkpointing <= 1 || throw(
        ArgumentError(
            "A simulation may name at most one checkpointing writer, got $checkpointing. " *
            "`run!` cannot tell which of several to resume from.",
        ),
    )

    # Not named `keys`: a local of that name shadows `Base.keys` for the rest of the body.
    names = [name for writer in writers(config) for name in writer_keys(writer)]
    allunique(names) || throw(
        ArgumentError(
            "Writer names must be unique, got $(join(names, ", ")). Two writers under one name " *
            "replace each other and only the last one writes.",
        ),
    )

    return nothing
end
