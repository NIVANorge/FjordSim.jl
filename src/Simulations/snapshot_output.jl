# Attaching the writers of whole fields: snapshots in 3D, at the surface and of the sea ice.

"""
    snapshot_outputs(writer, model)

The fields `writer.variables` names, as the `NamedTuple` an output writer consumes. `model` is the
ocean model, or the sea-ice model for a `SeaIceSnapshotWriter`.

Resolved through `Oceananigans.fields`, the model's own flattened view of its velocities, free
surface, tracers and auxiliary fields, so no variable is enumerated here.

A name the model does not have is an **error**, unlike `state_variables`, which intersects and moves
on: that function serves files whose variable sets legitimately differ and which no config named,
while here the setup wrote the name down.
"""
function snapshot_outputs(
    writer::Union{
        SnapshotWriter,
        FieldSnapshotWriter,
        SurfaceSnapshotWriter,
        SeaIceSnapshotWriter,
        StationWriter,
        FieldStationWriter,
        SectionWriter,
    },
    model,
)
    available = fields(model)
    unknown = filter(name -> !haskey(available, name), writer.variables)

    isempty(unknown) || throw(
        ArgumentError(
            "Snapshot writer :$(writer.name) names $(join(unknown, ", ")), which the " *
            "$(nameof(typeof(model))) does not have. Available: $(join(keys(available), ", ")).",
        ),
    )

    return NamedTuple(name => available[name] for name in writer.variables)
end

"""
    attach_writer!(simulation, writer::SnapshotWriter, config, loop)

Attach a NetCDF snapshot writer to the *ocean* sub-simulation, under `writer.name`.

A *fresh* writer each loop rather than a renamed one, because a `TimeInterval` accumulates its
actuation count: reused after a clock reset it would believe it was thousands of records ahead and
never fire again. The old one is closed first — it holds an open `NCDataset`, so replacing it
silently would leak a handle and an unflushed tail per loop.

The file records `start_date` as a global attribute so `FromResults(path, date)` can later turn a
date into a record — and, since the name carries the launch instant rather than the simulated one,
it is also the only place the window a file covers is written down. See
`RESULTS_START_DATE_ATTRIBUTE`.

The `mkpath` is load-bearing: `NetCDFWriter` creates only its `dir` keyword, which is left at the
default while the whole path goes in as `filename`, so nothing else would create the directory an
absolute `output_file` points into.
"""
function attach_writer!(simulation, writer::SnapshotWriter, config::AbstractRunConfig, loop)
    ocean_sim = simulation.model.ocean

    haskey(ocean_sim.output_writers, writer.name) &&
        close(pop!(ocean_sim.output_writers, writer.name))

    filepath = loop_output_path(writer, config, loop)
    mkpath(dirname(filepath))

    ocean_sim.output_writers[writer.name] = NetCDFWriter(
        ocean_sim.model,
        snapshot_outputs(writer, ocean_sim.model);
        filename = filepath,
        schedule = TimeInterval(writer.interval),
        file_splitting = SpecifiedTimes(writer.split_times),
        overwrite_files = writer.overwrite_existing,
        global_attributes = Dict(RESULTS_START_DATE_ATTRIBUTE => string(start_date(config))),
    )

    return simulation
end

"""
    attach_writer!(simulation, writer::FieldSnapshotWriter, config, loop)

Attach a `JLD2Writer` to the *ocean* simulation, beside the NetCDF snapshots.

Same as the `SnapshotWriter` method apart from the writer it builds. `with_halos = false` so a
stored array is the interior alone.
"""
function attach_writer!(
    simulation,
    writer::FieldSnapshotWriter,
    config::AbstractRunConfig,
    loop,
)
    ocean_sim = simulation.model.ocean

    haskey(ocean_sim.output_writers, writer.name) &&
        close(pop!(ocean_sim.output_writers, writer.name))

    filepath = loop_output_path(writer, config, loop)
    mkpath(dirname(filepath))

    ocean_sim.output_writers[writer.name] = JLD2Writer(
        ocean_sim.model,
        snapshot_outputs(writer, ocean_sim.model);
        filename = filepath,
        schedule = TimeInterval(writer.interval),
        overwrite_files = writer.overwrite_existing,
        with_halos = false,
    )

    return simulation
end

# A view of level `k` shares the model's memory. A field one level deep — `η`, which
# `SplitExplicitFreeSurface` keeps on the top face alone — is already its own surface.
one_level(field, k) = size(field, 3) == 1 ? field : view(field, :, :, k)

"""
    level_containing(grid, depth)

The index of the level whose faces enclose `depth` (m, positive down); the top level for 0.
"""
function level_containing(grid, depth)
    faces = Array(znodes(grid, Face()))
    -depth >= first(faces) || throw(
        ArgumentError("Depth $depth m is below the grid's deepest face, $(-first(faces)) m."),
    )
    return min(searchsortedlast(faces, -depth), length(faces) - 1)
end

"""
    attach_writer!(simulation, writer::SeaIceSnapshotWriter, config, loop)

`FieldSnapshotWriter`'s attach, on the sea-ice simulation, which the coupled model steps and so
runs the writer, splitting the file at `writer.split_times`.
"""
function attach_writer!(
    simulation,
    writer::SeaIceSnapshotWriter,
    config::AbstractRunConfig,
    loop,
)
    sea_ice = sea_ice_simulation_of(simulation.model.sea_ice, writer)

    haskey(sea_ice.output_writers, writer.name) &&
        close(pop!(sea_ice.output_writers, writer.name))

    filepath = loop_output_path(writer, config, loop)
    mkpath(dirname(filepath))

    sea_ice.output_writers[writer.name] = JLD2Writer(
        sea_ice.model,
        snapshot_outputs(writer, sea_ice.model);
        filename = filepath,
        schedule = TimeInterval(writer.interval),
        file_splitting = SpecifiedTimes(writer.split_times),
        overwrite_files = writer.overwrite_existing,
        with_halos = false,
    )

    return simulation
end

sea_ice_simulation_of(sea_ice::Simulation, writer) = sea_ice
sea_ice_simulation_of(sea_ice, writer) = throw(
    ArgumentError(
        "Sea-ice snapshot writer :$(writer.name) needs a sea-ice component that is a simulation, " *
        "such as `SlabSeaIce`'s, not a $(nameof(typeof(sea_ice))).",
    ),
)

"""
    attach_writer!(simulation, writer::SurfaceSnapshotWriter, config, loop)

`FieldSnapshotWriter`'s attach, writing each output's level at `writer.depth` and splitting the file
at `writer.split_times`. A fresh splitting schedule each loop, since the clock restarts at zero.
"""
function attach_writer!(
    simulation,
    writer::SurfaceSnapshotWriter,
    config::AbstractRunConfig,
    loop,
)
    ocean_sim = simulation.model.ocean

    haskey(ocean_sim.output_writers, writer.name) &&
        close(pop!(ocean_sim.output_writers, writer.name))

    filepath = loop_output_path(writer, config, loop)
    mkpath(dirname(filepath))

    k = level_containing(ocean_sim.model.grid, writer.depth)
    ocean_sim.output_writers[writer.name] = JLD2Writer(
        ocean_sim.model,
        map(field -> one_level(field, k), snapshot_outputs(writer, ocean_sim.model));
        filename = filepath,
        schedule = TimeInterval(writer.interval),
        file_splitting = SpecifiedTimes(writer.split_times),
        overwrite_files = writer.overwrite_existing,
        with_halos = false,
    )

    return simulation
end
