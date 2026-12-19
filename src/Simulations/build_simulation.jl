# `build_simulation`: the stages that turn a setup into a `Simulation`.

"""
    setup_record_path(run)

Where a run's setup is saved: `setup_<run tag>.txt` under `results_root`, beside the snapshots and
the log that carry the same tag.
"""
setup_record_path(run::AbstractRunConfig) = joinpath(results_root(run), "setup_$(run_tag(run)).txt")

"""
    build_simulation(config)

Assemble the simulation a setup describes, with its writers, callbacks and time stepping attached,
and return it without running it.

Split from `run_simulation` so a run can be inspected or stepped by hand:

```julia
simulation = build_simulation(fjord_config("path/to/setup.jl"))
run!(simulation)
```

Only picks out the run config and hands it, with the setup, to `assemble_simulation`. Returns
`nothing` for a setup naming no run config.
"""
build_simulation(config::AbstractFjordConfig) = assemble_simulation(run_config(config), config)

"""
    assemble_simulation(run, config)

`build_simulation`'s work, in stages, each its own function: check the prerequisites
(`validate_model_inputs`), build the grid, gather everything the model is built from
(`model_inputs`), check the fields the outputs need (`validate_required_fields`), save the setup
beside the results (`write_setup_record`), build the model (`coupled_model`, on the model config),
wrap it in a `Simulation`, and attach the outputs. The run config `run` is read only through its
accessors, and the rest of the setup through its own.

Every input comes from the setup's own prepared files, and a missing one is reported naming the step
that writes it, rather than as a read error from deep inside NetCDF. Note that `pickup` supersedes the
initial conditions: the checkpoint restores the state that `set!` had just written.
"""
assemble_simulation(::Nothing, config) = nothing

function assemble_simulation(run::AbstractRunConfig, config)
    bathymetry_file = resolve_bathymetry_file(bathymetry_config(config))

    loops(run) >= 1 || throw(ArgumentError("loops must be at least 1, got $(loops(run))"))
    validate_writers(run)
    validate_callbacks(run)
    # The loop `run_simulation` will start at. Found before anything is built, because a results
    # directory holding another run's checkpoints is refused here.
    start_loop = resume_loop(run)
    validate_model_inputs(config, run)

    grid = simulation_grid(
        grid_config(config), bathymetry_file, run_architecture(run);
        open_edges = open_edges(boundary_data_config(config)),
    )

    # The one place a results directory is created. `coupled_model` is about assembling a model, and
    # `NetCDFWriter` only creates the `dir` keyword it is not given.
    mkpath(results_root(run))

    inputs = model_inputs(config, grid, run)
    validate_required_fields(run, model_field_names(model_config(config), grid; inputs...))
    write_setup_record(setup_record_path(run), config)
    model = coupled_model(model_config(config), grid; inputs...)
    simulation = Simulation(model; Δt = initial_time_step(time_stepping(run)), stop_time = run_duration(run))

    attach_callbacks!(simulation, run)

    # For `start_loop`, not unconditionally the first: a resumed run has to write into the loop it
    # left off in, and to checkpoint under that loop's prefix.
    attach_writers!(simulation, run, start_loop)

    @info "Run $(run_tag(run)): output to $(join(loop_output_paths(run, start_loop), ", "))"

    attach_time_stepping!(simulation, time_stepping(run))

    return simulation
end

"""
    model_inputs(config, grid, run)

Everything `coupled_model` is built from besides its own config, as the `NamedTuple` of keywords it
receives: each read from one component of the setup, through that component's own hook.

The rivers are forcing terms of their own, added to the file forcing by `combine_forcing`: a
free-surface source `η` and a top-cell source on each tracer the river file carries. The boundary
conditions are built from the file forcing alone. Every time axis is zeroed at the run's
`start_date`, so the components stay in phase: each prepared file has its own first record, and left
to itself each reader would zero there. The initial conditions go through
`resolve_initial_conditions`, so what `coupled_model` receives is always a plain `NamedTuple`.

Dispatched on the whole setup because this is where its components meet. A setup type carrying an
input of a new kind overloads it and merges its own keyword into the default's; the model config it
pairs with takes that keyword in its `coupled_model` method.
"""
function model_inputs(config::AbstractFjordConfig, grid, run)
    model = model_config(config)
    tracers = model_tracers(model)
    forcing_data = forcing_config(config)
    rivers = river_config(config)
    boundary_data = boundary_data_config(config)
    atmosphere = atmosphere_config(config)
    architecture = run_architecture(run)
    reference_date = start_date(run)

    forcing_file = resolve_forcing_file(forcing_data)
    river_file = resolve_river_file(rivers)
    forcing = simulation_forcing(forcing_data, grid, forcing_file, tracers, reference_date)
    boundaries = boundary_series(boundary_data, grid, reference_date)

    return (;
        forcing = combine_forcing(forcing, river_forcing(rivers, grid, river_file, tracers, reference_date)),
        boundary_conditions = model_boundary_conditions(
            model,
            boundary_condition_configs(config),
            grid,
            forcing,
            boundary_data,
            tracers,
            boundaries,
        ),
        initial_conditions = resolve_initial_conditions(initial_conditions(run), grid, config, tracers),
        biogeochemistry = model_biogeochemistry(biogeochemistry_config(config), grid),
        atmosphere = prescribed_atmosphere(atmosphere, architecture; reference_date),
        radiation = prescribed_radiation(atmosphere, architecture; reference_date),
        boundary_data_config = boundary_data,
        river_columns = read_river_columns(rivers),
        stop_time = run_duration(run),
        initial_time_step = initial_time_step(time_stepping(run)),
    )
end
