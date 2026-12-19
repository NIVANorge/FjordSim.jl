# `run_simulation`: the loops over the run's period.

"""
    run_simulation(config)

Build the simulation a setup describes and run its window `loops` times.

The last step of the pipeline: it needs `prepare_bathymetry`, and each of `prepare_forcing`,
`add_rivers`, `prepare_boundary_data` and `prepare_atmosphere` whose config the setup names. Builds
with `build_simulation` and hands the result, with the run config, to `run_loops`. A different way of
running — an ensemble, a nested run — is a setup type of its own with its own method of this.

Returns `nothing` for a setup naming no run config, which is how `FjordSim.CLI.main`
reports a step a setup opts out of; otherwise `(; simulation, output_files)`.
"""
run_simulation(config::AbstractFjordConfig) = run_loops(build_simulation(config), run_config(config))

"""
    run_loops(simulation, run)

`run_simulation`'s work: run the built `simulation`'s window `loops(run)` times.

Each repetition replays `[start_date, stop_date]` with the ocean state carried over, so
`loops > 1` is a spin-up: one forcing year run again and again until the deep basins stop drifting.
`restart_loop!` does the carrying over — the clock goes back to zero, the state does not — and each
repetition writes its own file, so the loops can be compared rather than overwriting one another.

The clock is reset rather than left to run on for `loops * run_duration` because that keeps the run
inside `[t¹, tᴺ]` of every prepared file. Both readers use `Cyclical()` time indexing, and a
monotonic clock would lean on its wrap-around, whose period is inferred from the file's own axis and
so stops matching the loop the moment a file is padded to a different window.
"""
run_loops(::Nothing, ::Nothing) = nothing

function run_loops(simulation, run::AbstractRunConfig)
    # Asked again rather than threaded out of `build_simulation`, whose contract is the bare
    # `Simulation`: it is a directory scan, and both have to agree on the answer anyway. The one
    # visible cost is that a `pickup` with no checkpoints warns twice.
    start_loop = resume_loop(run)
    output_files = String[]

    for loop = start_loop:loops(run)
        loop > start_loop && restart_loop!(simulation, run, loop)

        loop_files = loop_output_paths(run, loop)
        append!(output_files, loop_files)
        @info "Loop $loop of $(loops(run)): output to $(join(loop_files, ", "))"

        # `pickup` applies to the loop we resume into and to no other: the loops after it start from
        # a reset clock, and picking up there would send them back to the checkpoint every time.
        run!(
            simulation;
            pickup = pickup(run) && loop == start_loop,
            checkpoint_at_end = checkpoints(run),
        )

        @info "Loop $loop reached $(prettytime(simulation.model.clock.time)) of model time"
    end

    # A setup may legitimately name no writer at all, in which case there is nothing to report.
    isempty(output_files) || @info "Output saved to $(join(output_files, ", "))"

    return (; simulation, output_files)
end

"""
    restart_loop!(simulation, config, loop)

Send `simulation` back to the start of its window for repetition `loop`, keeping the ocean state.

`NumericalEarth`'s `reset_clock!` sends every clock in the coupled model back to zero — the coupled
model's own and each component's — and refills the atmosphere. Nothing else is reset: the ocean's
velocities, tracers, closure fields and free surface carry over. `stop_time` is untouched, and so is
`simulation.Δt`, so the time-step wizard keeps the step it converged on instead of re-ramping.

Two things then have to be prodded by hand, and both are silent if they are not.

The prescribed radiation holds its `FieldTimeSeries` window, and rewinding a clock does not refill
it. `time_step!(::EarthSystemModel)` assembles surface fluxes in `maybe_prepare_first_time_step!`
*before* it steps the components, so without this the first step of each loop would be forced by the
end of the previous one.

And the ocean is a `Simulation` of its own, which `run!` never touches: `run!` clears `initialized`
on the coupled simulation only, so `time_step!(ocean_sim)` would skip `initialize!` and the fresh
snapshot writer would never have its schedule initialized or its `t = 0` record written.

`clock.last_Δt` comes back as `Inf`, which makes the first step of each loop a forward Euler step.
That is both harmless and right: `G⁻` refers to a step taken under forcing a year away.
"""
function restart_loop!(simulation, config::AbstractRunConfig, loop)
    model = simulation.model

    Oceananigans.Simulations.reset_clock!(model)
    update_state!(model.radiation)

    model.ocean.initialized = false

    return attach_writers!(simulation, config, loop)
end
