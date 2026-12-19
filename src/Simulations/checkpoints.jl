# The checkpoint writer, and finding the loop a run resumes from.

"""
    CheckpointWriter(; interval, cleanup)

A JLD2 checkpoint of the coupled model's prognostic state, on a `TimeInterval` schedule.

Naming one is what makes a run resumable; a setup that names none writes no checkpoints at all.
`pickup` without one is a configuration error rather than a run that fails on its first `run!`.

Only `prognostic_state(simulation)` is checkpointed (Oceananigans 0.110), so objects containing
functions, such as `ForcingFromFile`, its `FieldTimeSeries` backend and the `FreshwaterExchange` in
the tracer top boundary conditions, are outside it. CATKE's diffusivities and its `e` tracer are
inside it, which is why a checkpoint is large and why `cleanup` exists.

`cleanup` decides how many checkpoints survive, since a checkpoint's filename carries the iteration
and every fire writes a new one: `true` deletes all but the newest after each write. There is no
`overwrite_existing` twin of the snapshot writer's: `Checkpointer` accepts `overwrite_files` but
never reads it, since `write_output!` opens the file with `"w"` regardless.
"""
struct CheckpointWriter <: AbstractWriterConfig
    interval::Float64
    cleanup::Bool
end

function CheckpointWriter(; interval, cleanup)
    interval > 0 || throw(
        ArgumentError(
            "A checkpoint writer's `interval` must be positive, got $interval. A setup that wants " *
            "no checkpoints names no `CheckpointWriter` at all.",
        ),
    )

    return CheckpointWriter(Float64(interval), Bool(cleanup))
end

"""
    CheckpointTrait

Whether a writer config contributes a `Checkpointer` — `Checkpointing()` or `NotCheckpointing()`,
defaulting to the latter.

A trait rather than an `isa` test at each site that needs the answer, because the answer has to be
exact. `run!(…; checkpoint_at_end)` with no checkpointer to find does not fail: it writes
`checkpoint_iteration<N>.jld2` into the working directory behind a `@warn`, and `run!(…; pickup)`
with two of them cannot tell which to resume. It also lets `build_simulation` reject `pickup`
without a checkpointing writer as a configuration error.
"""
abstract type CheckpointTrait end
struct Checkpointing <: CheckpointTrait end
struct NotCheckpointing <: CheckpointTrait end

checkpoint_trait(::AbstractWriterConfig) = NotCheckpointing()
checkpoint_trait(::CheckpointWriter) = Checkpointing()

"""
    checkpoints(writer)
    checkpoints(config)

Whether a writer contributes a `Checkpointer`, or whether any of a run config's does.
"""
checkpoints(writer::AbstractWriterConfig) = checkpoints(checkpoint_trait(writer))
checkpoints(::Checkpointing) = true
checkpoints(::NotCheckpointing) = false
checkpoints(config::AbstractRunConfig) = any(checkpoints, writers(config))

"""
    checkpoint_prefix(loop)

Prefix for one repetition's checkpoints, under which `Checkpointer` writes
`<prefix>_iteration<N>.jld2`.

The loop index is in the *name* because it is not in the checkpoint: the state records the clock but
not which repetition produced it, so without this `pickup` could not tell a loop-3 checkpoint from a
loop-1 one and would replay the whole spin-up. `resume_loop` reads the index back out.

The run tag is deliberately *not* in the name, even though `results_path` carries it: the tag is the
launch instant, so a later launch could not name — and so could not resume — the checkpoints of the
one before it. The cost is that a `results_root` holds one run's checkpoints, which `resume_loop`
enforces.
"""
checkpoint_prefix(loop) = string("checkpoint_loop", lpad(loop, 2, '0'))

"""
    checkpointed_loops(config)

Every loop index that has a checkpoint under `results_root`.

The pattern is the exact inverse of `checkpoint_prefix`, and the coupling is silent: a
`CheckpointWriter` that gained a `prefix` field would leave this finding nothing, so `resume_loop`
would warn and replay the whole spin-up. Change both or neither.
"""
function checkpointed_loops(config::AbstractRunConfig)
    isdir(results_root(config)) || return Int[]
    pattern = r"^checkpoint_loop(\d+)_iteration\d+\.jld2$"
    found = filter(!isnothing, match.(pattern, readdir(results_root(config))))
    return [parse(Int, captured[1]) for captured in found]
end

"""
    resume_loop(config)

Which repetition to start at: the highest one that has a checkpoint when `pickup` is set, and `1`
otherwise.

`build_simulation` attaches its writers for this loop rather than unconditionally for the first, so a
resumed run writes into the loop it left off in.

`pickup` with no checkpointing writer is rejected here rather than left to fail inside `run!`,
because it is a statement the config contradicts: nothing this run writes could ever be resumed
from.

Since checkpoints carry no run tag, this is whatever state `results_root` holds, whichever launch
wrote it and whatever `start_date` it was written under — there is one resumable run per results
directory. A fresh launch into a directory that already holds checkpoints overwrites only those that
share an iteration number; the rest stay, and the highest-numbered one — likely the earlier run's —
is what a later `pickup` would resume. So a fresh run (`pickup = false`) is rejected here when
`results_root` already holds checkpoints: the earlier run has to be archived, or this one given its
own `results_root`. The snapshots are per launch, so a resumed run's file starts at the resume point
and the records before it stay in the previous launch's file.
"""
function resume_loop(config::AbstractRunConfig)
    if !pickup(config)
        isempty(checkpointed_loops(config)) || throw(
            ArgumentError(
                "$(results_root(config)) already holds checkpoints from an earlier run, and a fresh " *
                "run there would leave them beside its own, for a later `pickup` to resume the " *
                "highest-numbered one whichever run wrote it. Archive the earlier run by renaming " *
                "the directory to `<name>_<YYYY-MM-DD>`, give this run its own `results_root`, or " *
                "set `pickup = true` to continue the earlier one.",
            ),
        )
        return 1
    end

    checkpoints(config) || throw(
        ArgumentError(
            "`pickup` is set but no writer checkpoints, so there is nothing to resume from. Add a " *
            "`CheckpointWriter` to `writers`, or set `pickup = false`.",
        ),
    )

    found = checkpointed_loops(config)
    if isempty(found)
        @warn "`pickup` is set but no checkpoint was found in $(results_root(config)); " *
              "starting from the beginning"
        return 1
    end

    return maximum(found)
end

"""
    attach_writer!(simulation, writer::CheckpointWriter, config, loop)

Attach a `Checkpointer` to the *coupled* simulation, under `loop`'s own prefix.

The coupled one, not the ocean one, for two reasons that both fail otherwise: `prognostic_state` of
the `OceanSeaIceModel` is what a resumable state actually is, and `run!(…; pickup)` looks for its
checkpointer in `simulation.output_writers`.

Replaced rather than closed and popped, unlike the snapshot writer: a `Checkpointer` holds no open
file handle, and its schedule is rebuilt with it.

`Checkpointer`'s `overwrite_files` is left at its default, since it is a field the writer stores
and never reads — see `CheckpointWriter`.
"""
function attach_writer!(simulation, writer::CheckpointWriter, config::AbstractRunConfig, loop)
    simulation.output_writers[:checkpointer] = Checkpointer(
        simulation.model;
        schedule = TimeInterval(writer.interval),
        dir = results_root(config),
        prefix = checkpoint_prefix(loop),
        cleanup = writer.cleanup,
    )

    return simulation
end
