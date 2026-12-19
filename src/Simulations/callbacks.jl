# The callbacks, and the check that the model has the fields the writers and the callbacks need.

"""
    ProgressCallback(; name, interval, report)

A callback that reports on the run at a `TimeInterval`.

# Fields
- `name`: the key it occupies in `simulation.callbacks`, so a setup can attach several diagnostics
  without one silently replacing another.
- `interval`: seconds of model time between reports.
- `report`: the callback function itself, taking the simulation. `FjordSim.Utils.progress` is the
  usual one.

`progress` reaches `sim.model.ocean.model.tracers.T`, so a model whose `tracers` omits `:T` needs its
own `report`, or the run crashes at the first fire, after the whole model has compiled.
"""
struct ProgressCallback{R} <: AbstractCallbackConfig
    name::Symbol
    interval::Float64
    report::R
end

function ProgressCallback(; name, interval, report)
    interval > 0 || throw(
        ArgumentError("A progress callback's `interval` must be positive, got $interval."),
    )

    return ProgressCallback(Symbol(name), Float64(interval), report)
end

"""
    attach_callback!(simulation, callback::ProgressCallback, config)

Attach the progress report to the *coupled* simulation, under `callback.name`.

The coupled one, because that is the clock the run advances and the object `progress` reaches the
ocean through.
"""
function attach_callback!(simulation, callback::ProgressCallback, config::AbstractRunConfig)
    simulation.callbacks[callback.name] =
        Callback(callback.report, TimeInterval(callback.interval))

    return simulation
end

"""
    attach_callbacks!(simulation, config)

Attach every callback the config names. The mirror of `attach_writers!`, and like it, which
simulation each callback goes on is the method's business.
"""
function attach_callbacks!(simulation, config::AbstractRunConfig)
    for callback in callbacks(config)
        attach_callback!(simulation, callback, config)
    end

    return simulation
end

"""
    validate_callbacks(config)

Reject two callbacks under one name, before anything is read or allocated: the second simply
replaces the first in the `callbacks` dictionary, so one of the diagnostics the setup asked for
never fires. The same failure `validate_writers` rejects for writers.
"""
function validate_callbacks(config::AbstractRunConfig)
    names = [callback.name for callback in callbacks(config)]
    allunique(names) || throw(
        ArgumentError(
            "Callback names must be unique, got $(join(names, ", ")). Two callbacks under one " *
            "name replace each other and only the last one fires.",
        ),
    )

    return nothing
end

"""
    required_fields(config)

The fields of the ocean model a writer or a callback needs, as a tuple of `Symbol`s. Empty by
default.
"""
required_fields(::AbstractWriterConfig) = ()
required_fields(::AbstractCallbackConfig) = ()
required_fields(
    writer::Union{
        SnapshotWriter,
        FieldSnapshotWriter,
        SurfaceSnapshotWriter,
        StationWriter,
        FieldStationWriter,
        SectionWriter,
    },
) = writer.variables

"""
    validate_required_fields(config, available)

Reject a writer or a callback that needs a field not in `available`, the names `model_field_names`
gives, before the model is built. `nothing` checks nothing here; a writer is then checked when it is
attached.
"""
validate_required_fields(config::AbstractRunConfig, ::Nothing) = nothing

function validate_required_fields(config::AbstractRunConfig, available)
    for output in (writers(config)..., callbacks(config)...)
        unknown = setdiff(required_fields(output), available)
        isempty(unknown) || throw(
            ArgumentError(
                "$(nameof(typeof(output))) :$(output.name) names $(join(unknown, ", ")), which the " *
                "model does not have. Available: $(join(unique(available), ", ")).",
            ),
        )
    end

    return nothing
end
