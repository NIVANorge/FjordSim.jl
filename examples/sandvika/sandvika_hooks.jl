# The Sandvika setup's own config types and hooks, included by `sandvika.jl`.

using FjordSim: Downslope, Simulations
using FjordSim.Configs: AbstractCallbackConfig, AbstractRunConfig
using Oceananigans: Callback, IterationInterval
using Oceananigans.TimeSteppers: update_state!

# --- The downslope flow -----------------------------------------------------------------------
#
# The model computes CATKE's diffusivities at the end of each step, before any callback, so the
# next step would mix with diffusivities from the column the inflow made unstable.

"""
    DownslopeFlowWithStateUpdate(downslope)

`downslope`, a `DownslopeFlow`, followed by the ocean model's `update_state!`, so the next step
mixes with CATKE's diffusivities from the column the downslope flow left rather than from the one
before it. It takes `downslope`'s name.
"""
struct DownslopeFlowWithStateUpdate{D <: DownslopeFlow} <: AbstractCallbackConfig
    name::Symbol
    downslope::D
end

DownslopeFlowWithStateUpdate(downslope::DownslopeFlow) = DownslopeFlowWithStateUpdate(downslope.name, downslope)

function Simulations.attach_callback!(
    simulation,
    callback::DownslopeFlowWithStateUpdate,
    config::AbstractRunConfig,
)
    (; tracers, friction_timescale) = callback.downslope
    ocean_model = simulation.model.ocean.model
    step = Downslope.DownslopeStep(ocean_model, tracers, friction_timescale)
    function downslope_step_with_state_update!(simulation)
        step(simulation)
        update_state!(ocean_model)
        return nothing
    end
    simulation.callbacks[callback.name] = Callback(downslope_step_with_state_update!, IterationInterval(1))
    return simulation
end
