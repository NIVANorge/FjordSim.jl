# The model config `CoupledHydrostaticModel`, and `coupled_model`, which builds the model from it.

"""
    CoupledHydrostaticModel(; buoyancy, closure, tracer_advection, momentum_advection,
                              tracers, coriolis, sea_ice, radiative_forcing, free_surface,
                              extra_kwargs)

What the model *is*: a `HydrostaticFreeSurfaceModel` inside a NumericalEarth `OceanSeaIceModel`.

Holds the components that depend on neither the grid nor the device, so they are stored as the
objects `coupled_model` consumes rather than as knobs it has to interpret. `free_surface` is the one
exception: it is itself an `AbstractFreeSurfaceConfig`, built by its own `free_surface(config, grid)`
hook, because `SplitExplicitFreeSurface` needs the grid, which only exists once `coupled_model` is
called. `closure` may be an `AbstractClosureConfig` too, resolved by `model_closure`, and `sea_ice`
an `AbstractSeaIceConfig`, resolved by `model_sea_ice`, and `radiative_forcing` an
`AbstractRadiativeForcingConfig` or `nothing`, resolved by `model_radiative_forcing`. The biogeochemistry is not a field: it is
the setup's `biogeochemistry_config`, a component of its own, and reaches `coupled_model` as a
keyword.

**No field has a default**, deliberately. Every one is a scientific choice about a particular fjord,
and a default would let the next setup silently inherit it, so a setup that forgets one gets an
`UndefKeywordError` naming it rather than a plausible-looking run. `extra_kwargs` is no exception: a
setup that passes nothing extra still writes `extra_kwargs = (;)`.

Ten type parameters. Nine are components, and the tenth collapses the rest: rather than one field
per remaining constructor keyword, `extra_kwargs` carries all of them in one `NamedTuple`. **Do not
add an eleventh**; anything new goes inside `extra_kwargs`. A test guards the count.

# `extra_kwargs`

A `NamedTuple` with up to three slots, one per constructor `coupled_model` calls, each itself a
`NamedTuple` splatted into that call:

| Slot | Reaches | Keywords it is for |
|---|---|---|
| `ocean_model` | `HydrostaticFreeSurfaceModel` | `clock`, `timestepper`, `particles`, `velocities`, `pressure`, `closure_fields`, `auxiliary_fields`, `vertical_coordinate` |
| `ocean_simulation` | `Simulation(ocean_model; …)` | `verbose`, `stop_iteration`, `wall_time_limit`, `align_time_step`, `minimum_relative_step` |
| `coupled_model` | `OceanSeaIceModel` | `land`, `interfaces`, `ocean_reference_density`, `ocean_heat_capacity`, `sea_ice_reference_density`, `sea_ice_heat_capacity`, and its `interface_kw…` |

An omitted slot is empty. The escape hatch can only **add**: the constructor rejects a slot key that
duplicates a keyword `coupled_model` already passes, because a splat wins over an explicit keyword,
so a stray `tracers` in `ocean_model` would silently disagree with `model_tracers`, which
`build_simulation` uses to build the forcing and the boundary conditions before the model exists.

`extra_kwargs` is validated at construction, also in a copy made with `@reset`.
"""
struct CoupledHydrostaticModel{B,C,TA,MA,TR,CO,SI,RF,FS,EK<:NamedTuple} <: AbstractModelConfig
    buoyancy::B
    closure::C
    tracer_advection::TA
    momentum_advection::MA
    tracers::TR
    coriolis::CO
    sea_ice::SI
    radiative_forcing::RF
    free_surface::FS
    extra_kwargs::EK

    # An inner constructor, because `@reset` copies a config through this one and not the keyword one.
    function CoupledHydrostaticModel(
        buoyancy::B, closure::C, tracer_advection::TA, momentum_advection::MA, tracers::TR,
        coriolis::CO, sea_ice::SI, radiative_forcing::RF, free_surface::FS, extra_kwargs::EK,
    ) where {B,C,TA,MA,TR,CO,SI,RF,FS,EK<:NamedTuple}
        validate_extra_kwargs(extra_kwargs)
        return new{B,C,TA,MA,TR,CO,SI,RF,FS,EK}(
            buoyancy, closure, tracer_advection, momentum_advection, tracers,
            coriolis, sea_ice, radiative_forcing, free_surface, extra_kwargs,
        )
    end
end

"""
The `extra_kwargs` slots, and the keywords `coupled_model` already passes to each slot's
constructor.

A slot may not carry any of its own listed keywords: `extra_kwargs` splats *after* the explicit ones,
so a duplicate would win silently. Keeping the lists here rather than inside `coupled_model` means
the check runs at construction, where the setup file that made the mistake is still what the error
is about.
"""
const EXTRA_KWARG_SLOTS = (
    ocean_model = (
        :buoyancy,
        :closure,
        :tracer_advection,
        :momentum_advection,
        :tracers,
        :free_surface,
        :coriolis,
        :forcing,
        :boundary_conditions,
        :biogeochemistry,
    ),
    ocean_simulation = (:Δt, :stop_time),
    coupled_model = (:atmosphere, :radiation),
)

"""
    validate_extra_kwargs(extra_kwargs)

Reject an `extra_kwargs` naming a slot that reaches nothing, or a keyword that would silently
override one `coupled_model` already passes.
"""
function validate_extra_kwargs(extra_kwargs::NamedTuple)
    slots = keys(EXTRA_KWARG_SLOTS)

    for slot in keys(extra_kwargs)
        slot in slots || throw(
            ArgumentError(
                "`extra_kwargs` names slot :$slot, which reaches no constructor. " *
                "Valid slots: $(join(slots, ", ")).",
            ),
        )

        values = getproperty(extra_kwargs, slot)
        values isa NamedTuple || throw(
            ArgumentError(
                "`extra_kwargs.$slot` must be a NamedTuple of keyword arguments, got a " *
                "$(typeof(values)).",
            ),
        )

        reserved = intersect(keys(values), getproperty(EXTRA_KWARG_SLOTS, slot))
        isempty(reserved) || throw(
            ArgumentError(
                "`extra_kwargs.$slot` names $(join(reserved, ", ")), which `coupled_model` " *
                "already passes. It would silently override the config field of the same name, so " *
                "set the field instead.",
            ),
        )
    end

    return nothing
end

function CoupledHydrostaticModel(;
    buoyancy,
    closure,
    tracer_advection,
    momentum_advection,
    tracers,
    coriolis,
    sea_ice,
    radiative_forcing,
    free_surface,
    extra_kwargs,
)
    return CoupledHydrostaticModel(
        buoyancy,
        closure,
        tracer_advection,
        momentum_advection,
        tracers,
        coriolis,
        sea_ice,
        radiative_forcing,
        free_surface,
        extra_kwargs,
    )
end

"""
    extra_kwargs(model, slot)

One `extra_kwargs` slot's keywords, or an empty `NamedTuple` for a slot the config omitted.
"""
extra_kwargs(model::CoupledHydrostaticModel, slot::Symbol) =
    get(model.extra_kwargs, slot, (;))

"""
    model_tracers(model)

The tracer names a coupled-model config carries.

A hook rather than a field read, because `build_simulation` needs them long before the model exists:
`simulation_forcing` builds one term per tracer, `OpenLateralBoundaryFromData` opens one lateral
condition per tracer, and `resolve_initial_conditions` reads one state variable per tracer. All three ask the model
config what it simulates rather than being told a second time.
"""
model_tracers(model::CoupledHydrostaticModel) = model.tracers

model_tracers(::Nothing) = error(
    "This setup is simulated but names no `model_config`. State one on the FjordConfig, e.g. a " *
    "`CoupledHydrostaticModel`.",
)

"""
    model_field_names(model, grid; inputs...)

The names of the fields the ocean model will have, known before it is built, or `nothing` (the
default) for a model config that does not state them. `inputs` are the keywords `coupled_model`
receives. `validate_required_fields` checks the writers and the callbacks against them.
"""
model_field_names(::AbstractModelConfig, grid; inputs...) = nothing

# As `Oceananigans.fields` names them. `U` and `V` are the split-explicit free surface's alone; a
# writer naming them beside another free surface is caught when it is attached.
function model_field_names(
    model::CoupledHydrostaticModel,
    grid;
    biogeochemistry,
    boundary_data_config,
    river_columns,
    inputs...,
)
    closure = model_closure(model.closure, grid, boundary_data_config, river_columns)
    auxiliary_fields = get(extra_kwargs(model, :ocean_model), :auxiliary_fields, (;))

    return (
        :u, :v, :w, :η, :U, :V,
        model_tracers(model)...,
        closure_required_tracers(closure)...,
        keys(auxiliary_fields)...,
        keys(biogeochemical_auxiliary_fields(biogeochemistry))...,
    )
end

"""
    model_clock()

A clock for one coupled-model component, starting at zero.

Kernels otherwise get the time in the grid's float type (Float32 here) while the host pages each
`FieldTimeSeries` window from the Float64 clock. Near an exact hour the two round to different
slices, so the kernel indexes outside the window and faults on the GPU.
"""
model_clock() = Clock{Float64}(time = 0, kernel_time_type = Float64)

"""
    coupled_model(model, grid; forcing, boundary_conditions, initial_conditions, biogeochemistry,
                  atmosphere, radiation, boundary_data_config, river_columns, stop_time,
                  initial_time_step)

Assemble the model a model config describes, on `grid`, and return it.

Dispatched on the model config and taking every grid-dependent input already built —
`model_inputs` is what derives them from the setup. A different kind of model is a new
`AbstractModelConfig` subtype and a new method here; nothing above it changes.

The method below builds a `HydrostaticFreeSurfaceModel` inside a NumericalEarth `OceanSeaIceModel`.
Its components that need the grid are resolved here rather than arriving prebuilt:
`model.free_surface`'s `free_surface(config, grid)` hook, because `SplitExplicitFreeSurface` needs
the grid, and `model.closure` through `model_closure`, because a closure may need the grid, the open
edges *and* the river columns. The fallback of `model_closure` is the identity, so a plain
Oceananigans closure passes through untouched. `model.tracer_advection` goes through
`model_tracer_advection` the same way, for `RiverMouthAdvection`, which needs the river columns.
`model.sea_ice` goes through `model_sea_ice`, whose identity fallback passes a plain component
through, because a sea-ice model needs the grid and the ocean simulation. `model.radiative_forcing`
goes through `model_radiative_forcing` and is added to the temperature forcing, where
NumericalEarth's `OceanSeaIceModel` looks for penetrating shortwave.

`OceanSeaIceModel` takes the ocean as a `Simulation`, which is why this needs `stop_time` and
`initial_time_step`; the outer `Simulation` stepping the coupled model is `build_simulation`'s.
"""
function coupled_model(
    model::CoupledHydrostaticModel,
    grid;
    forcing,
    boundary_conditions,
    initial_conditions,
    biogeochemistry,
    atmosphere,
    radiation,
    boundary_data_config,
    river_columns,
    stop_time,
    initial_time_step,
)
    @info "Compiling HydrostaticFreeSurfaceModel"
    # Each `extra_kwargs` slot is splatted last, so it reads as "everything the config states, plus
    # whatever else this setup needs". It cannot shadow the explicit keywords despite winning the
    # splat, because `validate_extra_kwargs` rejected those keys at construction.
    ocean_model = HydrostaticFreeSurfaceModel(
        grid;
        buoyancy = model.buoyancy,
        closure = model_closure(model.closure, grid, boundary_data_config, river_columns),
        tracer_advection = model_tracer_advection(model.tracer_advection, grid, river_columns),
        momentum_advection = model.momentum_advection,
        tracers = model.tracers,
        free_surface = free_surface(model.free_surface, grid),
        coriolis = model.coriolis,
        forcing = add_radiative_forcing(forcing, model_radiative_forcing(model.radiative_forcing, grid)),
        boundary_conditions = boundary_conditions,
        biogeochemistry = biogeochemistry,
        clock = model_clock(),
        extra_kwargs(model, :ocean_model)...,
    )
    @info "Compiled HydrostaticFreeSurfaceModel"

    set!(ocean_model; initial_conditions...)

    ocean_simulation = Simulation(
        ocean_model;
        Δt = initial_time_step,
        stop_time,
        extra_kwargs(model, :ocean_simulation)...,
    )
    ocean_sea_ice_model = OceanSeaIceModel(
        ocean_simulation,
        model_sea_ice(model.sea_ice, grid, ocean_simulation);
        atmosphere,
        radiation,
        extra_kwargs(model, :coupled_model)...,
    )
    @info "Initialized coupled model"

    return ocean_sea_ice_model
end
