# The parts of a model config that need the grid, and the hooks that build them: the free surface, the
# sea ice, the radiative forcing and the biogeochemistry.

"""
    SplitExplicitFreeSurfaceConfig(; cfl)

The one built-in `AbstractFreeSurfaceConfig`: a barotropic split-explicit solver at a given CFL.

Holds only the knob, not the object — `SplitExplicitFreeSurface(grid, cfl = ...)` needs the grid,
which does not exist until `coupled_model` builds it, so `free_surface` is what does that
building once the grid is in hand.
"""
struct SplitExplicitFreeSurfaceConfig <: AbstractFreeSurfaceConfig
    cfl::Float64
end

SplitExplicitFreeSurfaceConfig(; cfl) = SplitExplicitFreeSurfaceConfig(Float64(cfl))

"""
    free_surface(config::SplitExplicitFreeSurfaceConfig, grid)

Build the `SplitExplicitFreeSurface` `coupled_model` passes to `HydrostaticFreeSurfaceModel`.
"""
free_surface(config::SplitExplicitFreeSurfaceConfig, grid) =
    SplitExplicitFreeSurface(grid, cfl = config.cfl)

"""
    SlabSeaIce(; ice_salinity, conductivity)

The built-in `AbstractSeaIceConfig`: NumericalEarth's `sea_ice_simulation`, ClimaSeaIce slab
thermodynamics under a snow slab, without dynamics, so ice grows and melts where it forms and never
drifts. Its other parameters are NumericalEarth's defaults.

- `ice_salinity`: the ice's bulk salinity (g/kg). Freezing takes it from the water, so in fresh
  water anything above 0 drives the salinity negative.
- `conductivity`: the ice's thermal conductivity (W m⁻¹ K⁻¹).

With no dynamics the ice exerts no stress on the water, and the atmosphere's stress reaches only
the ice-free fraction of each cell.
"""
struct SlabSeaIce <: AbstractSeaIceConfig
    ice_salinity::Float64
    conductivity::Float64
end

SlabSeaIce(; ice_salinity, conductivity) = SlabSeaIce(Float64(ice_salinity), Float64(conductivity))

"""
    prebuilt(component, signature)

`component` as it is, which is what the identity fallbacks of `model_sea_ice`, `model_closure` and
`model_biogeochemistry` return for an object a setup built itself.

A config reaching a fallback means its type lacks the required hook `signature`, which is an error:
the config itself would otherwise go on to a constructor that cannot use it.
"""
prebuilt(component, signature) = component

function prebuilt(
    config::Union{AbstractSeaIceConfig,AbstractClosureConfig,AbstractBiogeochemistryConfig},
    signature,
)
    type = nameof(typeof(config))
    method = replace(signature, "config" => "config::$type"; count = 1)
    return throw(
        ArgumentError(
            "$type has no method of the required hook `$signature`. Define it as " *
            "`FjordSim.Simulations.$method`: without the module name, a setup file defines a new " *
            "function that nothing calls.",
        ),
    )
end

"""
    model_sea_ice(sea_ice, grid, ocean)

The sea-ice component `coupled_model` passes to `OceanSeaIceModel`, built from a model config's
`sea_ice` on `grid` next to the ocean simulation `ocean`. The fallback returns `sea_ice` unchanged,
for components needing neither, such as `FreezingLimitedOceanTemperature`. An
`AbstractSeaIceConfig` without a method of its own is an error.
"""
model_sea_ice(sea_ice, grid, ocean) = prebuilt(sea_ice, "model_sea_ice(config, grid, ocean)")

# Every number is in the grid's float type. `sea_ice_simulation` builds its default heat flux in
# `Oceananigans.defaults.FloatType`, which fails against the snow slab's conductivity on a Float32
# grid, and ClimaSeaIce keeps each scalar's own type in its `ConstantField`; mixed into Float32
# kernels those make types NumericalEarth's GPU kernels cannot infer. The consolidation thickness
# and the densities are NumericalEarth's defaults.
function model_sea_ice(config::SlabSeaIce, grid, ocean)
    FT = eltype(grid)
    return sea_ice_simulation(
        grid,
        ocean;
        dynamics = nothing,
        ice_salinity = convert(FT, config.ice_salinity),
        ice_consolidation_thickness = convert(FT, 0.05),
        sea_ice_density = convert(FT, 900),
        snow_density = convert(FT, 330),
        internal_heat_flux = ConductiveFlux(FT; conductivity = config.conductivity),
        clock = model_clock(),
    )
end

"""
    TwoColorRadiationConfig(; first_color_fraction, first_decay_scale, second_decay_scale)

The built-in `AbstractRadiativeForcingConfig`: NumericalEarth's `TwoColorRadiation`, the transmitted
shortwave split into two bands, each decaying exponentially with depth. What reaches the seabed heats
the bottom cell.

- `first_color_fraction`: the share of the shortwave in the first (red) band.
- `first_decay_scale`: the red band's e-folding depth (m).
- `second_decay_scale`: the second (blue-green) band's e-folding depth (m), set by the water's
  clarity. NumericalEarth expresses it as a uniform chlorophyll, which this converts it to, so it
  must be shorter than clear water's 43 m.
"""
struct TwoColorRadiationConfig <: AbstractRadiativeForcingConfig
    first_color_fraction::Float64
    first_decay_scale::Float64
    second_decay_scale::Float64
end

function TwoColorRadiationConfig(; first_color_fraction, first_decay_scale, second_decay_scale)
    clear_water = 1 / ChlorophyllOptics(Float64).clear_water_attenuation
    0 < second_decay_scale < clear_water || throw(ArgumentError(
        "second_decay_scale must lie between 0 and clear water's $(round(clear_water, digits = 1)) m, " *
        "got $second_decay_scale.",
    ))
    return TwoColorRadiationConfig(
        Float64(first_color_fraction),
        Float64(first_decay_scale),
        Float64(second_decay_scale),
    )
end

"""
    model_radiative_forcing(config, grid)

The temperature forcing a model config's `radiative_forcing` adds on `grid`, or `nothing` for none.
"""
model_radiative_forcing(::Nothing, grid) = nothing

function model_radiative_forcing(config::TwoColorRadiationConfig, grid)
    optics = ChlorophyllOptics(eltype(grid))
    return TwoColorRadiation(
        grid;
        first_color_fraction = config.first_color_fraction,
        first_decay_scale = config.first_decay_scale,
        chlorophyll_optics = optics,
        chlorophyll = equivalent_chlorophyll(optics, 1 / config.second_decay_scale),
    )
end

"""
    add_radiative_forcing(forcing, radiative_forcing)

`forcing` with `radiative_forcing` added to its temperature term, where NumericalEarth looks for it.
"""
add_radiative_forcing(forcing, ::Nothing) = forcing
add_radiative_forcing(forcing, radiative_forcing) = combine_forcing(forcing, (; T = radiative_forcing))

"""
    model_biogeochemistry(biogeochemistry, grid)

The biogeochemistry `coupled_model` gives `HydrostaticFreeSurfaceModel`.

The fallback is the identity, so `nothing` or a pre-built biogeochemistry passes through unchanged.
An `AbstractBiogeochemistryConfig` overloads it to build one from the grid; one without a method of
its own is an error.
"""
model_biogeochemistry(biogeochemistry, grid) =
    prebuilt(biogeochemistry, "model_biogeochemistry(config, grid)")
