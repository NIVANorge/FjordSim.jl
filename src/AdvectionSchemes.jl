module AdvectionSchemes

export RiverMouthAdvection, SurfaceLayerAdvection

using Adapt
using Oceananigans: Oceananigans, Center
using Oceananigans.Architectures: Architectures, CPU, on_architecture
using Oceananigans.Advection: Advection, AbstractAdvectionScheme, BoundsPreservingWENO, UpwindBiased,
    LeftBias, RightBias, _biased_interpolate_xᶠᵃᵃ, _biased_interpolate_yᵃᶠᵃ, _biased_interpolate_zᵃᵃᶠ,
    rescaled_reconstruction, upwind_biased_product
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.Fields: Field, set!
using Oceananigans.Grids: AbstractGrid, inactive_node
using Oceananigans.Operators: Axᶠᶜᶜ, Ayᶜᶠᶜ, Azᶜᶜᶠ
using Oceananigans.TimeSteppers: TimeSteppers

"""
    RiverMouthAdvection(; interior, width_cells, narrow_cells)

A tracer advection config: first-order upwind for the horizontal fluxes near the river mouths, and
optionally in the narrow columns, `interior` everywhere else.

A river holds its mouth columns near fresh against salt water a cell away, and a high-order
reconstruction across that front overshoots both ways, creating water saltier or colder than any
source that the mouth keeps feeding. First-order upwind cannot overshoot, at the price of numerical
diffusion of about |u|Δx/2, which this keeps to the zone. Every face carries one flux shared by
both cells, so the tracer stays conserved; vertical fluxes are `interior`'s everywhere.

A front along the coast does the same far from any mouth: water leaving through a face beside land
is reconstructed from the water across the front, so the cell exports heat or salt it does not hold
and settles below every neighbour. `narrow_cells` upwinds those too.

Opt-in, and only for a setup with rivers. Applies to the tracers it is given for, so
`tracer_advection = (; T = RiverMouthAdvection(...), S = RiverMouthAdvection(...), ...)` limits it
to temperature and salinity.

# Fields
- `interior`: the scheme everywhere else, any Oceananigans tracer advection scheme, a bounded
  `WENO` included.
- `width_cells`: the zone around every river column, in cells; a horizontal face is upwinded when
  either cell beside it lies within `width_cells` of a river column in both `i` and `j`.
- `narrow_cells`: whether the zone also holds every column whose surface cell has land beside it
  (`narrow_columns`).
"""
struct RiverMouthAdvection{I}
    interior::I
    width_cells::Int
    narrow_cells::Bool
end

RiverMouthAdvection(; interior, width_cells, narrow_cells) =
    RiverMouthAdvection(interior, Int(width_cells), Bool(narrow_cells))

"""
    RiverMouthScheme(interior, upwind, zone)

The scheme a `RiverMouthAdvection` builds once the river columns are known: `upwind` on the
horizontal faces beside a cell where `zone` is one, `interior` on every other face. `zone` is a 2D
field of zeros and ones, its halos filled so a face on the domain edge reads it too.
"""
struct RiverMouthScheme{N, FT, TD, I, U, Z} <: AbstractAdvectionScheme{N, FT, TD}
    interior::I
    upwind::U
    zone::Z
    RiverMouthScheme{N, FT, TD}(interior::I, upwind::U, zone::Z) where {N, FT, TD, I, U, Z} =
        new{N, FT, TD, I, U, Z}(interior, upwind, zone)
end

function RiverMouthScheme(interior, upwind, zone)
    N = max(Oceananigans.Grids.required_halo_size_x(interior), Oceananigans.Grids.required_halo_size_y(interior),
            Oceananigans.Grids.required_halo_size_z(interior))
    TD = typeof(TimeSteppers.time_discretization(interior))
    return RiverMouthScheme{N, eltype(interior), TD}(interior, upwind, zone)
end

"""
    SurfaceLayerAdvection(; surface, interior, surface_levels)

A tracer advection scheme: `surface` on every face of the top `surface_levels` cells, horizontal and
vertical, `interior` on every face below. Each face carries one flux shared by both cells beside it,
so the tracer stays conserved.

Made for two `WENO`s that differ in their fallback. A face too close to land, the seabed or the
surface for its stencil drops to a lower order, by default at last to `Centered(order = 2)`, or to
first-order upwind with `minimum_buffer_upwind_order = 1`; this picks between them by depth. Either
may be a bounded `WENO`, and it can be a `RiverMouthAdvection`'s `interior`.
"""
struct SurfaceLayerAdvection{N, FT, TD, S, I} <: AbstractAdvectionScheme{N, FT, TD}
    surface::S
    interior::I
    surface_levels::Int
    SurfaceLayerAdvection{N, FT, TD}(surface::S, interior::I, surface_levels::Int) where {N, FT, TD, S, I} =
        new{N, FT, TD, S, I}(surface, interior, surface_levels)
end

function SurfaceLayerAdvection(; surface, interior, surface_levels)
    N = max(Oceananigans.Grids.required_halo_size_x(surface), Oceananigans.Grids.required_halo_size_y(surface),
            Oceananigans.Grids.required_halo_size_z(surface), Oceananigans.Grids.required_halo_size_x(interior),
            Oceananigans.Grids.required_halo_size_y(interior), Oceananigans.Grids.required_halo_size_z(interior))
    TD = typeof(TimeSteppers.time_discretization(interior))
    return SurfaceLayerAdvection{N, eltype(interior), TD}(surface, interior, Int(surface_levels))
end

"""
    model_tracer_advection(advection, grid, river_columns)

The tracer advection `coupled_model` gives `HydrostaticFreeSurfaceModel`.

The fallback is the identity, so any Oceananigans scheme a setup writes passes through unchanged, and
a `NamedTuple` of per-tracer schemes is resolved entry by entry. A `RiverMouthAdvection` builds its
zone from `river_columns`, every column a river enters through as `(; target_i, target_j)`.
"""
model_tracer_advection(advection, grid, river_columns) = advection

model_tracer_advection(advection::NamedTuple, grid, river_columns) =
    map(scheme -> model_tracer_advection(scheme, grid, river_columns), advection)

function model_tracer_advection(config::RiverMouthAdvection, grid, river_columns)
    isnothing(river_columns) && error(
        "RiverMouthAdvection upwinds around the columns the rivers enter through, but this setup " *
        "names no rivers. Name a `river_config` on the `FjordConfig`, or drop RiverMouthAdvection.",
    )
    upwind = UpwindBiased(eltype(grid); order = 1)
    zone = river_mouth_zone(grid, river_columns, config.width_cells, config.narrow_cells)
    return RiverMouthScheme(config.interior, upwind, zone)
end

"""
    river_mouth_zone(grid, river_columns, width_cells, narrow_cells)

A 2D field on `grid`, one within `width_cells` of a river column in both `i` and `j`, and with
`narrow_cells` in every `narrow_columns(grid)` column, zero elsewhere.
"""
function river_mouth_zone(grid, river_columns, width_cells, narrow_cells)
    Nx, Ny = size(grid, 1), size(grid, 2)
    mask = zeros(eltype(grid), Nx, Ny, 1)
    for (i, j) in zip(river_columns.target_i, river_columns.target_j)
        mask[max(1, i - width_cells):min(Nx, i + width_cells), max(1, j - width_cells):min(Ny, j + width_cells), 1] .= 1
    end
    narrow_cells && (mask[narrow_columns(grid), 1] .= 1)
    zone = Field{Center, Center, Nothing}(grid)
    set!(zone, mask)
    fill_halo_regions!(zone)
    return zone
end

"""
    narrow_columns(grid)

A `Bool` matrix over the columns of `grid`, true where the surface cell is wet and has at most three
wet horizontal neighbours: every coastal cell, one-cell channels, corners and dead ends included. A
neighbour outside the domain counts as land. Read on a CPU copy of the grid, since a GPU grid cannot
be indexed from the host.
"""
function narrow_columns(grid)
    cpu_grid = on_architecture(CPU(), grid)
    Nx, Ny, Nz = size(cpu_grid)
    wet(i, j) = 1 <= i <= Nx && 1 <= j <= Ny && !inactive_node(i, j, Nz, cpu_grid, Center(), Center(), Center())
    neighbours(i, j) = count(n -> wet(n...), ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)))
    return [wet(i, j) && neighbours(i, j) <= 3 for i in 1:Nx, j in 1:Ny]
end

#####
##### The Oceananigans interface
#####

Base.summary(scheme::RiverMouthScheme) =
    string("RiverMouthScheme(interior=", summary(scheme.interior), ", near the mouths=", summary(scheme.upwind), ")")

Base.show(io::IO, scheme::RiverMouthScheme) = print(io, summary(scheme))

TimeSteppers.time_discretization(scheme::RiverMouthScheme) = TimeSteppers.time_discretization(scheme.interior)

Adapt.adapt_structure(to, scheme::RiverMouthScheme{N, FT, TD}) where {N, FT, TD} =
    RiverMouthScheme{N, FT, TD}(Adapt.adapt(to, scheme.interior), Adapt.adapt(to, scheme.upwind),
                                Adapt.adapt(to, scheme.zone))

Architectures.on_architecture(arch, scheme::RiverMouthScheme{N, FT, TD}) where {N, FT, TD} =
    RiverMouthScheme{N, FT, TD}(on_architecture(arch, scheme.interior), on_architecture(arch, scheme.upwind),
                                on_architecture(arch, scheme.zone))

# The order is adapted and the limiter field allocated on `interior`, which is what reads them.
Advection.adapt_advection_order(scheme::RiverMouthScheme, grid::AbstractGrid) =
    RiverMouthScheme(Advection.adapt_advection_order(scheme.interior, grid), scheme.upwind, scheme.zone)

Advection.materialize_advection(scheme::RiverMouthScheme, grid) =
    RiverMouthScheme(Advection.materialize_advection(scheme.interior, grid),
                     Advection.materialize_advection(scheme.upwind, grid), scheme.zone)

Advection.update_adaptive_timestep!(scheme::RiverMouthScheme, model) =
    Advection.update_adaptive_timestep!(scheme.interior, model)

Advection.update_bounds_preserving_limiter!(scheme::RiverMouthScheme, grid, c) =
    Advection.update_bounds_preserving_limiter!(scheme.interior, grid, c)

Base.summary(scheme::SurfaceLayerAdvection) =
    string("SurfaceLayerAdvection(top ", scheme.surface_levels, " levels=", summary(scheme.surface),
           ", below=", summary(scheme.interior), ")")

Base.show(io::IO, scheme::SurfaceLayerAdvection) = print(io, summary(scheme))

TimeSteppers.time_discretization(scheme::SurfaceLayerAdvection) = TimeSteppers.time_discretization(scheme.interior)

Adapt.adapt_structure(to, scheme::SurfaceLayerAdvection{N, FT, TD}) where {N, FT, TD} =
    SurfaceLayerAdvection{N, FT, TD}(Adapt.adapt(to, scheme.surface), Adapt.adapt(to, scheme.interior),
                                     scheme.surface_levels)

Architectures.on_architecture(arch, scheme::SurfaceLayerAdvection{N, FT, TD}) where {N, FT, TD} =
    SurfaceLayerAdvection{N, FT, TD}(on_architecture(arch, scheme.surface), on_architecture(arch, scheme.interior),
                                     scheme.surface_levels)

Advection.adapt_advection_order(scheme::SurfaceLayerAdvection, grid::AbstractGrid) =
    SurfaceLayerAdvection(surface = Advection.adapt_advection_order(scheme.surface, grid),
                          interior = Advection.adapt_advection_order(scheme.interior, grid),
                          surface_levels = scheme.surface_levels)

Advection.materialize_advection(scheme::SurfaceLayerAdvection, grid) =
    SurfaceLayerAdvection(surface = Advection.materialize_advection(scheme.surface, grid),
                          interior = Advection.materialize_advection(scheme.interior, grid),
                          surface_levels = scheme.surface_levels)

function Advection.update_adaptive_timestep!(scheme::SurfaceLayerAdvection, model)
    Advection.update_adaptive_timestep!(scheme.surface, model)
    Advection.update_adaptive_timestep!(scheme.interior, model)
    return nothing
end

function Advection.update_bounds_preserving_limiter!(scheme::SurfaceLayerAdvection, grid, c)
    Advection.update_bounds_preserving_limiter!(scheme.surface, grid, c)
    Advection.update_bounds_preserving_limiter!(scheme.interior, grid, c)
    return nothing
end

#####
##### Fluxes
#####

@inline in_zone_x(i, j, zone) = @inbounds (zone[i - 1, j, 1] + zone[i, j, 1]) > 0
@inline in_zone_y(i, j, zone) = @inbounds (zone[i, j - 1, 1] + zone[i, j, 1]) > 0

@inline Advection._advective_tracer_flux_x(i, j, k, grid, scheme::RiverMouthScheme, U, c) =
    ifelse(in_zone_x(i, j, scheme.zone),
           Advection._advective_tracer_flux_x(i, j, k, grid, scheme.upwind, U, c),
           interior_flux_x(i, j, k, grid, scheme.interior, U, c))

@inline Advection._advective_tracer_flux_y(i, j, k, grid, scheme::RiverMouthScheme, V, c) =
    ifelse(in_zone_y(i, j, scheme.zone),
           Advection._advective_tracer_flux_y(i, j, k, grid, scheme.upwind, V, c),
           interior_flux_y(i, j, k, grid, scheme.interior, V, c))

@inline Advection._advective_tracer_flux_z(i, j, k, grid, scheme::RiverMouthScheme, W, c) =
    interior_flux_z(i, j, k, grid, scheme.interior, W, c)

# A vertical face `k` is the bottom face of cell `k`, so the same test puts the faces of the top
# `surface_levels` cells, both ways, in the surface layer.
@inline in_surface_layer(k, grid, scheme) = k > grid.Nz - scheme.surface_levels

@inline Advection._advective_tracer_flux_x(i, j, k, grid, scheme::SurfaceLayerAdvection, U, c) =
    ifelse(in_surface_layer(k, grid, scheme),
           interior_flux_x(i, j, k, grid, scheme.surface, U, c),
           interior_flux_x(i, j, k, grid, scheme.interior, U, c))

@inline Advection._advective_tracer_flux_y(i, j, k, grid, scheme::SurfaceLayerAdvection, V, c) =
    ifelse(in_surface_layer(k, grid, scheme),
           interior_flux_y(i, j, k, grid, scheme.surface, V, c),
           interior_flux_y(i, j, k, grid, scheme.interior, V, c))

@inline Advection._advective_tracer_flux_z(i, j, k, grid, scheme::SurfaceLayerAdvection, W, c) =
    ifelse(in_surface_layer(k, grid, scheme),
           interior_flux_z(i, j, k, grid, scheme.surface, W, c),
           interior_flux_z(i, j, k, grid, scheme.interior, W, c))

@inline interior_flux_x(i, j, k, grid, scheme, U, c) =
    Advection._advective_tracer_flux_x(i, j, k, grid, scheme, U, c)
@inline interior_flux_y(i, j, k, grid, scheme, V, c) =
    Advection._advective_tracer_flux_y(i, j, k, grid, scheme, V, c)
@inline interior_flux_z(i, j, k, grid, scheme, W, c) =
    Advection._advective_tracer_flux_z(i, j, k, grid, scheme, W, c)

# A bounded WENO limits its reconstructions only inside its own `div_Uc`, so wrapping it would drop
# the bounds. These are the same face fluxes, one face at a time: each side's reconstruction rescaled
# by the limiter of the cell it was made in.
@inline function interior_flux_x(i, j, k, grid, scheme::BoundsPreservingWENO, U, c)
    θ = scheme.bounds.limiter
    ĉᴸ = _biased_interpolate_xᶠᵃᵃ(i, j, k, grid, scheme, LeftBias, c)
    ĉᴿ = _biased_interpolate_xᶠᵃᵃ(i, j, k, grid, scheme, RightBias, c)
    cᴸ = rescaled_reconstruction(ĉᴸ, i - 1, j, k, grid, θ, c)
    cᴿ = rescaled_reconstruction(ĉᴿ, i, j, k, grid, θ, c)
    return Axᶠᶜᶜ(i, j, k, grid) * upwind_biased_product(@inbounds(U[i, j, k]), cᴸ, cᴿ)
end

@inline function interior_flux_y(i, j, k, grid, scheme::BoundsPreservingWENO, V, c)
    θ = scheme.bounds.limiter
    ĉᴸ = _biased_interpolate_yᵃᶠᵃ(i, j, k, grid, scheme, LeftBias, c)
    ĉᴿ = _biased_interpolate_yᵃᶠᵃ(i, j, k, grid, scheme, RightBias, c)
    cᴸ = rescaled_reconstruction(ĉᴸ, i, j - 1, k, grid, θ, c)
    cᴿ = rescaled_reconstruction(ĉᴿ, i, j, k, grid, θ, c)
    return Ayᶜᶠᶜ(i, j, k, grid) * upwind_biased_product(@inbounds(V[i, j, k]), cᴸ, cᴿ)
end

@inline function interior_flux_z(i, j, k, grid, scheme::BoundsPreservingWENO, W, c)
    θ = scheme.bounds.limiter
    ĉᴸ = _biased_interpolate_zᵃᵃᶠ(i, j, k, grid, scheme, LeftBias, c)
    ĉᴿ = _biased_interpolate_zᵃᵃᶠ(i, j, k, grid, scheme, RightBias, c)
    cᴸ = rescaled_reconstruction(ĉᴸ, i, j, k - 1, grid, θ, c)
    cᴿ = rescaled_reconstruction(ĉᴿ, i, j, k, grid, θ, c)
    return Azᶜᶜᶠ(i, j, k, grid) * upwind_biased_product(@inbounds(W[i, j, k]), cᴸ, cᴿ)
end

end # module
