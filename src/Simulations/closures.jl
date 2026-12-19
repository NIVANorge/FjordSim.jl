# The closure hook `model_closure` and the built-in closure configs: `BoundarySponge` and
# `RiverMouthMixing`.

"""
    model_closure(closure, grid, boundary_data_config, river_columns)

The closure `coupled_model` gives `HydrostaticFreeSurfaceModel`.

The fallback is the identity, so anything a setup already writes — a single Oceananigans closure, or
a tuple of them — passes through unchanged. An `AbstractClosureConfig` overloads it to build one
from the grid, the setup's open-boundary data config, and `river_columns` — every column a river
enters through, as `(; target_i, target_j)`, or `nothing` for a setup with no rivers. One without a
method of its own is an error.
"""
model_closure(closure, grid, boundary_data_config, river_columns) =
    prebuilt(closure, "model_closure(config, grid, boundary_data_config, river_columns)")

"""
    BoundarySponge(; base, width_cells, viscosity, diffusivity)

The one built-in `AbstractClosureConfig`: `base`, plus a harmonic horizontal viscosity and
diffusivity that ramp to zero inward from every open lateral edge.

An open lateral boundary radiates as well as admits, and a radiation condition diagnosing its own
phase speed against a tide, a wind and a river plume leaves grid-scale noise on the boundary row
that the interior has to absorb. The biharmonic viscosity a setup names for the interior damps the
grid scale but does not remove a strong boundary response, and the open-boundary nudging pulls the
boundary row towards the exterior data rather than smoothing along it.

A *viscous* sponge rather than a tracer relaxation band, deliberately: a band relaxing T and S a few
cells inside the domain fights the boundary condition, which is nudging the same variables at the
boundary itself towards the same data. Viscosity and diffusivity only smooth; they name no target
and so cannot disagree with one.

# Fields
- `base`: the closure, or tuple of closures, the sponge is added to. Passed through untouched.
- `width_cells`: how far the ramp reaches, in grid cells.
- `viscosity`, `diffusivity`: `ν` and `κ` in m² s⁻¹ *at* the open edge, falling to zero at
  `width_cells`.

`viscosity` is bounded by explicit horizontal-diffusion stability: the time step must satisfy
`Δt ≤ Δx² / 4ν`. A value that pushes that bound under the time-stepping config's `max_time_step`
caps the run's time step instead of the CFL doing it, so raise it only alongside that number.

The edges are **not** a field. They come from the setup's `AbstractBoundaryDataConfig` through
`open_edges`, which is where a domain's open boundaries are stated. A setup naming no boundary config
has no open edge, and `model_closure` then returns `base` unchanged.

A restoring sponge (a `Relaxation` forcing over a mask near the boundary) is not available: it needs
a target in the sponge band, and the prepared exterior state exists only at the boundary row —
`boundary_series` returns reduced `FieldTimeSeries`, one cell thick.
"""
struct BoundarySponge{C} <: AbstractClosureConfig
    base::C
    width_cells::Int
    viscosity::Float64
    diffusivity::Float64
end

BoundarySponge(; base, width_cells, viscosity, diffusivity) =
    BoundarySponge(base, Int(width_cells), Float64(viscosity), Float64(diffusivity))

"""
    sponge_ramp(distance_cells, width_cells)

The sponge's shape: one at the open edge, zero at `width_cells` and beyond.

Squared rather than linear so the derivative vanishes at the inner end too. A ramp that reaches zero
with a kink is itself a discontinuity in the momentum equation, which is the sort of thing an open
boundary reflects off.

Called inside a kernel, so: no branches, and a literal zero in the `max`.
"""
@inline sponge_ramp(distance_cells, width_cells) = max(0, 1 - distance_cells / width_cells)^2

"""
    sponge_strength(λ, φ, parameters)

How strong the sponge is at one point, as a fraction of its edge value: the largest ramp over the
four lateral edges.

Each edge contributes `on * ramp(distance)`, where `on` is 1.0 for an open edge and 0.0 for a closed
one — a multiplier rather than a branch, so the four edges are one straight-line expression whatever
subset the setup opened. Distances are in cells, which is what makes one `width_cells` mean the same
thing on both axes of a grid whose degrees are not square.
"""
@inline function sponge_strength(λ, φ, p)
    south = p.south * sponge_ramp((φ - p.φ_south) / p.Δφ, p.width)
    north = p.north * sponge_ramp((p.φ_north - φ) / p.Δφ, p.width)
    west = p.west * sponge_ramp((λ - p.λ_west) / p.Δλ, p.width)
    east = p.east * sponge_ramp((p.λ_east - λ) / p.Δλ, p.width)
    return max(max(south, north), max(west, east))
end

"""
    sponge_viscosity(i, j, k, grid, ℓx, ℓy, ℓz, clock, fields, p)
    sponge_diffusivity(i, j, k, grid, ℓx, ℓy, ℓz, clock, fields, p)

The sponge's `ν` and `κ` at one node, in Oceananigans' **discrete** diffusivity form.

Discrete form is required: `ScalarDiffusivity` only threads `parameters` through when
`discrete_form = true`. With `discrete_form = false` it calls the function as `ν(λ, φ, z, t)` and
silently drops `parameters`, so on a GPU the missing method surfaces as an `InvalidIRError` from a
frame elsewhere in the tendency kernel.

`ℓx, ℓy, ℓz` are the location Oceananigans wants the coefficient at, which differs between the
viscosity's four staggered flavours; `node` is what turns them into coordinates. The vertical node
is unused — the sponge is a horizontal ramp at every depth.
"""
@inline function sponge_viscosity(i, j, k, grid, ℓx, ℓy, ℓz, clock, fields, p)
    λ, φ, _ = node(i, j, k, grid, ℓx, ℓy, ℓz)
    return p.ν * sponge_strength(λ, φ, p)
end

@inline function sponge_diffusivity(i, j, k, grid, ℓx, ℓy, ℓz, clock, fields, p)
    λ, φ, _ = node(i, j, k, grid, ℓx, ℓy, ℓz)
    return p.κ * sponge_strength(λ, φ, p)
end

"""
    sponge_parameters(config::BoundarySponge, grid, edges)

The `NamedTuple` the two coefficient functions read: the domain's extent, its cell size, the ramp
width, the two coefficients, and one `1.0`/`0.0` multiplier per lateral edge.

Every entry is the grid's own `eltype`, including the edge switches, so the tuple is concretely
typed and the kernel branch-free without ever mixing in `Float64` alongside `Float32` field data.
The cell sizes are the nominal `Δλ` and `Δφ` of the underlying grid, which is what `width_cells`
counts.
"""
function sponge_parameters(config::BoundarySponge, grid, edges)
    FT = eltype(grid)
    λ_west, λ_east = x_domain(grid)
    φ_south, φ_north = y_domain(grid)
    Nx, Ny, _ = size(grid)

    return (;
        λ_west = FT(λ_west),
        λ_east = FT(λ_east),
        φ_south = FT(φ_south),
        φ_north = FT(φ_north),
        Δλ = FT(λ_east - λ_west) / Nx,
        Δφ = FT(φ_north - φ_south) / Ny,
        width = FT(config.width_cells),
        ν = convert(FT, config.viscosity),
        κ = convert(FT, config.diffusivity),
        south = (:south in edges) * one(FT),
        north = (:north in edges) * one(FT),
        west = (:west in edges) * one(FT),
        east = (:east in edges) * one(FT),
    )
end

"""
    model_closure(config::BoundarySponge, grid, boundary_data_config, river_columns)

Append the sponge to `config.base`, or return `base` unchanged when the domain has no open edge.

The sponge is a `HorizontalScalarDiffusivity` whose `ν` and `κ` are functions of the grid's own
coordinates, so it needs no field, no allocation and no architecture — the same function runs on CPU
and GPU. `discrete_form = true` because that is the only form `ScalarDiffusivity` passes
`parameters` to; see `sponge_viscosity`.
"""
function model_closure(config::BoundarySponge, grid, boundary_data_config, river_columns)
    edges = open_edges(boundary_data_config)
    isempty(edges) && return config.base

    parameters = sponge_parameters(config, grid, edges)
    sponge = HorizontalScalarDiffusivity(;
        ν = sponge_viscosity,
        κ = sponge_diffusivity,
        discrete_form = true,
        parameters = parameters,
    )

    return (closure_tuple(config.base)..., sponge)
end

"""
    closure_tuple(closure)

`closure` as a tuple, so a base that is a single closure and a base that is already a tuple append
the same way.
"""
closure_tuple(closure::Tuple) = closure
closure_tuple(closure) = (closure,)

"""
    RiverMouthMixing(; base, diffusivity, mixing_depth)

A closure config adding a vertical diffusivity over the top of every column a river enters through,
on top of `base`.

A river's water enters through the surface of its columns, into the top cell alone, so a large
river can hold that cell near fresh while the cell below it stays salt: a one-metre plume the
closure in `base` has no reason to mix down, since it is as stable as stratification gets. This is
NumericalEarth's own answer to the same problem, `river_mouth_vertical_diffusivity`, given the
columns `add_rivers` placed rather than NumericalEarth's routing — the plume is mixed into the top
`mixing_depth` metres at `diffusivity`, and nothing outside the river columns changes.

Opt-in, and a tuning choice: no setup needs it to run, and extra mixing at the mouths is a statement
about what the plume does that the run should earn.

# Fields
- `base`: the closure, closure tuple, or closure config it is added to. A closure config is
  resolved first, so `RiverMouthMixing(base = BoundarySponge(...), ...)` adds both.
- `diffusivity`: m² s⁻¹, applied over the mixed depth of every river column.
- `mixing_depth`: m below the surface; a cell whose centre is shallower is mixed.
"""
struct RiverMouthMixing{B} <: AbstractClosureConfig
    base::B
    diffusivity::Float64
    mixing_depth::Float64
end

RiverMouthMixing(; base, diffusivity, mixing_depth) =
    RiverMouthMixing(base, Float64(diffusivity), Float64(mixing_depth))

"""
    model_closure(config::RiverMouthMixing, grid, boundary_data_config, river_columns)

`config.base`'s closure with NumericalEarth's `river_mouth_vertical_diffusivity` appended over
`river_columns`. An error for a setup with no rivers, which has no columns to mix.
"""
function model_closure(config::RiverMouthMixing, grid, boundary_data_config, river_columns)
    isnothing(river_columns) && error(
        "RiverMouthMixing mixes the columns the rivers enter through, but this setup names no " *
        "rivers. Name a `river_config` on the `FjordConfig`, or drop RiverMouthMixing.",
    )

    base = model_closure(config.base, grid, boundary_data_config, river_columns)
    mixing = NumericalEarth.river_mouth_vertical_diffusivity(
        grid,
        (; rivers = river_columns);
        river_mouth_diffusivity = config.diffusivity,
        river_mouth_mixing_depth = config.mixing_depth,
    )

    return (closure_tuple(base)..., mixing)
end
