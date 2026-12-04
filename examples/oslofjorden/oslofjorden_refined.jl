# The `oslofjorden.jl` setup on a grid refined to 40 m over the Drøbak and Svelvik sills, with 4 m
# levels from 14.5 to 130.5 m, so the dense inflows over the sills can run down the slopes beyond
# them as a bottom current instead of overturning the next column (KNOWN_ISSUES.md, README.md).
#
# Everything else is `oslofjorden.jl`'s but the run's period. Its downloads are read from its data
# root, over the same box and period; the prepared files, the NVE caches and the initial state's
# downloads, for this file's own start, go to this file's root (`docs/setups.md`, Paths). So the
# steps to run for this file are `prepare_bathymetry`, `download_initial_state`,
# `prepare_initial_state`, `add_rivers`, `prepare_boundary_data` and `prepare_atmosphere`, with
# `oslofjorden` staged on a cloud VM (`--stage oslofjorden --stage-all`, gcp/README.md).

using FjordSim
using Oceananigans: CATKEVerticalDiffusivity
using Oceananigans.Operators: Δx, Δy
using Oceananigans.TurbulenceClosures: HorizontalScalarBiharmonicDiffusivity

"""
    grid_scaled_viscosity(i, j, k, grid, ℓx, ℓy, ℓz, clock, fields, p)

A biharmonic viscosity of `p.ν` on cells of `p.spacing` metres, scaled by the fourth power of the
cell's shorter side: the grid-scale mode is damped at the same rate on every cell, and the explicit
step stays stable on the refined ones, where `p.ν` itself would limit it to a few seconds.
Oceananigans' discrete form, as `Simulations.sponge_viscosity`.
"""
@inline function grid_scaled_viscosity(i, j, k, grid, ℓx, ℓy, ℓz, clock, fields, p)
    Δ = min(Δx(i, j, k, grid, ℓx, ℓy, ℓz), Δy(i, j, k, grid, ℓx, ℓy, ℓz))
    return p.ν * (Δ / p.spacing)^4
end

# `include` evaluates `oslofjorden.jl` afresh, so changing its configs changes nothing shared. It
# also defines `FT`, used below.
base = include("oslofjorden.jl")
shared_root = fjord_data_root("oslofjorden")
data_root = fjord_data_root("oslofjorden_refined")

# A 1 m surface cell stretched to 4 m levels from 14.5 to 130.5 m, so a 40 m cell on the sills'
# slopes drops at most about one level (README.md), then growing by 1.2 a level to the deepest
# sounding.
z_faces = vcat(
    [-467.0, -407.0, -357.0, -315.4, -280.7, -251.8, -227.7, -207.6, -190.8, -176.9, -165.3, -155.6,
     -147.5, -140.8, -135.2],
    range(-130.5, -18.5; step = 4),
    [-14.5, -10.8, -7.9, -5.5, -3.7, -2.2, -1.0, 0.0],
)
# `oslofjorden.jl`'s cells, outside the sills.
spacing = 160.0

grid = RefinedGrid(
    halo       = (7, 7, 7),
    longitude  = (10.00, 11.20),
    latitude   = (58.95, 59.93),
    z_faces    = z_faces,
    spacing    = spacing,
    # 538 × 900 cells.
    refinements = [
        # Drøbak: the crest, the hole at Hm4 and the descent to the western channel.
        Refinement(longitude = (10.595, 10.632), latitude = (59.650, 59.695), spacing = 40.0),
        # Svelvik: the sill, its one-cell channel and the descent into the Drammensfjord.
        Refinement(longitude = (10.400, 10.440), latitude = (59.585, 59.630), spacing = 40.0),
    ],
    growth     = 1.08,
    float_type = FT,
)

bathymetry = base.bathymetry_config
bathymetry.data_root = data_root
bathymetry.geodatabase_file = joinpath(shared_root, bathymetry.geodatabase_file)
# A 20 m native grid, two samples across each refined cell.
bathymetry.raw_resolution_factor = 2

# The run covers the inflows of January and February 2026 (KNOWN_ISSUES.md), from a fresh state
# that has settled before the first one on 4 January.
start_date = DateTime(2025, 12, 15)
stop_date = DateTime(2026, 3, 1)

# `oslofjorden.jl`'s initial state on this run's start, its NorKyst day and casts in this file's
# root: a cast download rewrites its whole directory.
base_initial_state = base.initial_state_config
initial_source = base_initial_state.source
initial_source.data_root = data_root
initial_source.start_date = start_date
base_casts = base_initial_state.casts
initial_state = SalinityCappedInitialState(
    CastCorrectedInitialState(
        initial_source,
        VannmiljoObservations(
            data_root        = data_root,
            output_directory = base_casts.output_directory,
            start_date       = start_date - base_initial_state.maximum_cast_offset,
            stop_date        = start_date + base_initial_state.maximum_cast_offset,
            contractors      = base_casts.contractors,
            stations         = base_casts.stations,
        ),
        base_initial_state.maximum_cast_offset,
        base_initial_state.deep_only,
    ),
    # The 800 m parent's saltiest water at 200 m in the box on the start day (README.md).
    35.3,
)

rivers = base.river_config
rivers.data_root = data_root

# The Norkyst-v3 config inside `TideCorrectedBoundaries`, inside `FerryBoxCorrectedBoundaries`, whose
# FerryBox directory is already `oslofjorden.jl`'s.
boundaries = base.boundary_data_config
boundary_source = boundaries.source.source
boundary_source.data_root = data_root
boundary_source.output_directory = joinpath(shared_root, boundary_source.output_directory)

atmosphere = base.atmosphere_config
atmosphere.data_root = data_root
atmosphere.output_directory = joinpath(shared_root, atmosphere.output_directory)

base_model = base.model_config
base_sponge = base_model.closure
model = CoupledHydrostaticModel(
    buoyancy           = base_model.buoyancy,
    closure            = BoundarySponge(
        base = (
            only(filter(c -> c isa CATKEVerticalDiffusivity, base_sponge.base)),
            # `oslofjorden.jl`'s 9.4e3 on its 160 m cells, scaled to each cell.
            HorizontalScalarBiharmonicDiffusivity(
                FT;
                ν = grid_scaled_viscosity,
                discrete_form = true,
                parameters = (ν = FT(9.4e3), spacing = FT(spacing)),
                κ = 0,
            ),
        ),
        width_cells = base_sponge.width_cells,
        viscosity   = base_sponge.viscosity,
        diffusivity = base_sponge.diffusivity,
    ),
    tracer_advection   = base_model.tracer_advection,
    momentum_advection = base_model.momentum_advection,
    tracers            = base_model.tracers,
    coriolis           = base_model.coriolis,
    sea_ice            = base_model.sea_ice,
    radiative_forcing  = base_model.radiative_forcing,
    free_surface       = base_model.free_surface,
    extra_kwargs       = base_model.extra_kwargs,
)

base_run = base.run_config
refined_run = RunConfig(
    results_root       = fjord_results_root("oslofjorden_refined"),
    architecture       = base_run.architecture,
    writers            = base_run.writers,
    # No downslope flow: the refined slopes are to carry the inflow themselves.
    callbacks          = Tuple(filter(c -> !(c isa DownslopeFlowWithStateUpdate), base_run.callbacks)),
    time_stepping      = base_run.time_stepping,
    initial_conditions = FromInitialState(),
    start_date         = start_date,
    stop_date          = stop_date,
    loops              = 1,
    pickup             = false,
)

FjordConfig(
    grid_config                = grid,
    bathymetry_config          = bathymetry,
    initial_state_config       = initial_state,
    river_config               = rivers,
    boundary_data_config       = boundaries,
    atmosphere_config          = atmosphere,
    model_config               = model,
    boundary_condition_configs = base.boundary_condition_configs,
    run_config                 = refined_run,
    observation_configs        = base.observation_configs,
    validation_config          = base.validation_config,
)
