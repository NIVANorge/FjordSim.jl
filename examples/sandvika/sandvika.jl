# Sandvika: the inner Oslofjord west of Fornebu (10.45-10.62°E, 59.82-59.91°N) on 50 m cells, with
# Sandvikfjorden, Holmenfjorden, Bærumsbassenget and the northern end of Vestfjorden. A NorKyst-800m
# initial state, hourly NorKyst-800m data on the open southern and eastern edges, NVE rivers, NORA3
# atmosphere, run from 1 January 2024 to 1 October 2025.
#
# # Preparing and running it locally
#
#   julia --project -m FjordSim prepare_bathymetry     --config examples/sandvika/sandvika.jl
#   julia --project -m FjordSim download_observations  --config examples/sandvika/sandvika.jl
#   julia --project -m FjordSim download_initial_state --config examples/sandvika/sandvika.jl
#   julia --project -m FjordSim prepare_initial_state  --config examples/sandvika/sandvika.jl
#   julia --project -m FjordSim add_rivers             --config examples/sandvika/sandvika.jl
#   julia --project -m FjordSim download_boundary_data --config examples/sandvika/sandvika.jl
#   julia --project -m FjordSim prepare_boundary_data  --config examples/sandvika/sandvika.jl
#   julia --project -m FjordSim download_atmosphere    --config examples/sandvika/sandvika.jl
#   julia --project -m FjordSim prepare_atmosphere     --config examples/sandvika/sandvika.jl
#   julia --project -m FjordSim run_simulation         --config examples/sandvika/sandvika.jl   # needs a GPU
#   julia --project -m FjordSim validate_simulation    --config examples/sandvika/sandvika.jl
#
# `add_rivers` needs `NVE_API_KEY` (free at https://hydapi.nve.no/Users), and
# `download_observations` needs `VANNMILJO_API_KEY`. `prepare_bathymetry`
# downloads the national Geonorge FileGDB (4.5 GB) if it is missing. Data goes to
# `~/FjordSim_data/sandvika/`, and results to `~/FjordSim_results/sandvika/`.
#
# # Settle these after `prepare_bathymetry`, before the rest
#
# Both were read from `bathymetry.nc`. If either changes, re-run every prepare step after
# `prepare_bathymetry`.
#
# 1. **`z_faces`.** The deepest model cell is 95.1 m, in Vestfjorden on the southern edge. The deepest
#    face, -96.6 m, is below it.
# 2. **`open_edges`.** The southern edge is wet for 158 of its 190 cells and the eastern edge for 125
#    of its 200. The western and northern edges are dry.
#
# # What follows `examples/oslofjorden/oslofjorden.jl`, and what does not
#
# The physics is `oslofjorden.jl`'s, scaled to this grid: bounded WENO for salinity, CATKE's
# `minimum_tke` at 7e-7, the biharmonic tracer diffusivity κ at 0, 5.06 m levels below 41 m, and
# the downslope flow. Each is argued beside its value. The boundary tide correction does not carry over: it is fitted
# to the Norkyst-v3 hindcast at Viker, while this box reads the operational NorKyst-800m and holds
# no tide gauge.

using FjordSim
using Oceananigans
using Oceananigans.Units
using SeawaterPolynomials.TEOS10: TEOS10EquationOfState
using NumericalEarth: FreezingLimitedOceanTemperature
using FjordSim.Observations: VannmiljoObservations
using FjordSim.Validation: ValidationConfig
using Dates: DateTime, Day, Month, Second

data_root = fjord_data_root("sandvika")
FT = Float32
# The hourly NorKyst-800m collection ends on 2025-10-05 on thredds.met.no, so this is the last whole
# month the boundary data covers. Every dataset below is downloaded and prepared for the same period.
start_date = DateTime(2024, 1, 1)
stop_date = DateTime(2025, 10, 1)
# `oslofjorden.jl`'s levels from a 1 m surface cell stretching by 1.25, with 5.06 m levels below
# 41 m. Thick levels let WENO's implicit vertical diffusion, ~|w|Δz, mix basins at several times
# CATKE's κ, so thin levels are wanted in the sill basins of Bærumsbassenget and Holmenfjorden.
# The deepest face is the first 5.06 m face below the deepest cell (gate 1 in the header), which
# keeps `grid.Lz`, and with it the barotropic substep through `sqrt(g·Lz)`, to water that exists.
z_faces = vcat(
    range(-96.61, -41.0; length = 12),
    [-32.0, -25.0, -19.0, -14.5, -10.8, -7.9, -5.5, -3.7, -2.2, -1.0, 0.0],
)

FjordConfig(
    grid_config = EvenGrid(
        # 0.000895° by 0.00045°: 50 m by 50 m at 59.87°N, 0.31 times Oslofjord's 160 m. Every
        # coefficient below that depends on grid spacing (Δx² or Δx⁴) is scaled from `oslofjorden.jl`
        # by that factor, not copied.
        size      = (190, 200, length(z_faces) - 1),
        halo      = (7, 7, 7),
        longitude = (10.45, 10.62),
        latitude  = (59.82, 59.91),
        # See beside `z_faces` above. `z_faces` is written into `bathymetry.nc` and
        # `simulation_grid` reads the file, so a change here needs `prepare_bathymetry` re-run.
        z_faces   = z_faces,
        float_type = FT,
    ),
    bathymetry_config = DybdedataConfig(
        data_root             = data_root,
        output_file           = "bathymetry.nc",
        plot_file             = "bathymetry.png",
        raw_resolution_factor = 4,
        padding_cells         = 2,
        include_contours      = false,
        contour_stride        = 10,
        interpolation_passes  = 1,
        major_basins          = 1,
        # 5 m rather than 2, keeping out the 2-3 m cells that overheat (see CATKE below).
        minimum_depth         = 5.0,
        # Off. The coast runs into the eastern open edge, which is land for its northern 38 %, and
        # the stage floods outwards from the water along the whole edge band. It would advance the
        # coastline up that band.
        open_boundary_land_cells = 0,
        max_island_cells      = 6,
        close_narrow_passages = true,
        spike_ratio           = 0.5,
        # Rounds each bottom thinner than half its layer up to the face above, rather than 0.2, the
        # `PartialCellBottom` floor: thinner bottom cells take a tracer flux badly and overshoot.
        minimum_cell_fraction = 0.5,
        # 0.4 rather than Oslofjord's 0.5, as on the Moro setup: upslope w in the thin levels over
        # the steepest slopes limits the time step. Compare `bathymetry.png` with the raw soundings
        # before trusting it.
        max_slope_factor      = 0.4,
        preserve_sills        = true,
        # One-column pits and dead-end trenches, many of them single deeper columns in the flat
        # 5 m shelves `minimum_depth` makes. WENO falls back to an unbounded centred scheme in them.
        raise_bottom_pockets  = true,
        # Both open edges cut across Vestfjorden's slopes, where an edge column can reach a level the
        # column inside it does not. The radiation condition stops acting on such a face.
        raise_boundary_pockets = true,
        geonorge_cache        = true,
        regrid_cache          = false,
    ),
    # One NorKyst daily mean, the day `start_date` falls in, for `FromInitialState()` below.
    initial_state_config = NorKystInitialStateConfig(
        data_root        = data_root,
        output_directory = "norkyst_initial",
        output_file      = "initial_state.nc",
        parameters       = ["temperature", "salinity", "u_eastward", "v_northward"],
        start_date       = start_date,
    ),
    river_config = NVERiversConfig(
        data_root   = data_root,
        output_file = "rivers_nve.nc",
        plot_file   = "rivers_nve.png",
        start_date  = start_date,
        stop_date   = stop_date,
        # Mouths are discovered from NVE's ELVIS network and REGINE catchments. Sandvikselva is the
        # only one this size in the box; Lysakerelva's mouth is east of it.
        minimum_discharge = 0.5,
        # The vertical Courant bound on the 1 m top cell, as on `oslofjorden`: 1 mm/s is
        # w·Δt/Δz = 0.18 at the 3-minute `max_time_step`. A 50 m column then takes 2.5 m³/s, so
        # the larger rivers spread over several columns; the log of `add_rivers` states how many.
        maximum_inflow_velocity = 1.0e-3,
        # Cells out from a mouth on land to look for a coastal water cell.
        search_radius = 10,
        # Sandvikselva's gauge, as in `oslofjorden.jl`. `add_rivers` needs at least one
        # temperature record.
        outlets = [
            NVERiver(
                vassdragsnr = "008.A2", name = "Sandvikselva",
                discharge_station = "8.2.0", temperature_station = "8.2.0",
            ),
        ],
    ),
    boundary_data_config = NorKystBoundaryDataConfig(
        data_root        = data_root,
        output_directory = "norkyst_hourly",
        output_file      = "boundaries.nc",
        plot_file        = "boundaries.png",
        # Vestfjorden on the south, and the water towards Fornebu and Oslo on the east. The
        # bounding box of the two edge bands is the whole domain, so the hourly download covers all
        # of it.
        open_edges       = (:south, :east),
        margin           = 0.05,
        architecture     = :auto,
        parameters       = [
            "temperature", "salinity", "u_eastward", "v_northward", "zeta", "ubar", "vbar",
        ],
        start_date       = start_date,
        stop_date        = stop_date,
    ),
    atmosphere_config = NORA3Config(
        data_root        = data_root,
        output_directory = "nora3",
        output_file      = "atmosphere.nc",
        plot_file        = "atmosphere.png",
        resolution       = 0.02,
        padding          = 0.1,
        start_date       = start_date,
        stop_date        = stop_date,
        # Snow counts as rain: the water does not supply the heat that melts it.
        snowfall         = false,
    ),
    model_config = CoupledHydrostaticModel(
        buoyancy           = SeawaterBuoyancy(FT, equation_of_state = TEOS10EquationOfState(FT)),
        closure            = BoundarySponge(
            base = (
                # The floor sets a background κ = 0.098·e_min/N wherever CATKE's own `e` is
                # weaker. Oceananigans' default of 1e-9 gives a κ below molecular heat diffusion,
                # so it means no background mixing at all. The floor matters most in the sill
                # basins of Bærumsbassenget and Holmenfjorden.
                #
                # 7e-7, as in `oslofjorden.jl`: a larger floor mixes the water columns towards
                # uniform and freshens the sill basins, while 7e-7 keeps summer heat from reaching
                # too deep. Cells 2-3 m deep overheat at this floor, which `minimum_depth = 5.0`
                # keeps out of this box. See `examples/oslofjorden/README.md`.
                CATKEVerticalDiffusivity(FT; minimum_tke = 7e-7),
                # Oslofjord's ν = 9.4e3 m⁴ s⁻¹ scaled by (50/160)⁴. That keeps the same damping
                # times, about 72 min for the 2Δx mode. The explicit limit Δt ≤ Δx⁴/32ν₄ is
                # 2200 s.
                #
                # κ is 0, as in `examples/oslofjorden/oslofjorden.jl`: a nonzero biharmonic κ
                # overshoots at fronts and leaves wet cells below 0 g/kg.
                HorizontalScalarBiharmonicDiffusivity(FT; ν = 90, κ = 0),
            ),
            # 8 cells, 400 m, against Oslofjord's 20 cells (3.2 km).
            width_cells = 8,
            # Oslofjord's 20 and 10 scaled by (50/160)², which keeps its damping time per cell.
            # Explicit-diffusion stability Δt ≤ Δx²/4ν is then about 320 s.
            viscosity   = 2.0,
            diffusivity = 1.0,
        ),
        # Salinity bounded, as in `examples/oslofjorden/oslofjorden.jl`. Plain WENO drove
        # salinity below TEOS10's -32 psu floor beside a large river entering shallow
        # columns, and Sandvikselva enters a shallow bay. A NamedTuple has to name
        # `e`, or CATKE's TKE falls back to `Centered()`.
        #
        # T and S upwinded horizontally around the river mouths, as on the Moro setup, where WENO
        # across a mouth's fresh front overshoots the range of the source waters.
        # Three cells is WENO5's stencil, so no face outside reconstructs across a river column.
        tracer_advection   = (
            T = RiverMouthAdvection(interior = WENO(FT), width_cells = 3, narrow_cells = false),
            S = RiverMouthAdvection(interior = WENO(FT; bounds = (0, 40)), width_cells = 3, narrow_cells = false),
            e = WENO(FT),
        ),
        momentum_advection = WENOVectorInvariant(FT),
        tracers            = (:T, :S),
        coriolis           = HydrostaticSphericalCoriolis(FT),
        sea_ice            = FreezingLimitedOceanTemperature(FT),
        # All of the shortwave heats the top cell.
        radiative_forcing  = nothing,
        free_surface       = SplitExplicitFreeSurfaceConfig(cfl = 0.7),
        extra_kwargs       = (;),
    ),
    boundary_condition_configs = (
        AirSeaFluxes(),
        QuadraticBottomDrag(coefficient = 0.003),
        # Marchesiello et al. (2001): nudge hard on inflow, radiate on outflow. Oslofjord's
        # timescales, applied to every open edge.
        OpenLateralBoundaryFromData(
            inflow_timescale  = 3hours,
            outflow_timescale = 360days,
        ),
    ),
    run_config = RunConfig(
        results_root       = fjord_results_root("sandvika"),
        architecture       = :auto,
        writers = (
            # Daily. One record of these five fields is at most 17 MB uncompressed, so 639 days is
            # at most 11 GB.
            SnapshotWriter(
                name               = :ocean,
                output_file        = "snapshots_ocean.nc",
                variables          = (:T, :S, :u, :v, :e),
                interval           = 1day,
                split_times        = Float64[],
                overwrite_existing = true,
            ),
            # The top level of T, S, u and v, and `η`, hourly for the tide, one file per month:
            # about 12 GB over the run.
            SurfaceSnapshotWriter(
                name               = :surface,
                output_file        = "snapshots_surface.jld2",
                variables          = (:η, :T, :S, :u, :v),
                depth              = 0,
                interval           = 1hour,
                split_times        = [(DateTime(2024, 1, 1) + Month(month) - DateTime(2024, 1, 1)) /
                                      Second(1) for month in 1:20],
                overwrite_existing = true,
            ),
            CheckpointWriter(interval = 12hours, cleanup = true),
        ),
        callbacks = (
            ProgressCallback(name = :progress, interval = 1hour, report = progress),
            # Dense water off a step goes down the slope to its own level, as on `oslofjorden.jl`,
            # rather than overturning the deeper column beside it, on the slopes into
            # Bærumsbassenget and Holmenfjorden. CATKE's state is recomputed after it.
            DownslopeFlowWithStateUpdate(
                DownslopeFlow(name = :downslope, tracers = (:T, :S), friction_timescale = 1000),
            ),
        ),
        # The advective CFL limits Δt here, not `max_time_step`: about 15 s at 1 m/s on 50 m cells.
        time_stepping = AdaptiveTimeStep(
            initial_time_step    = 1second,
            cfl                  = 0.3,
            max_time_step        = 3minutes,
            max_time_step_change = 1.01,
        ),
        # The NorKyst daily mean of `start_date`: T, S, u and v.
        initial_conditions = FromInitialState(),
        start_date         = start_date,
        stop_date          = stop_date,
        loops              = 1,
        pickup             = false,
    ),
    # Every CTD cast Vannmiljø holds in the box, each location under its own code. No station
    # writer records them, so `validate_simulation` scores them from the daily snapshots.
    observation_configs = (
        VannmiljoObservations(
            data_root        = data_root,
            output_directory = joinpath("observations", "vannmiljo"),
            start_date       = start_date,
            stop_date        = stop_date,
        ),
    ),
    # The domain statistics come from the snapshots alone, so they are written with or without casts.
    # The first month is the adjustment from the initial state. Below -1 °C is colder than the
    # freezing clamp allows; above 36 g/kg saltier than any inflowing water.
    validation_config = ValidationConfig(
        spin_up          = Day(31),
        depth_bands      = [(0, 5), (5, 20), (20, 50), (50, Inf)],
        station_groups   = Pair{String,Vector{String}}[],
        search_radius    = 3,
        plausible_ranges = Dict("T" => (-1.0, 25.0), "S" => (0.0, 36.0)),
        stratification   = ("S", 1.0, 25.0),
    ),
)
