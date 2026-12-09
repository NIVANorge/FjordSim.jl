# The Drøbak sill at 10 m and 2 m levels, nested in `oslofjorden.jl`: whether resolving the slope
# carries the dense inflow over the crest down into the basins north of it. The open boundaries and
# the initial state come from an `oslofjorden.jl` run that wrote the `drobak_nest` section.

# `include` evaluates `oslofjorden.jl` afresh, so changing its configs changes nothing shared. It
# also defines `FT` and the stations used below.
parent_setup = include("oslofjorden.jl")
shared_root = fjord_data_root("oslofjorden")
data_root = fjord_data_root("drobak")

# The parent run's launch tag, the timestamp in its file names. Its files are copied into `parent/`
# in this setup's data directory, as a job here stages no other fjord's results (README.md).
PARENT_RUN_TAG = "20261209T121620"

start_date = DateTime(2026, 1, 1)
stop_date = DateTime(2026, 1, 16)
# 1 m to 4 m, 2 m to 130 m, so a 10 m cell on a 0.2 slope drops one level; then stretched to below
# the Drøbak Sound's 174 m.
z_faces = vcat(
    [-210.0, -195.0, -180.0, -166.0, -154.0, -144.0, -136.0],
    range(-130.0, -4.0; step = 2),
    [-3.0, -2.0, -1.0, 0.0],
)

bathymetry = parent_setup.bathymetry_config
bathymetry.data_root = data_root
bathymetry.geodatabase_file = joinpath(shared_root, bathymetry.geodatabase_file)
# The soundings are 60-150 m apart, so a native grid finer than the cells adds nothing.
bathymetry.raw_resolution_factor = 1
bathymetry.padding_cells = 20
# The contours carry the slopes between the soundings.
bathymetry.include_contours = true
bathymetry.contour_stride = 1
# The gradient limit replaces the slope factor: one level per cell (above).
bathymetry.max_slope_factor = 0.0
bathymetry.max_bottom_gradient = 0.2

atmosphere = parent_setup.atmosphere_config
atmosphere.data_root = data_root
# The parent's download covers this domain.
atmosphere.output_directory = joinpath(shared_root, atmosphere.output_directory)
atmosphere.start_date = start_date
atmosphere.stop_date = stop_date

FjordConfig(
    grid_config = EvenGrid(
        # 10 m both ways at 59.675°N.
        size       = (478, 667, length(z_faces) - 1),
        halo       = (7, 7, 7),
        longitude  = (10.565, 10.650),
        latitude   = (59.645, 59.705),
        z_faces    = z_faces,
        float_type = FT,
    ),
    bathymetry_config = bathymetry,
    initial_state_config = ParentRunInitialStateConfig(
        data_root        = data_root,
        output_directory = "parent_initial",
        output_file      = "initial_state.nc",
        # The part holding `start_date`; the parent's parts are a month each from 15 December.
        snapshot_files   = [joinpath("parent", "snapshots_ocean_$(PARENT_RUN_TAG)_part1.nc")],
        margin           = 0.02,
        parameters       = ["T", "S", "u", "v"],
        start_date       = start_date,
    ),
    # The east edge is land.
    boundary_data_config = ParentRunBoundaryDataConfig(
        data_root        = data_root,
        output_directory = "parent_boundary",
        output_file      = "boundaries.nc",
        plot_file        = "boundaries.png",
        open_edges       = [:south, :north, :west],
        architecture     = :auto,
        section_file     = joinpath("parent", "stations_drobak_nest_$(PARENT_RUN_TAG).nc"),
        parameters       = ["T", "S", "u", "v", "eta", "ubar", "vbar"],
        start_date       = start_date,
        stop_date        = stop_date,
    ),
    atmosphere_config = atmosphere,
    model_config = CoupledHydrostaticModel(
        buoyancy           = SeawaterBuoyancy(FT, equation_of_state = TEOS10EquationOfState(FT)),
        closure            = BoundarySponge(
            base = (
                CATKEVerticalDiffusivity(FT; minimum_tke = 7e-7),
                # The parent's 9.4e3 scaled by (10/160)⁴: the 2Δx mode damped in the same 72 min.
                HorizontalScalarBiharmonicDiffusivity(FT; ν = 0.14, κ = 0),
            ),
            width_cells = 20,
            # The parent's 20 and 10 scaled by (10/160)².
            viscosity   = 0.078,
            diffusivity = 0.039,
        ),
        # The parent's schemes, without its river mouths.
        tracer_advection   = (
            T = SurfaceLayerAdvection(
                surface = WENO(FT; minimum_buffer_upwind_order = 1),
                interior = WENO(FT),
                surface_levels = 4,
            ),
            S = WENO(FT; bounds = (0, 40)),
            e = WENO(FT; minimum_buffer_upwind_order = 1),
        ),
        momentum_advection = WENOVectorInvariant(FT),
        tracers            = (:T, :S),
        coriolis           = HydrostaticSphericalCoriolis(FT),
        sea_ice            = FreezingLimitedOceanTemperature(FT),
        radiative_forcing  = TwoColorRadiationConfig(
            first_color_fraction = 0.58,
            first_decay_scale    = 0.35,
            second_decay_scale   = 3.0,
        ),
        free_surface       = SplitExplicitFreeSurfaceConfig(cfl = 0.7),
        extra_kwargs       = (;),
    ),
    boundary_condition_configs = (
        AirSeaFluxes(),
        QuadraticBottomDrag(coefficient = 0.003),
        OpenLateralBoundaryFromData(
            inflow_timescale  = 3hours,
            outflow_timescale = 360days,
        ),
    ),
    run_config = RunConfig(
        results_root       = fjord_results_root("drobak"),
        architecture       = :auto,
        writers = (
            SnapshotWriter(
                name               = :ocean,
                output_file        = "snapshots_ocean.nc",
                variables          = (:T, :S, :u, :v, :e),
                interval           = 1day,
                split_times        = Float64[],
                overwrite_existing = true,
            ),
            FieldStationWriter(
                name               = :tidegauge,
                output_file        = "stations_tidegauge.jld2",
                variables          = (:η,),
                stations           = filter(station -> station.name == "Oscarsborg", OSLOFJORD_TIDE_GAUGES),
                interval           = 1hour,
                overwrite_existing = true,
            ),
            # The parent's `drobak` stations inside this domain, to compare the two runs cell by cell.
            SectionWriter(
                name               = :drobak,
                output_file        = "stations_drobak.nc",
                variables          = (:T, :S, :e, :u, :v, :w),
                stations           = filter(
                    station -> 10.565 < station.longitude < 10.650 && 59.645 < station.latitude < 59.705,
                    vcat(DROBAK_INFLOW_PATH, DROBAK_SILL_BOX),
                ),
                interval           = 1hour,
                overwrite_existing = true,
                search_radius      = 0,
            ),
            CheckpointWriter(interval = 6hours, cleanup = true),
        ),
        # No `DownslopeFlow`: the resolved slope is what is tested.
        callbacks = (
            ProgressCallback(name = :progress, interval = 1hour, report = progress),
        ),
        # The parent's 3 minutes scaled to the cells.
        time_stepping = AdaptiveTimeStep(
            initial_time_step    = 0.1second,
            cfl                  = 0.3,
            max_time_step        = 10second,
            max_time_step_change = 1.01,
        ),
        initial_conditions = FromInitialState(),
        start_date         = start_date,
        stop_date          = stop_date,
        loops              = 1,
        pickup             = false,
    ),
)
