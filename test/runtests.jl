using FjordSim
using FjordSim.Configs: AbstractAtmosphereConfig, AbstractBoundaryDataConfig, AbstractFjordConfig,
    AbstractClosureConfig, AbstractRiverConfig
using FjordSim.Utils: coverage_window
using FjordSim.Grids: domain_grid, open_edges, simulation_grid
using FjordSim.Plotting: plot_boundary_data, plot_path
using FjordSim.Bathymetry: bathymetry_dataset, bathymetry_path, geodatabase_path, regrid_options,
    write_bathymetry_file
using FjordSim.Regridding: interpolation_architecture, ProjectedSourceGrid
using FjordSim.Atmospheres: atmosphere_date_range, atmosphere_directory, atmosphere_path,
    atmosphere_target_axes, atmosphere_variable_names, AtmosphereRecord, fetch_atmosphere,
    MultiYearNORA3, NORA3PrescribedAtmosphere, NORA3PrescribedRadiation, prescribed_atmosphere,
    prescribed_radiation, ProjectedAtmosphereGrid, regrid_atmosphere
using FjordSim.Forcing: forcing_date_range, forcing_directory, forcing_from_file,
    forcing_monthly_filename, forcing_path, forcing_variable_names, regrid_forcing,
    simulation_forcing
using FjordSim.InitialState: initial_state_directory, initial_state_path, regrid_initial_state
using FjordSim.Rivers: place_rivers, river_discharge, river_forcing_path, river_locations,
    river_maximum_inflow_velocity, river_search_radius, river_series
using FjordSim.BoundaryConditions: boundary_condition_sides, model_boundary_conditions,
    top_bottom_boundary_conditions
using FjordSim.AdvectionSchemes: model_tracer_advection, narrow_columns, river_mouth_zone, RiverMouthScheme
using FjordSim.BoundaryData: boundary_data_directory, boundary_data_path, boundary_variable_name,
    boundary_variable_names, regrid_boundary_data
using FjordSim.Simulations: attach_writer!, coupled_model, free_surface, model_biogeochemistry,
    model_closure, model_tracers, results_path, run_tag, run_architecture
using FjordSim.Observations: CsvObservations, KartverketSeaLevel, observation_series,
    observation_stations, observations_directory, ObservationSeries, VannmiljoObservations
using FjordSim.Validation: baroclinic_deviation, depth_average, direction_statistics, harmonic_fit,
    monthly_statistics, quantiles, reconstruct, running_mean, skill_metrics, station_files,
    TIDAL_CONSTITUENTS, tidal_ellipses, TidalConstituent, ValidationConfig
using FjordSim: Rivers
using Dates: Date, DateFormat, DateTime, Day, Hour, Millisecond, Minute, Month, Second
using JLD2
using Test
using ArchGDAL
using NCDatasets
using Oceananigans
using Oceananigans.BoundaryConditions: FluxBoundaryCondition
using Oceananigans.Fields: AbstractField, location
using Oceananigans.ImmersedBoundaries: mask_immersed_field!
using NumericalEarth
import ClimaSeaIce

# Shared stub configs, fixture factories and the run-tag helper. Included at top level because a
# @testset body is a `let` scope, where neither `struct` nor `const` may appear.
include("utilities.jl")

# The dispatch map's generator, in a module of its own so its helpers cannot clash with the suite's.
module DispatchMap
include(joinpath(@__DIR__, "..", "docs", "make_dispatch_map.jl"))
end

@testset "Public interface" begin
    @testset "exports" begin
        # What a setup names, and nothing else: the abstract supertypes, the hooks and the internals
        # are reached through their module, `FjordSim.Rivers.river_series`.
        setup_symbols = [
            :FjordConfig,
            Symbol("@reset"),
            :fjord_config,
            :fjord_data_root,
            :fjord_results_root,
            :prepare_bathymetry,
            :download_observations,
            :download_forcing,
            :prepare_forcing,
            :download_initial_state,
            :prepare_initial_state,
            :add_rivers,
            :download_boundary_data,
            :prepare_boundary_data,
            :download_atmosphere,
            :prepare_atmosphere,
            :build_simulation,
            :run_simulation,
            :validate_simulation,
            :EvenGrid,
            :DybdedataConfig,
            :DepthCap,
            :NVELakeBathymetryConfig,
            :NorKystConfig,
            :NorKystHindcastConfig,
            :NorKystInitialStateConfig,
            :NorKystV3InitialStateConfig,
            :TopazInitialStateConfig,
            :NVERiversConfig,
            :NVERiver,
            :NorKystBoundaryDataConfig,
            :NorKystHindcastBoundaryDataConfig,
            :NorKystV3BoundaryDataConfig,
            :TopazBoundaryDataConfig,
            :NORA3Config,
            :RunConfig,
            :CoupledHydrostaticModel,
            :SplitExplicitFreeSurfaceConfig,
            :SlabSeaIce,
            :TwoColorRadiationConfig,
            :BoundarySponge,
            :RiverMouthMixing,
            :RiverMouthAdvection,
            :SurfaceLayerAdvection,
            :DownslopeFlow,
            :DownslopeFlowWithStateUpdate,
            :SnapshotWriter,
            :FieldSnapshotWriter,
            :SurfaceSnapshotWriter,
            :SeaIceSnapshotWriter,
            :Station,
            :StationWriter,
            :FieldStationWriter,
            :SectionWriter,
            :CheckpointWriter,
            :ProgressCallback,
            :progress,
            :AdaptiveTimeStep,
            :FromForcing,
            :FromInitialState,
            :FromResults,
            :AirSeaFluxes,
            :QuadraticBottomDrag,
            :OpenLateralBoundaryFromData,
        ]

        exported(mod) = filter(sym -> sym !== nameof(mod) && Base.isexported(mod, sym), names(mod))
        @test Set(exported(FjordSim)) == Set(setup_symbols)

        # A submodule exports only what the top level re-exports, so `using FjordSim.Rivers` brings in
        # no more than `using FjordSim` does.
        submodules = filter(names(FjordSim; all = true)) do sym
            isdefined(FjordSim, sym) && getfield(FjordSim, sym) isa Module &&
                parentmodule(getfield(FjordSim, sym)) === FjordSim && sym !== :FjordSim
        end
        @test :Bathymetry in submodules
        for sym in submodules
            @test exported(getfield(FjordSim, sym)) ⊆ setup_symbols
        end

        @test parentmodule(FjordSim.Simulations.coupled_model) === FjordSim.Simulations
    end

    @testset "boundary condition signatures" begin
        mktempdir() do tmp
            # A legacy-format bathymetry file — positive depths, `lat` on the x dimension — since the
            # loader still accepts one, and nothing else here exercises that path.
            bathymetry_file = joinpath(tmp, "bathymetry.nc")
            ds = NCDataset(bathymetry_file, "c")
            defDim(ds, "x", 2)
            defDim(ds, "y", 2)
            defDim(ds, "zf", 3)
            z_faces = defVar(ds, "z_faces", Float64, ("zf",))
            h = defVar(ds, "h", Float64, ("x", "y"))
            lat = defVar(ds, "lat", Float64, ("x",))
            lon = defVar(ds, "lon", Float64, ("y",))
            z_faces[:] = [-20.0, -10.0, 0.0]
            h[:, :] = [10.0 10.0; 10.0 10.0]
            lat[:] = [59.0, 60.0]
            lon[:] = [10.0, 11.0]
            close(ds)

            boundary_conditions =
                @test_nowarn top_bottom_boundary_conditions(;
                    grid = ImmersedBoundaryGrid(bathymetry_file, CPU(), (1, 1, 1)),
                    bottom_drag_coefficient = 0.003,
                )

            # Velocities get a condition at both ends, tracers only at the top. Asserting the condition
            # is not `nothing` subsumes a `haskey`: reaching a field that is not there is an error.
            for name in (:u, :v), side in (:top, :bottom)
                @test !isnothing(getproperty(getproperty(boundary_conditions, name), side))
            end
            for name in (:T, :S)
                @test !isnothing(getproperty(boundary_conditions, name).top)
            end

            # Each velocity also gets a stress on the *immersed* seabed, which is the half that
            # actually acts on a fjord: a `bottom` condition applies at the underlying grid's floor,
            # and `u_quadratic_bottom_drag` reads `Φ.u[i, j, 1]` there. This fixture is itself a case
            # in point — its bottom sits at -10 m with faces at -20, -10 and 0, so level k = 1 is
            # immersed and the `bottom` condition alone would put drag nowhere at all.
            for name in (:u, :v)
                immersed = getproperty(boundary_conditions, name).immersed
                @test immersed isa ImmersedBoundaryCondition
                @test !isnothing(immersed.bottom)
            end

            # The tracer top conditions must carry a freshwater exchange NumericalEarth can read back
            # out of them: `net_fluxes` pulls the volume flux and its heat content straight from the
            # boundary condition, so a bare FluxBoundaryCondition raises a MethodError as soon as the
            # coupled model assembles fluxes.
            extract_freshwater_flux = NumericalEarth.Oceans.extract_freshwater_flux
            for name in (:T, :S)
                condition = getproperty(boundary_conditions, name).top.condition
                @test extract_freshwater_flux(condition) isa AbstractField
            end
            exchange = NumericalEarth.Oceans.freshwater_exchange(boundary_conditions.T.top.condition)
            @test exchange.content_flux isa AbstractField
        end
    end

    @testset "open lateral boundary" begin
        mktempdir() do tmp
            (; grid) = immersed_test_grid(joinpath(tmp, "bathymetry.nc"); size = (2, 3, 2))
            boundaries_config = test_boundaries_config(data_root = tmp)
            write_prepared_boundaries(
                FjordSim.BoundaryData.boundary_data_path(boundaries_config);
                size = (2, 3, 2),
                edges = :south,
                value = (name, index) -> name == "T" ? 6.0f0 : name == "S" ? 30.0f0 : 0.5f0,
            )
            boundaries = FjordSim.BoundaryData.boundary_series(boundaries_config, grid, DateTime(2020, 1, 1))

            # Every part of the state gets its own condition. The barotropic `V` is the row that says
            # the boundary is genuinely open, rather than a wall on the normal velocity with only the
            # tracers opened.
            sides = boundary_condition_sides(
                OpenLateralBoundaryFromData(inflow_timescale = 1day, outflow_timescale = 360days),
                grid, NamedTuple(), boundaries_config, (:T, :S), boundaries,
            )
            @test Set(keys(sides)) == Set((:v, :u, :V, :T, :S))
            for field in (:v, :u, :V, :T, :S)
                @test keys(getproperty(sides, field)) == (:south,)
            end

            # The normal velocity radiates rather than being walled off, and the tracers and the
            # tangential velocity share its scheme.
            @test sides.v.south.classification isa
                  Oceananigans.BoundaryConditions.NormalFlow{<:Oceananigans.BoundaryConditions.NormalRadiation}
            @test sides.T.south.classification isa
                  Oceananigans.BoundaryConditions.Value{<:Oceananigans.BoundaryConditions.NormalRadiation}
            @test sides.u.south.classification isa
                  Oceananigans.BoundaryConditions.Value{<:Oceananigans.BoundaryConditions.NormalRadiation}
            @test sides.v.south.classification.scheme.inflow_timescale == 1day
            @test sides.v.south.classification.scheme.outflow_timescale == 360days

            # The barotropic transport is a Flather condition, and its condition is the series
            # itself for the velocities and tracers — a reduced `FieldTimeSeries` is a boundary
            # condition Oceananigans indexes by the two tangential indices on its own.
            @test sides.V.south.classification isa
                  Oceananigans.BoundaryConditions.NormalFlow{<:Oceananigans.BoundaryConditions.GravityWaveRadiation}
            @test sides.T.south.condition === boundaries.south.T
            @test sides.v.south.condition === boundaries.south.v

            # The stored transport function actually reads the prepared exterior state and turns it
            # into a transport with the model's own column depth — the check that closes the gap
            # between "a scheme is attached" and "it reads the right data".
            clock = (; time = 0.0)
            η = Field{Center,Center,Nothing}(grid)
            transport = sides.V.south.condition
            depth = Oceananigans.Grids.column_depthᶜᶠᵃ(1, 1, grid.Nz + 1, grid, η)
            exterior = transport.func(1, 1, grid, clock, (; η), transport.parameters)
            @test all(isapprox.(exterior, (0.5 * depth, 0.5)))

            # Each edge puts its conditions on the field normal to it, and nowhere else.
            for (edge, normal, tangential, barotropic) in (
                (:north, :v, :u, :V), (:west, :u, :v, :U), (:east, :u, :v, :U),
            )
                edge_config = test_boundaries_config(data_root = tmp, open_edges = edge)
                write_prepared_boundaries(
                    FjordSim.BoundaryData.boundary_data_path(edge_config); size = (2, 3, 2), edges = edge,
                )
                edge_boundaries = FjordSim.BoundaryData.boundary_series(edge_config, grid, DateTime(2020, 1, 1))
                edge_sides = boundary_condition_sides(
                    OpenLateralBoundaryFromData(inflow_timescale = 1day, outflow_timescale = 360days),
                    grid, NamedTuple(), edge_config, (:T,), edge_boundaries,
                )
                @test Set(keys(edge_sides)) == Set((normal, tangential, barotropic, :T))
                @test keys(getproperty(edge_sides, normal)) == (edge,)
                @test keys(getproperty(edge_sides, barotropic)) == (edge,)
            end

            # A bad edge is rejected where it is stated, at construction, rather than surviving as far
            # as a silently empty tuple of conditions.
            @test_throws ArgumentError test_boundaries_config(data_root = tmp, open_edges = :middle)
            # ...and the `Val` fallback behind that check is itself an `ArgumentError` rather than a
            # missing method, which is what makes an out-of-tree caller's mistake legible.
            @test_throws ArgumentError FjordSim.BoundaryData.boundary_along_axis(Val(:middle))
            @test_throws ArgumentError FjordSim.BoundaryConditions.open_normal_velocity_boundary_conditions(
                Val(:middle), boundaries.south, nothing,
            )

            # Several edges at once: a domain in the open ocean opens all four, and every group lands
            # on every side. `u` picks up a normal condition on the west and east and a tangential one
            # on the south and north; each tracer picks up all four.
            all_edges = (:south, :north, :west, :east)
            open_ocean = test_boundaries_config(data_root = tmp, open_edges = all_edges)
            write_prepared_boundaries(
                FjordSim.BoundaryData.boundary_data_path(open_ocean); size = (2, 3, 2), edges = all_edges,
            )
            ocean_series = FjordSim.BoundaryData.boundary_series(open_ocean, grid, DateTime(2020, 1, 1))
            @test Set(keys(ocean_series)) == Set(all_edges)

            ocean_sides = boundary_condition_sides(
                OpenLateralBoundaryFromData(inflow_timescale = 1day, outflow_timescale = 360days),
                grid, NamedTuple(), open_ocean, (:T, :S), ocean_series,
            )
            @test Set(keys(ocean_sides)) == Set((:u, :v, :U, :V, :T, :S))
            for field in (:T, :S, :u, :v)
                @test Set(keys(getproperty(ocean_sides, field))) == Set(all_edges)
            end
            # The barotropic transports carry only the sides they are normal to, which is what pairs
            # Oceananigans' Chapman condition onto each of the four.
            @test Set(keys(ocean_sides.V)) == Set((:south, :north))
            @test Set(keys(ocean_sides.U)) == Set((:west, :east))
        end
    end

    @testset "open lateral boundary without prepared data" begin
        mktempdir() do tmp
            (; grid) = immersed_test_grid(joinpath(tmp, "bathymetry.nc"); size = (2, 3, 2))
            open_boundary =
                OpenLateralBoundaryFromData(inflow_timescale = 1day, outflow_timescale = 360days)

            # The exterior state is data, so a setup naming no boundary dataset is a stated error
            # rather than a boundary that quietly relaxes towards nothing. Two independent statements
            # are missing there — the config that names the edge, and the series read from its file —
            # so each has its own error.
            @test_throws ErrorException boundary_condition_sides(
                open_boundary, grid, NamedTuple(), nothing, (:T, :S), nothing,
            )

            # ...and so is a tracer the prepared file does not carry.
            boundaries_config = test_boundaries_config(data_root = tmp)
            write_prepared_boundaries(
                FjordSim.BoundaryData.boundary_data_path(boundaries_config); size = (2, 3, 2),
            )
            boundaries = FjordSim.BoundaryData.boundary_series(boundaries_config, grid, DateTime(2020, 1, 1))
            @test_throws ErrorException boundary_condition_sides(
                open_boundary, grid, NamedTuple(), nothing, (:T, :not_prepared), boundaries,
            )
            @test_throws ErrorException boundary_condition_sides(
                open_boundary, grid, NamedTuple(), boundaries_config, (:T, :not_prepared), boundaries,
            )
        end
    end

    @testset "boundary sponge" begin
        sponge_ramp = FjordSim.Simulations.sponge_ramp
        sponge_strength = FjordSim.Simulations.sponge_strength
        sponge_parameters = FjordSim.Simulations.sponge_parameters

        # One at the edge, zero at the width, and a vanishing derivative at both ends — a ramp that
        # reached zero with a kink would itself be something the open boundary reflects off.
        @test sponge_ramp(0, 16) == 1
        @test sponge_ramp(4, 16) == 0.75^2
        @test sponge_ramp(16, 16) == 0
        @test sponge_ramp(32, 16) == 0          # clamped, never negative
        @test sponge_ramp(15, 16) < 0.01        # flat as it meets the interior

        base = (VerticalScalarDiffusivity(ν = 1e-4),)
        grid = LatitudeLongitudeGrid(
            CPU();
            size = (10, 20, 2),
            halo = (1, 1, 1),
            longitude = (10.0, 11.0),
            latitude = (59.0, 60.0),
            z = [-10.0, -5.0, 0.0],
        )
        sponge = BoundarySponge(base = base, width_cells = 4, viscosity = 30.0, diffusivity = 15.0)

        parameters = sponge_parameters(sponge, grid, [:south])
        @test parameters.Δφ ≈ 1 / 20
        @test parameters.Δλ ≈ 1 / 10
        @test (parameters.south, parameters.north, parameters.west, parameters.east) ==
              (1.0, 0.0, 0.0, 0.0)
        # Every entry is a Float64, edge switches included, so the tuple stays concretely typed and
        # the kernel has no branch in it.
        @test all(v -> v isa Float64, values(parameters))

        # Only the open edge sponges. The closed ones are switched off by their multiplier, not by
        # a branch, so a point in the far corner is still exactly zero.
        @test sponge_strength(10.5, 59.0, parameters) == 1.0
        @test sponge_strength(10.5, 60.0, parameters) == 0.0
        @test sponge_strength(10.0, 59.5, parameters) == 0.0

        # Opening a second edge is one config change and nothing else: the strength is the largest
        # ramp over the edges, so a corner belongs to whichever it is nearer.
        two = sponge_parameters(sponge, grid, [:south, :west])
        @test sponge_strength(10.0, 59.5, two) == 1.0
        @test sponge_strength(10.0, 59.0, two) == 1.0

        # `model_closure` is the hook, and its fallback is the identity — which is what keeps every
        # setup that names a plain Oceananigans closure working untouched.
        @test model_closure(base, grid, nothing, nothing) === base
        @test model_closure(base[1], grid, nothing, nothing) === base[1]

        # A sponge with no open edge is the base closure, not a base closure plus a zero sponge.
        @test model_closure(sponge, grid, nothing, nothing) === base

        mktempdir() do tmp
            boundaries_config = test_boundaries_config(data_root = tmp)
            built = model_closure(sponge, grid, boundaries_config, nothing)
            @test length(built) == length(base) + 1
            @test built[1:length(base)] == base
            @test last(built) isa Oceananigans.TurbulenceClosures.ScalarDiffusivity

            # A base that is a single closure rather than a tuple appends the same way.
            single = BoundarySponge(
                base = base[1], width_cells = 4, viscosity = 30.0, diffusivity = 15.0,
            )
            @test length(model_closure(single, grid, boundaries_config, nothing)) == 2

            # The coefficient has to be reachable through Oceananigans' *own* dispatch, not just
            # callable. `ScalarDiffusivity` only threads `parameters` through in its discrete form;
            # asked for the continuous one it stores the bare function and calls it as
            # `ν(λ, φ, z, t)`, so a parameterized method never matches — and inside a GPU kernel that
            # `MethodError` surfaces as an `InvalidIRError` pointing at an unrelated frame. Going
            # through `νᶜᶜᶜ` here makes that a test failure instead of a GPU compile failure.
            built = model_closure(sponge, grid, boundaries_config, nothing)
            νᶜᶜᶜ = Oceananigans.TurbulenceClosures.νᶜᶜᶜ
            κᶜᶜᶜ = Oceananigans.TurbulenceClosures.κᶜᶜᶜ
            clock = Oceananigans.TimeSteppers.Clock(grid)
            location = (Center(), Center(), Center())

            # j = 1 is the open edge, so the ramp is at full strength there and zero well inside.
            edge_ν = νᶜᶜᶜ(1, 1, 1, grid, location, last(built).ν, clock, nothing)
            edge_κ = κᶜᶜᶜ(1, 1, 1, grid, location, last(built).κ, clock, nothing)
            @test edge_ν > 0.5 * sponge.viscosity
            @test edge_κ > 0.5 * sponge.diffusivity
            @test edge_κ < edge_ν                    # κ is the weaker of the two
            @test νᶜᶜᶜ(1, 20, 1, grid, location, last(built).ν, clock, nothing) == 0
        end
    end

    @testset "river mouth mixing" begin
        base = (VerticalScalarDiffusivity(ν = 1e-4),)
        grid = LatitudeLongitudeGrid(
            CPU();
            size = (10, 20, 2),
            halo = (1, 1, 1),
            longitude = (10.0, 11.0),
            latitude = (59.0, 60.0),
            z = [-10.0, -5.0, 0.0],
        )
        columns = (; target_i = [3, 4], target_j = [5, 5])
        mixing = RiverMouthMixing(base = base, diffusivity = 0.1, mixing_depth = 5)
        @test mixing isa AbstractClosureConfig

        built = model_closure(mixing, grid, nothing, columns)
        @test length(built) == length(base) + 1
        @test built[1:length(base)] == base
        @test last(built) isa Oceananigans.TurbulenceClosures.ScalarDiffusivity

        # Through Oceananigans' own dispatch, for the reason the sponge testset gives: the river
        # columns are mixed above `mixing_depth` (the cell centred at -2.5 m) and nowhere else.
        κᶜᶜᶜ = Oceananigans.TurbulenceClosures.κᶜᶜᶜ
        clock = Oceananigans.TimeSteppers.Clock(grid)
        location = (Center(), Center(), Center())
        κ(i, j, k) = κᶜᶜᶜ(i, j, k, grid, location, last(built).κ, clock, nothing)
        @test κ(3, 5, 2) == 0.1
        @test κ(4, 5, 2) == 0.1
        @test κ(3, 5, 1) == 0                   # below the mixed depth
        @test κ(5, 5, 2) == 0                   # not a river column
        @test κ(3, 6, 2) == 0

        # The base is resolved first, so a sponge under it is built rather than passed through as a
        # config the model cannot use.
        mktempdir() do tmp
            boundaries_config = test_boundaries_config(data_root = tmp)
            sponged = RiverMouthMixing(
                base = BoundarySponge(base = base, width_cells = 4, viscosity = 30.0, diffusivity = 15.0),
                diffusivity = 0.1,
                mixing_depth = 5,
            )
            both = model_closure(sponged, grid, boundaries_config, columns)
            @test length(both) == length(base) + 2
            @test all(closure -> closure isa Oceananigans.TurbulenceClosures.AbstractTurbulenceClosure, both)
        end

        # A setup with no rivers has no columns to mix, which is a configuration error, not a no-op.
        @test_throws ErrorException model_closure(mixing, grid, nothing, nothing)
    end

    @testset "river mouth advection" begin
        Advection = Oceananigans.Advection
        underlying = RectilinearGrid(
            CPU();
            size = (16, 8, 6),
            halo = (5, 5, 5),
            x = (0, 16),
            y = (0, 8),
            z = (-6, 0),
            topology = (Periodic, Bounded, Bounded),
        )
        # A land row along the southern wall, parallel to the flow, so the immersed path is exercised.
        grid = ImmersedBoundaryGrid(underlying, GridFittedBottom((x, y) -> y < 1 ? 0.0 : -6.0))
        columns = (; target_i = [4], target_j = [5])

        zone = interior(river_mouth_zone(grid, columns, 1, false))[:, :, 1]
        @test findall(==(1), zone) == vec(CartesianIndex.(3:5, (4:6)'))
        @test sum(zone) == 9
        clipped = interior(river_mouth_zone(grid, (; target_i = [1], target_j = [8]), 2, false))[:, :, 1]
        @test findall(==(1), clipped) == vec(CartesianIndex.(1:3, (6:8)'))

        # A one-cell channel along j = 4 entering a basin at i ≥ 5: the channel, its dead end and the
        # basin's edges have land beside them; the basin's interior and the channel's entrance do not.
        basin = ImmersedBoundaryGrid(
            RectilinearGrid(CPU(); size = (8, 8, 2), halo = (3, 3, 3), x = (0, 8), y = (0, 8), z = (-2, 0)),
            GridFittedBottom((x, y) -> x > 4 || 3 < y < 4 ? -2.0 : 0.0),
        )
        narrow = narrow_columns(basin)
        basin_edges = [(i, j) for i in 5:8, j in 1:8 if (i in (5, 8) || j in (1, 8)) && (i, j) != (5, 4)]
        @test Set(findall(narrow)) == Set(CartesianIndex.([[(i, 4) for i in 1:4]; basin_edges]))
        with_narrow = interior(river_mouth_zone(basin, (; target_i = [7], target_j = [5]), 0, true))[:, :, 1]
        @test Set(findall(==(1), with_narrow)) == Set([findall(narrow); CartesianIndex(7, 5)])
        @test findall(==(1), interior(river_mouth_zone(basin, (; target_i = [7], target_j = [5]), 0, false))[:, :, 1]) ==
            [CartesianIndex(7, 5)]

        # A setup with no rivers has no mouths to upwind around.
        config = RiverMouthAdvection(interior = WENO(order = 5), width_cells = 1, narrow_cells = false)
        @test_throws ErrorException model_tracer_advection(config, grid, nothing)

        # Anything else passes through, and per-tracer schemes are resolved one by one.
        weno = WENO(order = 5)
        @test model_tracer_advection(weno, grid, columns) === weno
        resolved = model_tracer_advection((; T = config, S = weno), grid, columns)
        @test resolved.T isa RiverMouthScheme
        @test resolved.S === weno

        # Each face takes upwind's flux when either cell beside it is in the zone, `interior`'s
        # otherwise, and every vertical face `interior`'s.
        scheme = Advection.materialize_advection(model_tracer_advection(config, grid, columns), grid)
        weno = Advection.materialize_advection(weno, grid)
        upwind = UpwindBiased(order = 1)
        c = CenterField(grid)
        set!(c, (x, y, z) -> sin(x) * cos(2y) + z / 6)
        Oceananigans.fill_halo_regions!(c)
        U = XFaceField(grid)
        set!(U, (x, y, z) -> 1 + cos(y))
        Oceananigans.fill_halo_regions!(U)
        flux_x(s, i, j, k) = Advection._advective_tracer_flux_x(i, j, k, grid, s, U, c)
        flux_y(s, i, j, k) = Advection._advective_tracer_flux_y(i, j, k, grid, s, U, c)
        flux_z(s, i, j, k) = Advection._advective_tracer_flux_z(i, j, k, grid, s, U, c)
        @test flux_x(scheme, 3, 5, 3) == flux_x(upwind, 3, 5, 3)      # inside the zone
        @test flux_x(scheme, 6, 5, 3) == flux_x(upwind, 6, 5, 3)      # between the zone and outside
        @test flux_x(scheme, 7, 5, 3) == flux_x(weno, 7, 5, 3)        # outside
        @test flux_x(scheme, 7, 5, 3) != flux_x(upwind, 7, 5, 3)
        @test flux_y(scheme, 4, 7, 3) == flux_y(upwind, 4, 7, 3)
        @test flux_y(scheme, 4, 8, 3) == flux_y(weno, 4, 8, 3)
        @test flux_z(scheme, 4, 5, 3) == flux_z(weno, 4, 5, 3)

        # A bounded interior keeps its limiter: away from the zone the tendency is the bounded WENO's.
        # The bounds are the field's own range, so the limiter acts at its extrema.
        bounded = Advection.materialize_advection(WENO(order = 5; bounds = extrema(interior(c))), grid)
        wrapped = RiverMouthScheme(bounded, upwind, scheme.zone)
        Advection.update_bounds_preserving_limiter!(bounded, grid, c)
        away = CartesianIndices((9:14, 2:8, 1:6))
        @test minimum(interior(bounded.bounds.limiter)[away]) < 1
        velocities = (; u = U, v = U, w = U)
        div_Uc(s, index) = Advection.div_Uc(Tuple(index)..., grid, s, velocities, c)
        @test all(index -> div_Uc(wrapped, index) ≈ div_Uc(bounded, index), away)

        # Stepped through a model, a front crossing the zone conserves the tracer exactly, a bounded
        # interior stays inside its bounds, and the model updates the limiter it carries.
        model = HydrostaticFreeSurfaceModel(
            grid;
            tracer_advection = model_tracer_advection(
                RiverMouthAdvection(interior = WENO(order = 5; bounds = (0, 1)), width_cells = 1, narrow_cells = false),
                grid,
                columns,
            ),
            tracers = :c,
            buoyancy = nothing,
            velocities = PrescribedVelocityFields(u = 1),
            momentum_advection = nothing,
        )
        set!(model, c = (x, y, z) -> 1 < x < 4 ? 1.0 : 0.0)
        wet(field) = interior(field)[:, 2:end, :]
        total = sum(wet(model.tracers.c))
        for _ in 1:20
            time_step!(model, 0.2)
        end
        @test sum(wet(model.tracers.c)) ≈ total rtol = 1e-12
        @test minimum(wet(model.tracers.c)) > -1e-10
        @test maximum(wet(model.tracers.c)) < 1 + 1e-10
        @test maximum(interior(model.advection.c.interior.bounds.limiter)) > 0
    end

    @testset "surface layer advection" begin
        Advection = Oceananigans.Advection
        # Six levels over a seabed rising to two cells in the south, so faces meet the surface, the
        # seabed and land.
        grid = ImmersedBoundaryGrid(
            RectilinearGrid(
                CPU();
                size = (16, 8, 6),
                halo = (5, 5, 5),
                x = (0, 16),
                y = (0, 8),
                z = (-6, 0),
                topology = (Periodic, Bounded, Bounded),
            ),
            GridFittedBottom((x, y) -> y < 1 ? 0.0 : y < 3 ? -2.0 : -6.0),
        )
        upwind_fallback = Advection.materialize_advection(WENO(order = 5; minimum_buffer_upwind_order = 1), grid)
        centred_fallback = Advection.materialize_advection(WENO(order = 5), grid)
        scheme = Advection.materialize_advection(
            SurfaceLayerAdvection(surface = upwind_fallback, interior = centred_fallback, surface_levels = 2),
            grid,
        )
        c = CenterField(grid)
        set!(c, (x, y, z) -> sin(x) * cos(2y) + exp(z))
        Oceananigans.fill_halo_regions!(c)
        U = XFaceField(grid)
        set!(U, (x, y, z) -> 1 + cos(y) + z / 6)
        Oceananigans.fill_halo_regions!(U)
        flux_x(s, i, j, k) = Advection._advective_tracer_flux_x(i, j, k, grid, s, U, c)
        flux_y(s, i, j, k) = Advection._advective_tracer_flux_y(i, j, k, grid, s, U, c)
        flux_z(s, i, j, k) = Advection._advective_tracer_flux_z(i, j, k, grid, s, U, c)

        # Every face of the top two cells, the vertical face under them included, is `surface`'s;
        # every face below is `interior`'s.
        for k in 5:6
            @test flux_x(scheme, 5, 4, k) == flux_x(upwind_fallback, 5, 4, k)
            @test flux_y(scheme, 5, 4, k) == flux_y(upwind_fallback, 5, 4, k)
        end
        for k in 1:4
            @test flux_x(scheme, 5, 4, k) == flux_x(centred_fallback, 5, 4, k)
            @test flux_y(scheme, 5, 4, k) == flux_y(centred_fallback, 5, 4, k)
        end
        # The face under the top cell, too close to the surface for WENO's stencil, takes the upwind
        # fallback; a face as close to the seabed takes the centred one.
        @test flux_z(scheme, 5, 6, 6) == flux_z(upwind_fallback, 5, 6, 6)
        @test flux_z(scheme, 5, 6, 6) != flux_z(centred_fallback, 5, 6, 6)
        @test flux_z(scheme, 5, 6, 2) == flux_z(centred_fallback, 5, 6, 2)
        @test flux_z(scheme, 5, 6, 2) != flux_z(upwind_fallback, 5, 6, 2)
        # The shallow columns lie inside the surface layer from top to bottom.
        @test flux_z(scheme, 5, 2, 6) == flux_z(upwind_fallback, 5, 2, 6)

        # As a `RiverMouthAdvection`'s interior, stepped through a model, with a bounded `surface`:
        # the tracer is conserved, and the limiter it carries is updated.
        model = HydrostaticFreeSurfaceModel(
            grid;
            tracer_advection = model_tracer_advection(
                RiverMouthAdvection(
                    interior = SurfaceLayerAdvection(
                        surface = WENO(order = 5; bounds = (0, 1), minimum_buffer_upwind_order = 1),
                        interior = WENO(order = 5),
                        surface_levels = 2,
                    ),
                    width_cells = 1,
                    narrow_cells = false,
                ),
                grid,
                (; target_i = [4], target_j = [5]),
            ),
            tracers = :c,
            buoyancy = nothing,
            velocities = PrescribedVelocityFields(u = 1),
            momentum_advection = nothing,
        )
        set!(model, c = (x, y, z) -> 1 < x < 4 ? 1.0 : 0.0)
        wet(field) = interior(field)[:, 2:end, :]
        total = sum(wet(model.tracers.c))
        for _ in 1:20
            time_step!(model, 0.2)
        end
        @test sum(wet(model.tracers.c)) ≈ total rtol = 1e-12
        @test maximum(interior(model.advection.c.interior.surface.bounds.limiter)) > 0
    end

    @testset "boundary condition configs" begin
        mktempdir() do tmp
            (; grid) = immersed_test_grid(joinpath(tmp, "bathymetry.nc"); size = (2, 3, 2))
            boundaries_config = test_boundaries_config(data_root = tmp)
            forcing_config = test_forcing_config(data_root = tmp)
            write_prepared_forcing(forcing_path(forcing_config); size = (2, 3, 2))
            write_prepared_boundaries(
                FjordSim.BoundaryData.boundary_data_path(boundaries_config); size = (2, 3, 2),
            )
            forcing = forcing_from_file(forcing_config; grid, tracers = (:T, :S))
            boundaries = FjordSim.BoundaryData.boundary_series(boundaries_config, grid, DateTime(2020, 1, 1))

            # The surface and the bottom are separate pieces, so each must contribute its own half
            # and nothing else.
            surface = boundary_condition_sides(
                AirSeaFluxes(), grid, forcing, boundaries_config, (:T, :S),
            )
            @test Set(keys(surface)) == Set((:u, :v, :T, :S))
            @test keys(surface.u) == (:top,)
            @test keys(surface.T) == (:top,)

            drag = boundary_condition_sides(
                QuadraticBottomDrag(coefficient = 0.003), grid, forcing, boundaries_config, (:T, :S),
            )
            @test Set(keys(drag)) == Set((:u, :v))
            @test Set(keys(drag.u)) == Set((:bottom, :immersed))

            # Together they are still exactly what `top_bottom_boundary_conditions` returns, which
            # is what the "boundary condition signatures" testset asserts the shape of.
            both = FjordSim.Utils.recursive_merge(surface, drag)
            @test Set(keys(both)) == Set((:u, :v, :T, :S))
            @test Set(keys(both.u)) == Set((:top, :bottom, :immersed))
            @test keys(both.T) == (:top,)

            # The open edge merges four groups into one contribution — normal velocity, tangential
            # velocity, barotropic transport and every tracer.
            open = boundary_condition_sides(
                OpenLateralBoundaryFromData(inflow_timescale = 1day, outflow_timescale = 360days),
                grid, forcing, boundaries_config, (:T, :S), boundaries,
            )
            @test Set(keys(open)) == Set((:v, :u, :V, :T, :S))
            @test keys(open.v) == (:south,)
            @test keys(open.T) == (:south,)

            # `AirSeaFluxes` and `QuadraticBottomDrag` ignore the exterior state, so they implement
            # the five-argument hook and reach the six-argument one through its forwarding
            # fallback — which is what keeps an out-of-tree boundary config working unchanged.
            @test boundary_condition_sides(
                AirSeaFluxes(), grid, forcing, boundaries_config, (:T, :S), boundaries,
            ) |> keys |> Set == Set((:u, :v, :T, :S))

            # The model config materializes every piece into `FieldBoundaryConditions`, which is
            # what a `HydrostaticFreeSurfaceModel` consumes. `v` gets its top, bottom *and* south, so
            # the merge is a merge rather than a last-wins overwrite of whole variables.
            materialized = model_boundary_conditions(
                test_model_config(),
                (
                    AirSeaFluxes(),
                    QuadraticBottomDrag(coefficient = 0.003),
                    OpenLateralBoundaryFromData(
                        inflow_timescale = 1day, outflow_timescale = 360days,
                    ),
                ),
                grid, forcing, boundaries_config, (:T, :S), boundaries,
            )
            @test materialized.v isa FieldBoundaryConditions
            @test !isnothing(materialized.v.top)
            @test !isnothing(materialized.v.bottom)
            @test materialized.v.south isa
                  BoundaryCondition{<:Oceananigans.BoundaryConditions.NormalFlow}
            @test materialized.T.south.classification.scheme isa
                  Oceananigans.BoundaryConditions.NormalRadiation
            # The barotropic transport is materialized under its own key, which the model
            # regularizes through `assumed_field_location` and hands to the free surface.
            @test materialized.V isa FieldBoundaryConditions
            @test materialized.V.south.classification.scheme isa
                  Oceananigans.BoundaryConditions.GravityWaveRadiation

            # Naming no pieces is a valid statement — the model's own defaults everywhere — rather
            # than an error, so a setup can opt out of every piece. Naming nothing at all is not.
            @test model_boundary_conditions(
                test_model_config(), (), grid, forcing, boundaries_config, (:T, :S), nothing,
            ) == (;)
            @test_throws "boundary_condition_configs" model_boundary_conditions(
                test_model_config(), nothing, grid, forcing, boundaries_config, (:T, :S), nothing,
            )
        end
    end

    @testset "NORA3 dataset interface" begin
        # The interface must sit on NumericalEarth's own generics so its machinery dispatches into this
        # backend instead of falling back to the generic `Metadata` defaults. Defined under a bare
        # `using NumericalEarth`, each one becomes a module-local binding that shadows the upstream
        # function, and the failure is silent: every fallback is plausible.
        #
        # The time axis has to be CF-encoded here: a `Metadatum` is a `Metadata` whose date is an
        # `AnyDateTime`, so a raw Float64 axis would not produce one and `size` would fall through to
        # the vector method and pass for the wrong reason.
        DW = NumericalEarth.DataWrangling
        NORA3 = FjordSim.Atmospheres.NORA3

        mktempdir() do tmp
            filename = "NORA3_interface.nc"
            dates = [DateTime(2020, 1, 1), DateTime(2020, 1, 1, 1), DateTime(2020, 1, 1, 2)]
            ds = NCDataset(joinpath(tmp, filename), "c")
            defDim(ds, "lon", 3)
            defDim(ds, "lat", 4)
            defDim(ds, "time", length(dates))
            defVar(ds, "time", dates, ("time",))
            temperature = defVar(ds, "air_temperature_2m", Float32, ("lon", "lat", "time"))
            temperature[:, :, :] = fill(280.0f0, (3, 4, length(dates)))
            close(ds)

            nora3 = MultiYearNORA3(filename, tmp)
            vector_metadata = DW.Metadata(:temperature; dataset = nora3, dates, dir = tmp)
            scalar_metadata = DW.Metadata(:temperature; dataset = nora3, dates = first(dates), dir = tmp)

            @test !DW.is_three_dimensional(vector_metadata)     # upstream default is `true`
            @test DW.dataset_variable_name(vector_metadata) == "air_temperature_2m"
            @test DW.available_variables(nora3) == NORA3.NORA3_variable_names
            @test DW.all_dates(nora3) == dates
            @test DW.first_date(nora3) == first(dates)
            @test DW.last_date(nora3) == last(dates)
            @test DW.metadata_filename(nora3) == filename
            @test Oceananigans.location(vector_metadata) == (Center, Center, Center)

            # A Metadatum carries one scalar date, so it needs its own `size`: the vector method's
            # `length(metadata.dates)` cannot count a scalar.
            @test scalar_metadata isa NORA3.NORA3Metadatum
            @test !(vector_metadata isa NORA3.NORA3Metadatum)
            @test size(vector_metadata) == (3, 4, length(dates))
            @test size(scalar_metadata) == (3, 4, 1)
        end
    end

    @testset "save_fts" begin
        # `save_fts` takes the on-disk locations from the in-memory series it is handed.
        mktempdir() do tmp
            grid = RectilinearGrid(CPU(); size = (2, 2, 2), x = (0, 1), y = (0, 1), z = (0, 1))
            times = [0.0, 3600.0]
            jld2_filepath = joinpath(tmp, "series.jld2")

            for location_types in ((Center, Center, Center), (Face, Center, Nothing))
                fts = FieldTimeSeries{location_types...}(grid, times)
                rm(jld2_filepath; force = true)
                FjordSim.Utils.save_fts(;
                    jld2_filepath,
                    fts_name = "T",
                    fts,
                    grid,
                    times,
                    boundary_conditions = fts.boundary_conditions,
                )
                @test isfile(jld2_filepath)
                reloaded = FieldTimeSeries(jld2_filepath, "T")
                @test Oceananigans.location(reloaded) == location_types
                @test reloaded.times == times
            end
        end
    end
end

@testset "Configs" begin
    @testset "required keywords and path resolution" begin
        data_root = joinpath(tempdir(), "fjordsim_config_test")

        # A setup must name its own output files; only the Geonorge FileGDB name is defaulted.
        @test_throws UndefKeywordError DybdedataConfig(data_root = data_root)
        @test_throws UndefKeywordError DybdedataConfig(data_root = data_root, output_file = "b.nc")
        @test_throws UndefKeywordError DybdedataConfig(output_file = "b.nc", plot_file = "b.png")

        bathymetry_config = test_bathymetry_config(
            data_root = data_root,
            output_file = "bathymetry_105to232.nc",
            plot_file = "bathymetry_105to232.png",
            padding_cells = 4,
        )
        # Chosen names resolve against data_root...
        @test bathymetry_path(bathymetry_config) == joinpath(data_root, "bathymetry_105to232.nc")
        @test plot_path(bathymetry_config) == joinpath(data_root, "bathymetry_105to232.png")
        @test geodatabase_path(bathymetry_config) ==
              joinpath(data_root, "Basisdata_0000_Norge_25833_Dybdedata_FGDB.gdb")
        @test isdir(bathymetry_config.raw_directory)  # scratch space created by __init__

        # ...while an absolute path overrides data_root, so one FileGDB copy can be shared.
        shared = test_bathymetry_config(
            data_root = data_root,
            geodatabase_file = "/shared/Dybdedata.gdb",
        )
        @test geodatabase_path(shared) == "/shared/Dybdedata.gdb"
        @test bathymetry_path(shared) == joinpath(data_root, "bathymetry.nc")  # others unaffected

        # A setup states its own forcing directory, variables and period; only the NorKyst
        # endpoints are defaulted.
        @test_throws UndefKeywordError NorKystConfig(data_root = data_root)
        @test_throws UndefKeywordError NorKystConfig(
            data_root = data_root,
            output_directory = "norkyst",
            start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
        )
        @test_throws UndefKeywordError NorKystConfig(
            data_root = data_root,
            parameters = ["temperature"],
            start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
        )

        forcing_config = NorKystConfig(
            data_root = data_root,
            output_directory = "norkyst",
            parameters = ["temperature", "salinity"],
            start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
        )
        @test forcing_directory(forcing_config) == joinpath(data_root, "norkyst")

        # The prepared forcing file and its plot are defaulted, since there is one prepared forcing
        # file per setup. The open edge is not a field here at all: a forcing dataset says nothing
        # about which edge of the domain is open.
        @test forcing_path(forcing_config) == joinpath(data_root, "forcing.nc")
        @test plot_path(forcing_config) == joinpath(data_root, "forcing.png")
        @test !hasfield(typeof(forcing_config), :open_edges)
        @test !hasfield(typeof(forcing_config), :boundaries)

        # Open-boundary data is opt-in and independent of forcing: a `FjordConfig` field of its own,
        # `nothing` unless named, and it is what states the open edge. Its own `boundary_data_*`
        # helpers resolve its file and download directory.
        boundaries_config = test_boundaries_config(; data_root)
        @test boundaries_config isa AbstractBoundaryDataConfig
        @test boundary_data_path(boundaries_config) == joinpath(data_root, "boundaries.nc")
        @test boundary_data_directory(boundaries_config) == joinpath(data_root, "norkyst_hourly")
        @test plot_path(boundaries_config) == joinpath(data_root, "boundaries.png")
        @test open_edges(boundaries_config) == [:south]
        @test open_edges(test_boundaries_config(; data_root, open_edges = :west)) == [:west]
        # No default, so every setup states which edge it opens rather than inheriting a side.
        @test_throws UndefKeywordError NorKystBoundaryDataConfig(
            data_root = data_root,
            output_directory = "norkyst_hourly",
            parameters = ["temperature"],
            start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
        )
        # A setup naming none has no open edge at all, which is how a closed domain is stated.
        @test isempty(open_edges(nothing))

        # Where the interpolation runs is a config field, not a command-line flag. `:cpu` is honoured
        # regardless of the hardware present, which is what makes this assertion machine-independent.
        @test interpolation_architecture(test_forcing_config(architecture = :cpu)) == CPU()
        # An unknown selector is rejected up front rather than falling back to some default.
        @test_throws ArgumentError interpolation_architecture(
            test_forcing_config(architecture = :tpu),
        )

        # ...and an absolute path relocates just that file, as for the bathymetry config.
        relocated = test_forcing_config(
            data_root = data_root,
            output_file = "/shared/forcing.nc",
        )
        @test forcing_path(relocated) == "/shared/forcing.nc"
        @test plot_path(relocated) == joinpath(data_root, "forcing.png")
        @test forcing_directory(test_forcing_config(output_directory = "/nk")) == "/nk"
        @test forcing_monthly_filename(forcing_config, 2020, 3) == "NorKyst-800m_ZDEPTHS_avg_202003.nc"

        # A setup states its own atmosphere directory, period and target grid; only the NORA3
        # endpoint and the prepared file names are defaulted.
        @test_throws UndefKeywordError NORA3Config(data_root = data_root)
        @test_throws UndefKeywordError NORA3Config(data_root = data_root, output_directory = "nora3")
        @test_throws UndefKeywordError NORA3Config(output_directory = "nora3")

        atmosphere_config = test_atmosphere_config(data_root = data_root)
        @test atmosphere_config isa AbstractAtmosphereConfig
        @test all(isconcretetype, fieldtypes(typeof(atmosphere_config)))
        @test atmosphere_path(atmosphere_config) == joinpath(data_root, "atmosphere.nc")
        @test atmosphere_directory(atmosphere_config) == joinpath(data_root, "nora3")
        @test plot_path(atmosphere_config) == joinpath(data_root, "atmosphere.png")

        # ...and an absolute path relocates just that file, as for the other configs.
        relocated_atmosphere = test_atmosphere_config(
            data_root = data_root,
            output_file = "/shared/atmosphere.nc",
        )
        @test atmosphere_path(relocated_atmosphere) == "/shared/atmosphere.nc"
        @test atmosphere_directory(relocated_atmosphere) == joinpath(data_root, "nora3")
        @test atmosphere_directory(
            test_atmosphere_config(data_root = data_root, output_directory = "/nora3"),
        ) == "/nora3"

        # A setting whose value is a choice has no default, so a setup that omits it is told which.
        station_fields = (
            name = :stations, output_file = "stations.nc", variables = (:T,),
            stations = [Station(name = "A", longitude = 10.5, latitude = 59.5)],
            interval = 3600.0, overwrite_existing = true,
        )
        sounding_choices = (:raw_resolution_factor, :include_contours, :contour_stride, :interpolation_passes)
        for (constructor, config, choices) in (
            (EvenGrid, test_grid_config(), (:float_type,)),
            (DybdedataConfig, test_bathymetry_config(), sounding_choices),
            (
                NVELakeBathymetryConfig,
                NVELakeBathymetryConfig(
                    data_root = data_root, output_file = "b.nc", plot_file = "b.png",
                    lake_number = 1, raw_resolution_factor = 2, interpolation_passes = 1,
                ),
                (:raw_resolution_factor, :interpolation_passes),
            ),
            (NORA3Config, test_atmosphere_config(), (:resolution, :padding, :snowfall)),
            (NVERiversConfig, test_rivers_config(), (:search_radius, :maximum_inflow_velocity)),
            (StationWriter, StationWriter(; station_fields..., search_radius = 10), (:search_radius,)),
            (FieldStationWriter, FieldStationWriter(; station_fields..., search_radius = 10), (:search_radius,)),
            (SectionWriter, SectionWriter(; station_fields..., search_radius = 10), (:search_radius,)),
        )
            fields = Dict(name => getfield(config, name) for name in fieldnames(typeof(config)))
            for choice in choices
                @test_throws UndefKeywordError(choice) constructor(; delete!(copy(fields), choice)...)
            end
        end

        grid_config = EvenGrid(
            size = (2, 3, 2),
            halo = (1, 1, 1),
            longitude = (10.0, 12.0),
            latitude = (59.0, 62.0),
            z_faces = [-20.0, -10.0, 0.0],
            float_type = Float32,
        )

        boundary_data_config = test_boundaries_config(; data_root)
        config = FjordConfig(;
            grid_config, bathymetry_config, forcing_config, boundary_data_config, atmosphere_config,
        )
        grid = domain_grid(config.grid_config, CPU())

        # The open-boundary config is a `FjordConfig` field of its own, independent of the forcing
        # one: either is nameable without the other, which is what lets a setup run with no interior
        # forcing but a data-driven open boundary, or the reverse.
        @test config.boundary_data_config === boundary_data_config
        @test isnothing(FjordConfig(; grid_config, bathymetry_config).boundary_data_config)

        # `native_region` derives the padded native region from the target grid: 4 cells of
        # 1 degree either side, refined by the default raw_resolution_factor of 4.
        region = FjordSim.Bathymetry.native_region(config.bathymetry_config, grid)
        @test region.longitude == (6.0, 16.0)
        @test region.latitude == (55.0, 66.0)
        @test region.size == (40, 44, 1)
        raw_file = FjordSim.Bathymetry.geonorge_raw_path(config.bathymetry_config, region)
        @test dirname(raw_file) == config.bathymetry_config.raw_directory
        @test occursin("_40x44", raw_file)
    end

    @testset "configs are values" begin
        # A step cannot change a config, so one setup can serve several steps in a session.
        supertypes = [type for type in DispatchMap.dispatch_supertypes() if type !== AbstractFjordConfig]
        for supertype in supertypes, type in DispatchMap.implementations(supertype)
            @test !ismutabletype(Base.unwrap_unionall(type))
        end
        @test !ismutabletype(Base.unwrap_unionall(FjordConfig))

        # A variant is a changed copy: the fields it does not name keep their values, defaults that
        # were overridden included, and the original is untouched.
        base = FjordConfig(
            grid_config = test_grid_config(),
            bathymetry_config = test_bathymetry_config(),
            boundary_data_config = test_boundaries_config(catalog_url = "stated", margin = 0.4),
            model_config = test_model_config(),
            run_config = test_run_config(),
        )
        variant = base
        @reset variant.boundary_data_config.data_root = "elsewhere"
        @reset variant.run_config.writers = ()
        @reset variant.model_config.tracers = (:T, :S, :N)
        @test variant.boundary_data_config.data_root == "elsewhere"
        @test variant.boundary_data_config.catalog_url == "stated"
        @test variant.boundary_data_config.margin == 0.4
        @test variant.run_config.writers == ()
        @test model_tracers(variant.model_config) == (:T, :S, :N)
        @test variant.grid_config === base.grid_config
        @test base.boundary_data_config.data_root != "elsewhere"
        @test model_tracers(base.model_config) == (:T, :S)

        # The check on `extra_kwargs` holds for a copy too.
        @test_throws ArgumentError @reset variant.model_config.extra_kwargs =
            (ocean_model = (tracers = (:T,),),)
    end

    @testset "data and results roots" begin
        # Unset, the helpers give the `~/FjordSim_data/<fjord>/` layout, so relocating is opt-in.
        withenv("FJORDSIM_DATA_ROOT" => nothing, "FJORDSIM_RESULTS_ROOT" => nothing) do
            @test fjord_data_root("oslofjorden") ==
                  joinpath(homedir(), "FjordSim_data", "oslofjorden")
            @test fjord_results_root("oslofjorden") ==
                  joinpath(homedir(), "FjordSim_results", "oslofjorden")
        end

        # The environment names the parent and the argument names the fjord under it, so one
        # variable moves every setup at once while a setup still states which fjord it is.
        withenv("FJORDSIM_DATA_ROOT" => "/mnt/data", "FJORDSIM_RESULTS_ROOT" => "/mnt/results") do
            @test fjord_data_root("oslofjorden") == "/mnt/data/oslofjorden"
            @test fjord_results_root("drammensfjorden") == "/mnt/results/drammensfjorden"
        end

        # The two are independent: relocating inputs must not drag results along with them.
        withenv("FJORDSIM_DATA_ROOT" => "/mnt/data", "FJORDSIM_RESULTS_ROOT" => nothing) do
            @test fjord_data_root("oslofjorden") == "/mnt/data/oslofjorden"
            @test fjord_results_root("oslofjorden") ==
                  joinpath(homedir(), "FjordSim_results", "oslofjorden")
        end
    end

    @testset "grid float type" begin
        mktempdir() do tmp
            (; grid_config, filepath) = immersed_test_grid(joinpath(tmp, "bathymetry.nc"); size = (2, 3, 2))

            # The simulation grid takes the config's float type, whatever the process default is.
            for float_type in (Float32, Float64)
                @reset grid_config.float_type = float_type
                @test eltype(simulation_grid(grid_config, filepath, CPU())) == float_type
            end

            # The prepare steps' target grid does not: it stays at the default the source grids it
            # is interpolated from are built with.
            @test eltype(domain_grid(grid_config, CPU())) == Oceananigans.defaults.FloatType
        end
    end

    @testset "extensibility" begin
        data_root = joinpath(tempdir(), "fjordsim_extensibility_test")

        # FjordConfig accepts the alternative subtypes without any change to its definition.
        config = FjordConfig(
            grid_config = SingleColumnGrid(120.0),
            bathymetry_config = MinimalBathymetry(data_root, "column.nc", "column.png"),
            forcing_config = ConstantForcing(data_root, "column_forcing.nc", "column_forcing.png", 8.0),
            river_config = MinimalRivers(data_root, "column_rivers.nc", "column_rivers.png", 10, 1.0e-3),
            atmosphere_config = MinimalAtmosphere(
                data_root,
                "column_atmosphere.nc",
                "column_atmosphere.png",
                "column_source",
                0.05,
                0.1,
            ),
            run_config = MinimalRun(data_root, DateTime(2021, 3, 4, 5), DateTime(2021, 3, 4, 7)),
        )
        rivers = config.river_config

        # Field types are still concrete, so the struct stays type-stable per instantiation.
        @test all(isconcretetype, fieldtypes(typeof(config)))
        @test fieldtype(typeof(config), :grid_config) === SingleColumnGrid
        @test fieldtype(typeof(config), :river_config) === MinimalRivers
        @test fieldtype(typeof(config), :atmosphere_config) === MinimalAtmosphere
        @test fieldtype(typeof(config), :run_config) === MinimalRun
        # Unnamed, so its own type parameter resolves to `Nothing` — concrete, like the rest.
        @test fieldtype(typeof(config), :boundary_data_config) === Nothing

        # ...and the built-in types remain valid, i.e. FjordConfig is genuinely generic.
        @test FjordConfig(
            grid_config = EvenGrid(
                size = (2, 3, 2),
                halo = (1, 1, 1),
                longitude = (10.0, 12.0),
                latitude = (59.0, 62.0),
                z_faces = [-20.0, -10.0, 0.0],
                float_type = Float32,
            ),
            bathymetry_config = test_bathymetry_config(data_root = data_root),
            forcing_config = test_forcing_config(data_root = data_root),
        ) isa FjordConfig

        # Path resolution is inherited from the config supertypes — no new methods needed, and
        # `plot_path` serves bathymetry and forcing configs through separate methods.
        @test bathymetry_path(config.bathymetry_config) == joinpath(data_root, "column.nc")
        @test plot_path(config.bathymetry_config) == joinpath(data_root, "column.png")
        @test forcing_path(config.forcing_config) == joinpath(data_root, "column_forcing.nc")
        @test plot_path(config.forcing_config) == joinpath(data_root, "column_forcing.png")
        @test river_forcing_path(rivers) == joinpath(data_root, "column_rivers.nc")
        # A river config resolves its plot the same way the other four supertypes do, so a new
        # source inherits `plot_rivers`' output path without a method of its own.
        @test plot_path(rivers) == joinpath(data_root, "column_rivers.png")
        @test atmosphere_path(config.atmosphere_config) == joinpath(data_root, "column_atmosphere.nc")
        @test atmosphere_directory(config.atmosphere_config) == joinpath(data_root, "column_source")
        @test plot_path(config.atmosphere_config) == joinpath(data_root, "column_atmosphere.png")
        # The run config resolves against `results_root`, being the one config that writes, and
        # inherits the run tag, the loop-indexed variant and the coverage window for free. The
        # *filename* is the writer's, so this also proves a built-in writer type composes with a
        # foreign run config.
        @test run_tag(config.run_config) == FjordSim.Simulations.LAUNCH_TAG[]
        column_writer = test_snapshot_writer(output_file = "column_snapshots.nc")
        with_run_tag() do
            @test results_path(column_writer, config.run_config) ==
                  joinpath(data_root, "column_snapshots_$PINNED_RUN_TAG.nc")
            @test results_path(column_writer, config.run_config, 12) ==
                  joinpath(data_root, "column_snapshots_$(PINNED_RUN_TAG)_loop12.nc")
        end
        # A writer that names no output file says so, rather than failing with `has no field
        # output_file` from inside `tagged_path`.
        @test_throws ArgumentError results_path(test_checkpoint_writer(), config.run_config)
        @test coverage_window(config.run_config) ==
              (DateTime(2021, 3, 4, 5), DateTime(2021, 3, 4, 7))

        # `river_search_radius` and `river_maximum_inflow_velocity` are the river pipeline's optional
        # hooks, each falling back to the field of its name.
        @test river_search_radius(rivers) == 10
        @test river_maximum_inflow_velocity(rivers) == 1.0e-3

        # A method overloaded on the new grid config is picked up by existing call sites.
        grid = domain_grid(config.grid_config, CPU())
        @test size(grid) == (1, 1, 2)
        @test collect(Oceananigans.Grids.znodes(grid, Face())) == [-120.0, -60.0, 0.0]

        # `regrid_options` is the one optional hook, so a source that configures nothing inherits
        # an empty option set rather than having to implement it.
        @test regrid_options(config.bathymetry_config) === (;)

        # A forcing hook overloaded on the new config is picked up by the generic pipeline.
        @test forcing_variable_names(config.forcing_config) == Dict("temperature" => "T")

        # Every writer trait defaults, so a new writer type only overloads the ones that are not true
        # of it — a plain writer neither checkpoints, names a reported file, nor records stations.
        @test !FjordSim.Simulations.checkpoints(MinimalWriter())
        @test !FjordSim.Simulations.station_output(MinimalWriter())
        @test FjordSim.Simulations.output_path_trait(MinimalWriter()) isa
              FjordSim.Simulations.NamesNoOutputFile

        # A setup naming no atmosphere skips both atmosphere steps, which is why `atmosphere_config`
        # defaults to `nothing`.
        @test isnothing(regrid_atmosphere(grid, nothing))
        @test isnothing(fetch_atmosphere(grid, nothing))
        @test isnothing(prescribed_atmosphere(nothing, CPU()))
        @test isnothing(prescribed_radiation(nothing, CPU()))
        bare = FjordConfig(
            grid_config = SingleColumnGrid(120.0),
            bathymetry_config = MinimalBathymetry(data_root, "column.nc", "column.png"),
            forcing_config = ConstantForcing(data_root, "f.nc", "f.png", 8.0),
        )

        # A setup type of its own reuses every step by implementing the accessors alone: no step
        # reads a `FjordConfig` field.
        delegating = DelegatingFjord(bare)
        @test delegating isa AbstractFjordConfig
        @test isnothing(download_atmosphere(delegating))
        @test isnothing(prepare_atmosphere(delegating))
        @test isnothing(add_rivers(delegating))
        @test isnothing(download_initial_state(delegating))
        @test isnothing(prepare_initial_state(delegating))
        @test isnothing(download_boundary_data(delegating))
        @test isnothing(prepare_boundary_data(delegating))
        @test isnothing(build_simulation(delegating))
        @test isnothing(run_simulation(delegating))
        @test isnothing(validate_simulation(delegating))

        # Each step hands the components it reads to a function dispatching on them alone, so a
        # missing one is a no-op at that level too, with no setup in sight.
        @test isnothing(regrid_atmosphere(bare.grid_config, nothing))
        @test isnothing(regrid_forcing(bare.grid_config, bare.bathymetry_config, nothing, nothing))
        @test isnothing(place_rivers(bare.grid_config, bare.bathymetry_config, nothing, nothing))
        @test isnothing(regrid_boundary_data(bare.grid_config, bare.bathymetry_config, nothing))

        # Every step and `build_simulation` has exactly one method, on the setup supertype, so a
        # setup type replaces a step by overloading it on itself and nothing else answers to the
        # step's name.
        for step in (
            prepare_bathymetry, download_forcing, prepare_forcing, download_initial_state,
            prepare_initial_state, add_rivers, download_boundary_data, prepare_boundary_data,
            download_atmosphere, prepare_atmosphere, build_simulation, run_simulation,
            validate_simulation,
        )
            @test only(methods(step)).sig <: Tuple{typeof(step),AbstractFjordConfig}
        end

        # `fetch_rivers` is optional: a river dataset that states its outlets downloads nothing.
        @test isnothing(FjordSim.Rivers.fetch_rivers(grid, rivers))

        # `atmosphere_target_axes` is generic over the grid config: it reads the domain through
        # `x_domain`/`y_domain`, so the stub grid works, and both axes must come out uniformly spaced
        # because `compute_faces` infers the spacing from the first difference.
        longitude, latitude = atmosphere_target_axes(grid, config.atmosphere_config)
        @test all(isapprox(longitude[2] - longitude[1]), diff(longitude))
        @test all(isapprox(latitude[2] - latitude[1]), diff(latitude))
        @test first(longitude) <= 10.0 && last(longitude) >= 11.0   # covers the stub grid's domain
        @test first(latitude) <= 59.0 && last(latitude) >= 60.0
    end
end

@testset "Provenance" begin
    Provenance = FjordSim.Provenance
    settings = Provenance.settings
    lines(component; kwargs...) = settings("component", component; kwargs...)

    @testset "what counts as a setting" begin
        config = test_bathymetry_config()
        @test lines(config) == lines(test_bathymetry_config())
        @test lines(config) != lines(test_bathymetry_config(minimum_depth = config.minimum_depth + 1))

        # Where the files are does not change what is in them.
        @test lines(config) == lines(test_bathymetry_config(data_root = "elsewhere", output_file = "other.nc"))

        # The period is compared with the file's own dates instead.
        @test lines(test_atmosphere_config()) == lines(test_atmosphere_config(stop_date = DateTime(2030)))
        @test lines(test_atmosphere_config()) != lines(test_atmosphere_config(padding = 0.75))

        grid = test_grid_config()
        @test !any(contains("halo"), first.(lines(grid)))
        @test any(contains("halo"), first.(lines(grid; complete = true)))
    end

    @testset "nested and unordered values" begin
        nested(depth) = (; source = (; caps = [(; depth, name = "sill")]), missing_value = NaN)
        @test lines(nested(1.0)) == lines(nested(1.0))
        @test only(setdiff(lines(nested(2.0)), lines(nested(1.0)))) ==
              ("component.source.caps[1].depth" => "2.0")
        @test lines(Dict("a" => 1, "b" => 2)) == lines(Dict("b" => 2, "a" => 1))

        # The same data directory on another machine.
        @test lines((; directory = "/one/casts")) == lines((; directory = "/two/casts"))
    end

    @testset "prepared files" begin
        mktempdir() do tmp
            prepared(name, settings) = (; step = "prepare_$name", filepath = joinpath(tmp, "$name.nc"), settings)
            create(name) = close(NCDataset(joinpath(tmp, "$name.nc"), "c"))
            validate = Provenance.validate_prepared_files

            made_with = ["grid.size" => "[4, 5, 6]", "dataset.source" => "\"Vannmiljø = målt\""]
            create("rivers")
            Provenance.record_settings(joinpath(tmp, "rivers.nc"), made_with)
            @test Provenance.stored_settings(joinpath(tmp, "rivers.nc")) == made_with
            @test_logs @test isnothing(validate([prepared("rivers", made_with)]))

            changed = ["grid.size" => "[4, 5, 7]", made_with[2]]
            failure = try
                validate([prepared("rivers", changed)])
            catch exception
                sprint(showerror, exception)
            end
            @test occursin("grid.size: prepared with [4, 5, 6], the setup has [4, 5, 7]", failure)
            @test occursin("Re-run, in this order: prepare_rivers", failure)
            @test !occursin("dataset.source", failure)

            # What cannot be compared is a warning: no settings at all, or a setting the file lacks.
            create("forcing")
            @test isempty(Provenance.stored_settings(joinpath(tmp, "forcing.nc")))
            @test_logs (:warn, r"prepare_forcing") validate([prepared("forcing", made_with)])
            @test_logs (:warn, r"prepare_rivers") validate([prepared("rivers", [made_with; "new" => "1"])])

            # A missing file is reported by the check that needs it.
            @test_logs @test isnothing(validate([prepared("atmosphere", made_with)]))
        end
    end

    @testset "run record" begin
        rivers = test_rivers_config(
            data_root = tempdir(), start_date = DateTime(2020), stop_date = DateTime(2021),
            outlets = NVERiver[], maximum_inflow_velocity = 0.01, api_key = "SECRET-KEY",
        )
        mktempdir() do tmp
            record = Provenance.write_setup_record(
                joinpath(tmp, "setup.txt"),
                FjordConfig(
                    grid_config = test_grid_config(),
                    bathymetry_config = test_bathymetry_config(),
                    river_config = rivers,
                ),
            )
            text = read(record, String)
            @test occursin("commit ", text)
            @test occursin("setup.river_config.maximum_inflow_velocity = 0.01", text)
            @test !occursin("SECRET-KEY", text)
        end
        @test !any(contains("SECRET-KEY"), last.([lines(rivers); lines(rivers; complete = true)]))
    end
end

@testset "Dispatch map" begin
    # `docs/dispatch-map.md` is generated from the hooks each supertype's docstring lists and the
    # methods the package defines, so a changed hook, implementation or step leaves it stale.
    fresh = DispatchMap.dispatch_map() == read(DispatchMap.DISPATCH_MAP_PATH, String)
    fresh || @error "docs/dispatch-map.md is stale: regenerate it with `julia --project docs/make_dispatch_map.jl`"
    @test fresh
end

@testset "Config files" begin
    # A setup is a config file outside the package, loaded by path.
    @test_throws ArgumentError fjord_config(joinpath(tempdir(), "no_such_setup.jl"))

    mktempdir() do tmp
        external = joinpath(tmp, "hardangerfjorden.jl")
        write(
            external,
            """
            using FjordSim
            FjordConfig(
                grid_config = EvenGrid(
                    size = (8, 8, 2), halo = (3, 3, 3),
                    longitude = (5.5, 5.6), latitude = (60.0, 60.1),
                    z_faces = [-20.0, -10.0, 0.0], float_type = Float32,
                ),
                bathymetry_config = test_bathymetry_config(
                    data_root = $(repr(tmp)), output_file = "b.nc", plot_file = "b.png",
                ),
                forcing_config = NorKystConfig(
                    data_root = $(repr(tmp)), output_directory = "norkyst",
                    output_file = "f.nc", plot_file = "f.png",
                    parameters = ["temperature"],
                    start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                ),
            )
            """,
        )

        external_config = fjord_config(external)
        @test external_config isa FjordConfig
        @test external_config.grid_config.size == (8, 8, 2)
        @test bathymetry_path(external_config.bathymetry_config) == joinpath(tmp, "b.nc")
        @test isnothing(external_config.atmosphere_config)  # defaults apply to a file config too

        # Each load evaluates the file afresh, so an edited file takes effect in the same session.
        write(external, replace(read(external, String), "(8, 8, 2)" => "(8, 8, 3)"))
        @test fjord_config(external).grid_config.size == (8, 8, 3)

        # A file whose last expression is not a FjordConfig has to say so, rather than failing
        # later inside a pipeline with an unrelated error.
        not_a_config = joinpath(tmp, "not_a_config.jl")
        write(not_a_config, "42\n")
        @test_throws ArgumentError fjord_config(not_a_config)

        # Any `AbstractFjordConfig` is a setup, not only the built-in one. Evaluated in `Main`, so it
        # can name the test suite's own setup type.
        delegating = joinpath(tmp, "delegating.jl")
        write(
            delegating,
            """
            DelegatingFjord(FjordConfig(
                grid_config = test_grid_config(),
                bathymetry_config = test_bathymetry_config(data_root = raw"$tmp"),
            ))
            """,
        )
        @test fjord_config(delegating) isa DelegatingFjord
    end
end

@testset "CLI" begin
    @testset "argument parsing" begin
        parse_arguments = FjordSim.CLI.parse_arguments

        # `--config VALUE` and `--config=VALUE` are the same, in either order around the subcommand.
        @test parse_arguments(["prepare_forcing", "--config", "setup.jl"]) ==
              (subcommand = "prepare_forcing", config = "setup.jl", help = false)
        @test parse_arguments(["prepare_forcing", "--config=setup.jl"]) ==
              parse_arguments(["prepare_forcing", "--config", "setup.jl"])
        @test parse_arguments(["--config", "setup.jl", "prepare_forcing"]) ==
              parse_arguments(["prepare_forcing", "--config", "setup.jl"])

        @test_throws ArgumentError parse_arguments(String[])                              # no subcommand
        @test_throws ArgumentError parse_arguments(["prepare_forcing"])                   # no --config
        @test_throws ArgumentError parse_arguments(["prepare_forcing", "--config"])       # no value
        @test_throws ArgumentError parse_arguments(["prepare_forcing", "--config="])      # empty value
        @test_throws ArgumentError parse_arguments(["prepare_forcing", "--gpu", "--config", "setup.jl"])
        @test_throws ArgumentError parse_arguments(["prepare_forcing", "add_rivers", "--config", "setup.jl"])
        @test_throws ArgumentError FjordSim.CLI.subcommand_driver("frobnicate")

        # `--help` returns a sentinel instead of exiting, which is what makes it testable at all.
        @test parse_arguments(["-h"]).help
        @test parse_arguments(["--help"]).help
        @test parse_arguments(["prepare_forcing", "--config", "setup.jl", "--help"]).help
    end

    @testset "subcommand table" begin
        subcommands = FjordSim.CLI.subcommand_names()
        @test subcommands == [
            "prepare_bathymetry",
            "download_observations",
            "download_forcing",
            "prepare_forcing",
            "download_initial_state",
            "prepare_initial_state",
            "add_rivers",
            "download_boundary_data",
            "prepare_boundary_data",
            "download_atmosphere",
            "prepare_atmosphere",
            "run_simulation",
            "validate_simulation",
        ]
        for name in subcommands
            @test occursin(name, FjordSim.CLI.USAGE)  # the usage text cannot drift from the table
        end

        # Every subcommand resolves to a driver that takes a whole setup. This is the assertion that
        # catches a driver method that was never defined, without running any of them.
        config = FjordConfig(
            grid_config = test_grid_config(),
            bathymetry_config = test_bathymetry_config(),
            forcing_config = test_forcing_config(),
            boundary_data_config = test_boundaries_config(),
            atmosphere_config = test_atmosphere_config(),
            run_config = test_run_config(),
        )
        for name in subcommands
            @test hasmethod(FjordSim.CLI.subcommand_driver(name), Tuple{typeof(config)})
        end

        # The steps a setup offers come from its type, so a setup type with an input of a new kind
        # adds its own step by overloading `pipeline_steps` rather than editing the table.
        @test FjordSim.CLI.pipeline_steps(config) === FjordSim.CLI.SUBCOMMANDS
        extra_step = ["prepare_extra" => identity]
        @test FjordSim.CLI.subcommand_driver("prepare_extra", extra_step) === identity
        @test_throws ArgumentError FjordSim.CLI.subcommand_driver("prepare_forcing", extra_step)
    end

    @testset "main exit codes" begin
        # Exporting `main` would make Julia run the CLI after the body of any script that says
        # `using FjordSim` — including this test file.
        @test !(:main in names(FjordSim))
        @test FjordSim.main(["--help"]) === 0            # must be an exit code, not a driver's result
        @test FjordSim.main(["frobnicate", "--config", "setup.jl"]) == 2
        @test FjordSim.main(["prepare_forcing", "--config", "nordfjorden.jl"]) == 2
        @test FjordSim.main(String[]) == 2
    end

    @testset "opt-out no-ops" begin
        # Only the grid and the bathymetry are required: every other step is a no-op through the
        # FjordConfig arity for a setup naming no config for it, before any prerequisite is checked.
        # Rooted in a temporary directory so nothing can touch the real ~/FjordSim_data.
        mktempdir() do tmp
            config = FjordConfig(
                grid_config = test_grid_config(),
                bathymetry_config = test_bathymetry_config(data_root = tmp),
            )

            @test isnothing(download_forcing(config))
            @test isnothing(prepare_forcing(config))
            @test isnothing(download_initial_state(config))
            @test isnothing(prepare_initial_state(config))
            @test isnothing(add_rivers(config))
            @test isnothing(download_boundary_data(config))
            @test isnothing(prepare_boundary_data(config))
            @test isnothing(prepare_atmosphere(config))
            @test isnothing(download_atmosphere(config))
            # Both return on the `nothing` run config, before any prerequisite is checked, so
            # neither touches the empty temporary root.
            @test isnothing(build_simulation(config))
            @test isnothing(run_simulation(config))
            @test isnothing(validate_simulation(config))
            @test FjordSim.main(["add_rivers", "--config", joinpath(tmp, "unused.jl")]) == 2
        end
    end

    @testset "tee_output" begin
        # The tee returns the closure's value — that is how `main` gets its exit code back out — and
        # captures both streams into one file in the order they were written.
        mktempdir() do tmp
            log_file = joinpath(tmp, "tee.log")
            @test FjordSim.CLI.tee_output(log_file) do
                println("out-line")
                println(stderr, "err-line")
                42
            end == 42

            logged = read(log_file, String)
            @test occursin("out-line", logged)
            @test occursin("err-line", logged)
        end
    end

    @testset "the run log" begin
        # Only `run_simulation` is logged, so a failing prepare step is exit code 1 and leaves no file
        # behind at all. The config files below are evaluated in `Main`, so they build from the test
        # fixtures, rooted in `tmp`.
        mktempdir() do tmp
            config_file = joinpath(tmp, "config.jl")
            write(
                config_file,
                """
                FjordConfig(
                    grid_config = test_grid_config(),
                    bathymetry_config = test_bathymetry_config(data_root = raw"$tmp"),
                    forcing_config = test_forcing_config(data_root = raw"$tmp"),
                )
                """,
            )

            cd(tmp) do
                @test FjordSim.main(["prepare_forcing", "--config", config_file]) == 1
                @test isempty(filter(name -> startswith(name, "fjordsim"), readdir(tmp)))
            end
        end

        # The log goes beside the output it describes, tagged with the launch instant so runs stay
        # distinguishable, and takes the run config because that is where both come from.
        run_config = test_run_config()
        @test with_run_tag(() -> FjordSim.CLI.log_path(run_config)) ==
              joinpath(run_config.results_root, "fjordsim_$PINNED_RUN_TAG.log")

        # End to end: a failing `run_simulation` writes its log into the setup's results root and not
        # into the working directory, creating the directory if it does not exist yet. `build_simulation`
        # stops at the bathymetry prerequisite, which is as far as a run gets without data or a GPU.
        mktempdir() do tmp
            results = joinpath(tmp, "results")
            config_file = joinpath(tmp, "config.jl")
            write(
                config_file,
                """
                FjordConfig(
                    grid_config = test_grid_config(),
                    bathymetry_config = test_bathymetry_config(data_root = raw"$tmp"),
                    forcing_config = test_forcing_config(data_root = raw"$tmp"),
                    run_config = test_run_config(results_root = raw"$results"),
                )
                """,
            )

            cd(tmp) do
                @test !isdir(results)
                @test FjordSim.main(["run_simulation", "--config", config_file]) == 1
                @test isempty(filter(name -> startswith(name, "fjordsim"), readdir(tmp)))

                log_file = joinpath(results, "fjordsim_$(FjordSim.Simulations.LAUNCH_TAG[]).log")
                logged = read(log_file, String)
                @test occursin("Processed bathymetry", logged)
                @test occursin("Stacktrace", logged)
            end
        end

        # A setup naming no run config has nothing to log and no results root to log into, so
        # `run_simulation` stays a no-op that writes nothing.
        mktempdir() do tmp
            config_file = joinpath(tmp, "config.jl")
            write(
                config_file,
                """
                FjordConfig(
                    grid_config = test_grid_config(),
                    bathymetry_config = test_bathymetry_config(data_root = raw"$tmp"),
                    forcing_config = test_forcing_config(data_root = raw"$tmp"),
                )
                """,
            )

            cd(tmp) do
                @test FjordSim.main(["run_simulation", "--config", config_file]) == 0
                @test isempty(filter(name -> startswith(name, "fjordsim"), readdir(tmp)))
            end
        end
    end

    @testset "abbreviated stacktraces" begin
        # Stacktrace frames are reported with their type parameters abbreviated, the way the REPL does
        # it: a bare `showerror` spells out every one of them, which is what makes a trace through the
        # coupled model unreadable in the terminal and in the log alike.
        # Deep enough that the frame is past `STACKTRACE_WIDTH` spelled out: `type_depth_limit` only
        # abbreviates what does not fit.
        inner = Nested{Nested{Int,Float64},Nested{Float32,Bool}}
        exception, backtrace = try
            nested_failure(Nested{Nested{inner,inner},Nested{inner,inner}}())
        catch caught
            caught, catch_backtrace()
        end

        compact = sprint(io -> FjordSim.CLI.show_compact_error(io, exception, backtrace))
        verbose = sprint(io -> showerror(io, exception, backtrace))

        @test occursin("nested boom", compact)
        @test occursin("{…}", compact)
        @test occursin("abbreviated", compact)
        @test !occursin("{…}", verbose)
        @test length(compact) < length(verbose)
    end
end

@testset "Bathymetry" begin
    @testset "writer" begin
        mktempdir() do tmp
            architecture = CPU()
            z_faces = [-20.0, -10.0, 0.0]
            grid = LatitudeLongitudeGrid(
                architecture;
                size = (2, 3, 2),
                halo = (1, 1, 1),
                longitude = (10.0, 12.0),
                latitude = (59.0, 62.0),
                z = z_faces,
            )

            bottom_height = Field{Center, Center, Nothing}(grid)
            set!(bottom_height, [-15.0 -16.0 -17.0; -18.0 -19.0 -20.0])

            bathymetry_file = joinpath(tmp, "bathymetry_written.nc")
            @test_nowarn write_bathymetry_file(bathymetry_file, grid, bottom_height)

            ds = NCDataset(bathymetry_file)
            @test ds["lon"][:] == [10.5, 11.5]
            @test ds["lat"][:] == [59.5, 60.5, 61.5]
            @test ds["h"][:, :] == Float32[-15.0 -16.0 -17.0; -18.0 -19.0 -20.0]
            # z_faces must survive the write unchanged: no deepest face dropped, none added above the
            # surface.
            @test ds["z_faces"][:] == z_faces
            close(ds)

            # Full round-trip: grid -> file -> grid must preserve the vertical extent.
            reloaded = ImmersedBoundaryGrid(bathymetry_file, architecture, (1, 1, 1))
            @test collect(Oceananigans.Grids.znodes(reloaded.underlying_grid, Face())) == z_faces

            @test FjordSim.Bathymetry.vertical_faces(grid) == z_faces
            # Independent of the halo size.
            for halo_size in (1, 2, 3)
                deep_faces = [-450.0, -200.0, -50.0, 0.0]
                deep_grid = LatitudeLongitudeGrid(
                    architecture;
                    size = (4, 4, 3),
                    halo = (halo_size, halo_size, halo_size),
                    longitude = (10.0, 11.0),
                    latitude = (59.0, 60.0),
                    z = deep_faces,
                )
                @test FjordSim.Bathymetry.vertical_faces(deep_grid) == deep_faces
            end

            @test FjordSim.Bathymetry.contour_point_indices(10, 3) == [0, 3, 6, 9]
            @test FjordSim.Bathymetry.contour_point_indices(5, 3) == [0, 3, 4]
        end
    end

    @testset "gap filling" begin
        fill_diagonal_pairs = FjordSim.Bathymetry.fill_diagonal_pairs
        fill_secondary_diagonal_pairs = FjordSim.Bathymetry.fill_secondary_diagonal_pairs
        remove_isolated_sea_cells = FjordSim.Bathymetry.remove_isolated_sea_cells
        fill_isolated_land_cells = FjordSim.Bathymetry.fill_isolated_land_cells

        # top-left/bottom-right sea, top-right/bottom-left land -> fill top-right
        h = [-5.0 1.0; 1.0 -3.0]
        filled = fill_diagonal_pairs(h)
        @test filled[1, 2] == -4.0
        @test filled[1, 1] == -5.0
        @test filled[2, 1] == 1.0
        @test filled[2, 2] == -3.0
        @test fill_secondary_diagonal_pairs(h) == h  # opposite diagonal pattern doesn't match

        # top-right/bottom-left sea, top-left/bottom-right land -> fill top-left
        h2 = [1.0 -5.0; -3.0 1.0]
        filled2 = fill_secondary_diagonal_pairs(h2)
        @test filled2[1, 1] == -4.0
        @test filled2[1, 2] == -5.0
        @test filled2[2, 1] == -3.0
        @test filled2[2, 2] == 1.0
        @test fill_diagonal_pairs(h2) == h2  # opposite diagonal pattern doesn't match

        # interior sea cell surrounded by land on all 4 sides -> becomes land (0)
        h3 = [0.0 0.0 0.0; 0.0 -5.0 0.0; 0.0 0.0 0.0]
        replaced = remove_isolated_sea_cells(h3)
        @test replaced[2, 2] == 0.0
        @test replaced[1, :] == h3[1, :]  # boundary row untouched

        # a boundary sea cell is left alone even if it would otherwise qualify
        h4 = [0.0 -5.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
        @test remove_isolated_sea_cells(h4) == h4

        # interior land cell surrounded by sea on all 4 sides -> filled with neighbor mean
        h5 = [-1.0 -2.0 -1.0; -6.0 0.0 -8.0; -1.0 -4.0 -1.0]
        filled5 = fill_isolated_land_cells(h5)
        @test filled5[2, 2] == -5.0  # mean(-6, -2, -8, -4)
        @test filled5[1, :] == h5[1, :]  # boundary row untouched

        # a boundary land cell is left alone even if it would otherwise qualify
        h6 = [0.0 -1.0 0.0; -1.0 -1.0 -1.0; 0.0 -1.0 0.0]
        @test fill_isolated_land_cells(h6) == h6

        remove_narrow_passages = FjordSim.Bathymetry.remove_narrow_passages
        wet_component = FjordSim.Bathymetry.wet_component

        # The flood fill honours `blocked`, which is what lets one candidate be tested without
        # mutating the field first.
        channel = [-1.0 -1.0 -1.0 -1.0 -1.0]
        @test count(wet_component(channel, (1, 1), (0, 0))) == 5
        @test count(wet_component(channel, (1, 1), (1, 3))) == 2

        # A basin split by a peninsula along j = 4, cut through at (4, 4) by a one-cell canal. The
        # canal closes a loop, since the water either side of it is joined around both ends of the
        # peninsula, so it goes.
        #
        # Two details of the fixture are load-bearing. The water is at least two cells thick
        # everywhere else, because in a one-cell-wide ring *every* cell is a one-cell-wide passage.
        # And the peninsula is two cells thick, because `fill_isolated_land_cells` would flood a
        # one-cell-thick one before this stage ever saw it.
        loop = [
            -9.0 -9.0 -9.0 -9.0 -9.0 -9.0 -9.0
            -9.0 -9.0 -9.0  0.0 -9.0 -9.0 -9.0
            -9.0 -9.0 -9.0  0.0 -9.0 -9.0 -9.0
            -9.0 -9.0 -9.0 -2.0 -9.0 -9.0 -9.0
            -9.0 -9.0 -9.0  0.0 -9.0 -9.0 -9.0
            -9.0 -9.0 -9.0  0.0 -9.0 -9.0 -9.0
            -9.0 -9.0 -9.0 -9.0 -9.0 -9.0 -9.0
        ]
        opened = remove_narrow_passages(loop)
        @test opened[4, 4] == 0.0
        @test count(<(0), opened) == count(<(0), loop) - 1  # only the canal closed
        @test remove_narrow_passages(opened) == opened  # nothing left to close

        # The same one-cell canal when it is the *only* link between the two sides: kept, because
        # closing it would delete that water from the domain. This is what the connectivity test buys.
        pocket = [
            0.0  0.0  0.0  0.0  0.0  0.0 0.0
            0.0 -9.0 -9.0  0.0 -9.0 -9.0 0.0
            0.0 -9.0 -9.0 -2.0 -9.0 -9.0 0.0
            0.0 -9.0 -9.0  0.0 -9.0 -9.0 0.0
            0.0  0.0  0.0  0.0  0.0  0.0 0.0
        ]
        @test remove_narrow_passages(pocket) == pocket

        # Two canals through one isthmus, each redundant only while the other is open. Testing
        # candidates one at a time against the partially closed field closes exactly one; testing
        # them all at once against the input would close both and sever the two sides.
        pair = [
            0.0  0.0  0.0  0.0 0.0
            0.0 -9.0  0.0 -9.0 0.0
            0.0 -9.0 -2.0 -9.0 0.0
            0.0 -9.0  0.0 -9.0 0.0
            0.0 -9.0 -2.0 -9.0 0.0
            0.0 -9.0  0.0 -9.0 0.0
            0.0  0.0  0.0  0.0 0.0
        ]
        unlooped = remove_narrow_passages(pair)
        @test count(<(0), unlooped) == count(<(0), pair) - 1
        @test count(wet_component(unlooped, (2, 2), (0, 0))) == count(<(0), unlooped)  # still one basin

        # A two-cell-wide canal through the same isthmus is not narrow, so it is left alone: the
        # stage targets width, and two cells is the narrowest a resolved flow can occupy.
        wide = [
            -9.0 -9.0 -9.0 -9.0 -9.0 -9.0
            -9.0 -9.0 -9.0  0.0 -9.0 -9.0
            -9.0 -9.0 -9.0  0.0 -9.0 -9.0
            -9.0 -9.0 -9.0 -2.0 -9.0 -9.0
            -9.0 -9.0 -9.0 -2.0 -9.0 -9.0
            -9.0 -9.0 -9.0  0.0 -9.0 -9.0
            -9.0 -9.0 -9.0  0.0 -9.0 -9.0
            -9.0 -9.0 -9.0 -9.0 -9.0 -9.0
        ]
        @test remove_narrow_passages(wide) == wide

        fill_small_islands = FjordSim.Bathymetry.fill_small_islands

        # The dual of the canal: a three-cell, one-cell-wide *island* in mid-channel. Flow splits
        # around it and closes a loop just as a one-cell passage does, and one cell resolves nothing
        # about that flow.
        # `fill_isolated_land_cells` cannot take it — every cell of it has a land neighbour, so none
        # has the four wet ones that stage needs.
        island = [
            -9.0 -9.0 -9.0 -9.0 -9.0 -9.0 -9.0
            -9.0 -9.0 -9.0 -9.0 -9.0 -9.0 -9.0
            -9.0 -9.0 -9.0  0.0 -9.0 -9.0 -9.0
            -9.0 -9.0 -9.0  0.0 -9.0 -9.0 -9.0
            -9.0 -9.0 -9.0  0.0 -9.0 -9.0 -9.0
            -9.0 -9.0 -9.0 -9.0 -9.0 -9.0 -9.0
            -9.0 -9.0 -9.0 -9.0 -9.0 -9.0 -9.0
        ]
        @test fill_isolated_land_cells(island) == island
        @test fill_small_islands(island; max_cells = 3) == fill(-9.0, 7, 7)

        # The threshold is a hard one, and `0` — the default — disables the stage outright.
        @test fill_small_islands(island; max_cells = 2) == island
        @test fill_small_islands(island; max_cells = 0) == island

        # The patch takes one depth, the mean over the sea cells around it. For a single cell that is
        # exactly what `fill_isolated_land_cells` computes, which is the sense in which this stage
        # generalizes it from one cell to `max_cells`.
        uneven = [
            -2.0 -4.0 -2.0
            -6.0  0.0 -8.0
            -2.0 -4.0 -2.0
        ]
        @test fill_small_islands(uneven; max_cells = 1)[2, 2] == -5.5  # mean(-4, -6, -8, -4)
        @test fill_small_islands(uneven; max_cells = 1) == fill_isolated_land_cells(uneven)

        # Size is measured per component: the three-cell island goes and the six-cell reef beside it
        # stays. And the result needs no cleanup pass — every neighbour of a flooded patch is sea, so
        # nothing new is isolated either way.
        reef = [
            -9.0 -9.0 -9.0 -9.0 -9.0 -9.0 -9.0
            -9.0  0.0 -9.0 -9.0  0.0  0.0 -9.0
            -9.0  0.0 -9.0 -9.0  0.0  0.0 -9.0
            -9.0  0.0 -9.0 -9.0  0.0  0.0 -9.0
            -9.0 -9.0 -9.0 -9.0 -9.0 -9.0 -9.0
        ]
        patched = fill_small_islands(reef; max_cells = 3)
        @test all(<(0), patched[:, 2])                # the three-cell island is flooded
        @test patched[2:4, 5:6] == reef[2:4, 5:6]     # the six-cell reef is kept whole
        @test count(>=(0), patched) == 6
        @test fill_isolated_land_cells(remove_isolated_sea_cells(patched)) == patched

        # A patch of the very same size on the domain edge is kept whatever the threshold: land that
        # continues outside the domain can have only a few cells inside it, and flooding them would
        # open the domain into water that is not there.
        shore = [
             0.0  0.0 -9.0 -9.0 -9.0
             0.0 -9.0 -9.0 -9.0 -9.0
            -9.0 -9.0 -9.0 -9.0 -9.0
        ]
        @test fill_small_islands(shore; max_cells = 10) == shore

        snap_partial_bottom_cells = FjordSim.Bathymetry.snap_partial_bottom_cells

        # `PartialCellBottom` will not make a bottom cell thinner than `minimum_cell_fraction` of its
        # layer; it pushes the bottom *down* until the cell is that thick, so a sounding just below a
        # face gives a cell whose floor is somewhere the sounding never was, holding a fraction of the
        # water its neighbours hold. This stage moves the bottom up to the face instead, ending the
        # column a layer higher.
        faces = [-100.0, -75.0, -50.0, -25.0, -10.0, 0.0]
        soundings = [-51.31 -54.49 -57.72 -44.05]
        snapped = snap_partial_bottom_cells(soundings, faces; minimum_cell_fraction = 0.2)
        @test snapped[1] == -50.0   # fraction 0.052, raised to the face
        @test snapped[2] == -50.0   # fraction 0.180, raised
        @test snapped[3] == -57.72  # fraction 0.309, left alone
        @test snapped[4] == -44.05  # fraction 0.762, left alone

        # Land is never touched, and `0` disables the stage.
        mixed = [-51.31 0.0 5.0]
        @test snap_partial_bottom_cells(mixed, faces; minimum_cell_fraction = 0.2)[2:3] == [0.0, 5.0]
        @test snap_partial_bottom_cells(soundings, faces; minimum_cell_fraction = 0.0) == soundings

        # Two guards, so the stage can never dry a cell out or undercut the depth floor. A sliver in
        # the topmost layer would snap to z = 0, and one in the layer above `minimum_depth` would snap
        # through it; both keep their sliver instead and are floored by `PartialCellBottom` as before.
        guarded = [-1.5 -26.0]
        @test snap_partial_bottom_cells(guarded, faces; minimum_cell_fraction = 0.2) == [-1.5 -25.0]
        @test snap_partial_bottom_cells(
            guarded, faces; minimum_cell_fraction = 0.2, minimum_depth = 30.0,
        ) == guarded

        fill_bottom_pockets = FjordSim.Bathymetry.fill_bottom_pockets

        # A one-column pit two layers below its neighbours is raised a layer at a time until its
        # bottom cell has wet neighbours at its level; nothing else moves.
        shelf = fill(-20.0, 5, 5)
        pit = copy(shelf)
        pit[3, 3] = -60.0
        filled = fill_bottom_pockets(pit, faces)
        @test filled[3, 3] ≈ -25.0 atol = 1e-4
        @test filled[3, 3] >= -25.0  # the snap rounds away from the water
        @test filled[[1:2; 4:5], :] == shelf[[1:2; 4:5], :]

        # A trench open at both ends is a channel, not a pocket: each of its cells has two wet
        # neighbours at its level. Cells outside the domain count as wet.
        trench = copy(shelf)
        trench[:, 3] .= -40.0
        @test fill_bottom_pockets(trench, faces) == trench

        # The pit is kept when raising it would breach `minimum_depth`.
        @test fill_bottom_pockets(pit, faces; minimum_depth = 30.0)[3, 3] ≈ -50.0 atol = 1e-4

        fill_shallow_spikes = FjordSim.Bathymetry.fill_shallow_spikes
        limit_bottom_slope = FjordSim.Bathymetry.limit_bottom_slope

        # A cell far shallower than its neighbours is lifted to their median depth. This is the
        # artifact `minimum_depth` leaves behind: a sliver floored to a constant depth, still far
        # shallower than the water around it.
        spike = [-10.0 -10.0 -10.0; -10.0 -1.0 -10.0; -10.0 -10.0 -10.0]
        despiked = fill_shallow_spikes(spike; ratio = 0.5)
        @test despiked[2, 2] == -10.0
        @test despiked[1, :] == spike[1, :]  # everything else untouched

        # 60% of the neighbour median is above a 0.5 threshold, so it is left alone: the filter must
        # not shave genuine topography, only cells that disagree with their surroundings.
        mild = [-10.0 -10.0 -10.0; -10.0 -6.0 -10.0; -10.0 -10.0 -10.0]
        @test fill_shallow_spikes(mild; ratio = 0.5) == mild

        # A uniformly shallow region is not a spike — its neighbours are shallow too.
        shelf = [-2.0 -2.0 -2.0; -2.0 -1.5 -2.0; -2.0 -2.0 -2.0]
        @test fill_shallow_spikes(shelf; ratio = 0.5) == shelf

        # Land is never touched, and a cell with fewer than `min_neighbours` sea neighbours is skipped
        # so a single-cell inlet is not swallowed by the one neighbour it has.
        inlet = [0.0 0.0 0.0; 0.0 -1.0 -10.0; 0.0 0.0 0.0]
        @test fill_shallow_spikes(inlet; ratio = 0.5) == inlet
        @test fill_shallow_spikes(inlet; ratio = 0.5, min_neighbours = 1)[2, 2] == -10.0

        # Slope limiting moves each offending pair symmetrically, so the pair's depth sum — and hence
        # the domain's water volume — is unchanged, and the resulting r sits exactly at the limit.
        steep = reshape([-1.0, -9.0], 2, 1)
        limited = limit_bottom_slope(steep; max_slope_factor = 0.5)
        d1, d2 = -limited[1, 1], -limited[2, 1]
        @test d1 + d2 ≈ 10.0
        @test abs(d1 - d2) / (d1 + d2) ≈ 0.5
        @test d1 > 1.0 && d2 < 9.0  # shallow deepened, deep shoaled

        # Already within the limit: returned untouched.
        gentle = reshape([-9.0, -10.0], 2, 1)
        @test limit_bottom_slope(gentle; max_slope_factor = 0.5) == gentle

        # The floor wins over the slope limit — flattening a slope must not undo `minimum_depth`.
        @test all(<=(-2.0), limit_bottom_slope(steep; max_slope_factor = 0.5, minimum_depth = 2.0))

        # Land stays land, and the whole field converges below the limit within the pass cap.
        mixed = [-1.0 -40.0 0.0; -30.0 -2.0 -50.0; 0.0 -60.0 -1.0]
        smoothed = limit_bottom_slope(mixed; max_slope_factor = 0.4)
        @test smoothed[1, 3] == 0.0 && smoothed[3, 1] == 0.0
        for i in 1:3, j = 1:3
            smoothed[i, j] < 0 || continue
            for (di, dj) in ((1, 0), (0, 1))
                ii, jj = i + di, j + dj
                (ii <= 3 && jj <= 3) || continue
                smoothed[ii, jj] < 0 || continue
                here, there = -smoothed[i, j], -smoothed[ii, jj]
                @test abs(here - there) / (here + there) <= 0.4 + 1e-9
            end
        end

        # Every optional stage is opt-in: the default keeps the topological cleanup and nothing
        # else, which is what leaves every other source's bathymetry unchanged. Asserted on configs
        # built here rather than on the example setups', whose numbers are a per-fjord choice.
        smoothing_options = FjordSim.Bathymetry.smoothing_options
        jetty = [DepthCap(longitude = [10.1, 10.2], latitude = [59.1, 59.2], depth = 6.0)]
        @test smoothing_options(test_bathymetry_config()) == (
            open_boundary_land_cells = 0,
            max_island_cells = 0,
            close_narrow_passages = false,
            spike_ratio = 0.0,
            minimum_cell_fraction = 0.0,
            max_slope_factor = 0.0,
            minimum_depth = 0.0,
            preserve_sills = false,
            depth_caps = DepthCap[],
            raise_bottom_pockets = false,
            raise_boundary_pockets = false,
        )
        @test smoothing_options(test_bathymetry_config(
            open_boundary_land_cells = 5,
            max_island_cells = 6,
            close_narrow_passages = true,
            spike_ratio = 0.5,
            minimum_cell_fraction = 0.2,
            max_slope_factor = 0.4,
            minimum_depth = 2.0,
            preserve_sills = true,
            depth_caps = jetty,
            raise_bottom_pockets = true,
            raise_boundary_pockets = true,
        )) == (
            open_boundary_land_cells = 5,
            max_island_cells = 6,
            close_narrow_passages = true,
            spike_ratio = 0.5,
            minimum_cell_fraction = 0.2,
            max_slope_factor = 0.4,
            minimum_depth = 2.0,
            preserve_sills = true,
            depth_caps = jetty,
            raise_bottom_pockets = true,
            raise_boundary_pockets = true,
        )

        # smooth_bathymetry_gaps! round-trips a Field through the same pipeline
        architecture = CPU()
        grid = LatitudeLongitudeGrid(
            architecture;
            size = (3, 3, 1),
            halo = (1, 1, 1),
            longitude = (10.0, 11.0),
            latitude = (59.0, 60.0),
            z = [-10.0, 0.0],
        )
        raw = Float32[0.0 0.0 0.0; 0.0 -5.0 0.0; 0.0 0.0 0.0]
        bottom_height = Field{Center, Center, Nothing}(grid)
        set!(bottom_height, raw)

        FjordSim.Bathymetry.smooth_bathymetry_gaps!(bottom_height)

        expected =
            FjordSim.Bathymetry.fill_secondary_diagonal_pairs(FjordSim.Bathymetry.fill_diagonal_pairs(copy(raw)))
        for _ in 1:FjordSim.Bathymetry.BATHYMETRY_GAP_FILL_PASSES
            expected = fill_isolated_land_cells(remove_isolated_sea_cells(expected))
        end

        @test Array(interior(bottom_height, :, :, 1)) == expected

        # The passage stage is wired into smooth_bathymetry_gaps! and its effect survives the two
        # stages after it. The same canal shows why despiking cannot substitute: with the stage off,
        # `spike_ratio` still lifts the 2 m canal to its neighbours' depth — fixing the *depth* and
        # leaving the spurious connection wide open, which is the failure this stage exists for.
        canal_grid = LatitudeLongitudeGrid(
            CPU();
            size = (7, 7, 1),
            halo = (1, 1, 1),
            longitude = (10.0, 11.0),
            latitude = (59.0, 60.0),
            z = [-10.0, 0.0],
        )
        canal_field = Field{Center, Center, Nothing}(canal_grid)

        set!(canal_field, Float32.(loop))
        FjordSim.Bathymetry.smooth_bathymetry_gaps!(
            canal_field;
            close_narrow_passages = true,
            spike_ratio = 0.5,
            max_slope_factor = 0.5,
        )
        closed_canal = Array(interior(canal_field, :, :, 1))
        @test closed_canal[4, 4] >= 0                              # canal closed
        @test remove_narrow_passages(closed_canal) == closed_canal  # and nothing reopened it
        @test closed_canal[4, 3] == -9.0f0                          # neighbours untouched

        set!(canal_field, Float32.(loop))
        FjordSim.Bathymetry.smooth_bathymetry_gaps!(
            canal_field;
            close_narrow_passages = false,
            spike_ratio = 0.5,
            max_slope_factor = 0.5,
        )
        open_canal = Array(interior(canal_field, :, :, 1))
        @test open_canal[4, 4] == -9.0f0  # despiked to its neighbours' depth, still wet

        # The island stage is wired in and is opt-in the same way. Left at its default the whole
        # pipeline leaves the island standing, which is what keeps every source that configures
        # nothing unchanged: the topological cleanup cannot take it, because
        # `fill_isolated_land_cells` only ever fires on a single cell.
        island_field = Field{Center, Center, Nothing}(canal_grid)

        set!(island_field, Float32.(island))
        FjordSim.Bathymetry.smooth_bathymetry_gaps!(island_field)
        @test Array(interior(island_field, :, :, 1)) == Float32.(island)

        set!(island_field, Float32.(island))
        FjordSim.Bathymetry.smooth_bathymetry_gaps!(island_field; max_island_cells = 3)
        @test all(<(0), Array(interior(island_field, :, :, 1)))

        # --- clear_open_boundary_land ---
        clear_open_boundary_land = FjordSim.Bathymetry.clear_open_boundary_land

        # A headland reaching into the southern rows, plus an interior island the stage must leave
        # alone: it acts on a band, not on land in general.
        headland = fill(-20.0, 9, 9)
        headland[4:6, 1:3] .= 0.0
        headland[7, 7] = 0.0

        cleared = clear_open_boundary_land(headland, Val(:south); cells = 3)
        @test all(<(0), cleared[:, 1:3])         # the whole band is water
        @test cleared[7, 7] >= 0                 # the interior island survives
        @test all(==(-20.0), cleared[4:6, 1:3])  # flooded to the depth reaching them

        # Only the named edge is touched, and each edge is its own method. One land patch per edge,
        # each entirely inside its own band, so what each call leaves alone is unambiguous.
        corners = fill(-20.0, 9, 9)
        corners[5, 1] = 0.0     # south band
        corners[5, 9] = 0.0     # north band
        corners[1, 5] = 0.0     # west band
        corners[9, 5] = 0.0     # east band
        for (edge, cleared_cell, kept) in (
            (:south, (5, 1), ((5, 9), (1, 5), (9, 5))),
            (:north, (5, 9), ((5, 1), (1, 5), (9, 5))),
            (:west, (1, 5), ((5, 1), (5, 9), (9, 5))),
            (:east, (9, 5), ((5, 1), (5, 9), (1, 5))),
        )
            out = clear_open_boundary_land(corners, Val(edge); cells = 2)
            @test out[cleared_cell...] < 0
            @test all(cell -> out[cell...] >= 0, kept)
        end
        @test_throws ArgumentError clear_open_boundary_land(headland, Val(:up); cells = 3)

        # The fill relaxes rather than filling in one pass: a cell deep inside a cleared headland
        # has no wet neighbour to start with and inherits through the cells in front of it. Here the
        # only water is one cell beyond the band, so every filled cell traces back to it and the
        # innermost one needs the last round the loop allows.
        channel = zeros(3, 4)
        channel[2, 4] = -10.0
        filled_channel = clear_open_boundary_land(channel, Val(:south); cells = 3)
        @test all(<(0), filled_channel[:, 1:3])   # the whole band filled...
        @test all(==(-10.0), filled_channel[:, 1:3])  # ...all of it from the one wet cell
        @test filled_channel[2, 4] == -10.0       # and the source itself is untouched

        # Wired into the pipeline, opt-in, and a no-op when the setup names no open edge.
        band_grid = LatitudeLongitudeGrid(
            CPU();
            size = (9, 9, 1),
            halo = (1, 1, 1),
            longitude = (10.0, 11.0),
            latitude = (59.0, 60.0),
            z = [-10.0, 0.0],
        )
        band_field = Field{Center, Center, Nothing}(band_grid)
        band = fill(-20.0f0, 9, 9)
        band[4:6, 1:3] .= 0.0f0

        set!(band_field, band)
        FjordSim.Bathymetry.smooth_bathymetry_gaps!(band_field)
        @test any(>=(0), Array(interior(band_field, :, :, 1))[:, 1:3])

        set!(band_field, band)
        FjordSim.Bathymetry.smooth_bathymetry_gaps!(band_field; open_boundary_land_cells = 3)
        @test any(>=(0), Array(interior(band_field, :, :, 1))[:, 1:3])  # no edges named: no-op

        set!(band_field, band)
        FjordSim.Bathymetry.smooth_bathymetry_gaps!(
            band_field;
            open_boundary_land_cells = 3,
            edges = :south,
        )
        @test all(<(0), Array(interior(band_field, :, :, 1))[:, 1:3])

        # Several open edges clear together, which is what makes the stage work for a domain in the
        # open ocean rather than only for one with a single opening.
        set!(band_field, band)
        FjordSim.Bathymetry.smooth_bathymetry_gaps!(
            band_field;
            open_boundary_land_cells = 3,
            edges = (:south, :west),
        )
        both = Array(interior(band_field, :, :, 1))
        @test all(<(0), both[:, 1:3])
        @test all(<(0), both[1:3, :])

        # --- raise_open_boundary_pockets ---
        raise_open_boundary_pockets = FjordSim.Bathymetry.raise_open_boundary_pockets

        # Along each edge's boundary row: a pocket deeper than the cell inside it, an edge cell
        # shallower than it, and an edge cell with land inside it.
        for (edge, cell, inner) in (
            (:south, (i, j) -> (i, j), (i, j) -> (i, j + 1)),
            (:north, (i, j) -> (i, 7 - j), (i, j) -> (i, 6 - j)),
            (:west, (i, j) -> (j, i), (i, j) -> (j + 1, i)),
            (:east, (i, j) -> (7 - j, i), (i, j) -> (6 - j, i)),
        )
            pockets = fill(-20.0, 6, 6)
            pockets[cell(2, 1)...] = -30.0
            pockets[cell(3, 1)...] = -10.0
            pockets[inner(4, 1)...] = 1.0
            raised = raise_open_boundary_pockets(pockets, Val(edge))
            @test raised[cell(2, 1)...] == -20.0   # raised to the cell inside it
            @test raised[cell(3, 1)...] == -10.0   # already shallower: untouched
            @test raised[cell(4, 1)...] == 1.0     # land behind it: land
            changed = findall(raised .!= pockets)
            @test sort(changed) == sort(CartesianIndex.([cell(2, 1), cell(4, 1)]))
        end
        @test_throws ArgumentError raise_open_boundary_pockets(fill(-20.0, 6, 6), Val(:up))

        # Wired into the pipeline, opt-in, and a no-op when the setup names no open edge.
        pocket = fill(-5.0f0, 9, 9)
        pocket[1, 5] = -8.0f0
        for (kwargs, expected) in (
            ((; edges = :west), -8.0f0),
            ((; raise_boundary_pockets = true), -8.0f0),
            ((; raise_boundary_pockets = true, edges = (:south, :west)), -5.0f0),
        )
            set!(band_field, pocket)
            FjordSim.Bathymetry.smooth_bathymetry_gaps!(band_field; kwargs...)
            @test Array(interior(band_field, :, :, 1))[1, 5] == expected
        end
    end

    @testset "partial bottom cell snapping" begin
        snap_partial_bottom_cells = FjordSim.Bathymetry.snap_partial_bottom_cells
        snap_to_face = FjordSim.Bathymetry.snap_to_face

        # A face that is not representable in the stored precision must round *away* from the water,
        # never into it. -10.8 narrowed to Float32 is a hair below -10.8, and a column ending there
        # makes the layer beneath a bottom cell of ~5e-8 of its thickness — the very sliver the stage
        # exists to remove, in its worst form.
        @test Float64(Float32(-10.8)) < -10.8              # the hazard is real
        @test Float64(snap_to_face(Float32, -10.8)) >= -10.8
        @test snap_to_face(Float32, -10.8) === nextfloat(Float32(-10.8))
        @test snap_to_face(Float32, -14.5) === -14.5f0     # an exact face is left alone
        @test snap_to_face(Float64, -10.8) === -10.8       # and so is any face in full precision

        # End to end, and specifically through the narrowing: the pipeline computes in the grid's
        # float type but the file stores `BATHYMETRY_ELTYPE`, so what has to survive is the
        # *round-trip*. A Float64 snap that lands exactly on -10.8 does not.
        faces = [-20.0, -14.5, -10.8, -7.9, -3.7, 0.0]
        h = [-14.6 -10.9; -8.0 -3.8]                       # Float64, each a hair below a face
        snapped = snap_partial_bottom_cells(h, faces; minimum_cell_fraction = 0.2, minimum_depth = 2.0)

        for idx in eachindex(snapped)
            stored = Float64(FjordSim.Bathymetry.BATHYMETRY_ELTYPE(snapped[idx]))
            k = findfirst(n -> faces[n+1] > stored, 1:length(faces)-1)
            @test k !== nothing
            fraction = (faces[k+1] - stored) / (faces[k+1] - faces[k])
            @test fraction > 0.99                          # a full cell, not a fresh sliver
        end

        # The two guards stay total: a sliver in the topmost layer cannot be dried out, and one that
        # would breach `minimum_depth` is left for `PartialCellBottom` to floor as before.
        shallow = Float32[-0.05 -2.05]
        kept = snap_partial_bottom_cells(
            shallow, [-20.0, -2.0, 0.0]; minimum_cell_fraction = 0.2, minimum_depth = 5.0,
        )
        @test kept == shallow
    end

    @testset "slope limiting convergence" begin
        limit_bottom_slope = FjordSim.Bathymetry.limit_bottom_slope
        steepest_slope = FjordSim.Bathymetry.steepest_slope

        # A step the limiter has to work at: r = |100 - 2| / 102 = 0.96 against a limit of 0.2.
        step = [-2.0 -2.0 -2.0; -2.0 -100.0 -2.0; -2.0 -2.0 -2.0]
        limited = limit_bottom_slope(step; max_slope_factor = 0.2)
        depths = map(v -> v < 0 ? -v : NaN, limited)
        @test steepest_slope(depths) <= 0.2 * (1 + FjordSim.Bathymetry.SLOPE_LIMIT_TOLERANCE)

        # steepest_slope reads the field rather than the loop's own running maximum, and ignores
        # land: a pair straddling a land cell is not adjacent.
        split = [1.0 -10.0 NaN; NaN NaN NaN; 1.0 -1000.0 NaN]
        @test steepest_slope(map(v -> v < 0 ? -v : NaN, [-10.0 0.0 -1000.0])) == zero(Float64)
        @test steepest_slope([10.0 30.0]) == 0.5
    end

    @testset "sill preservation" begin
        preserve_sill_depths = FjordSim.Bathymetry.preserve_sill_depths

        # Two 100 m basins in the outer columns of a 5 x 3 target grid, joined along its middle row
        # by a channel the native grid, at twice the resolution, holds at 20 m between a 2 m flank.
        # A cell mean gives the channel 11 m: the sill the regrid made shallower than the source's.
        longitude, latitude = collect(1.0:5.0), collect(1.0:3.0)
        native_longitude, native_latitude = collect(0.75:0.5:5.25), collect(0.75:0.5:3.25)
        native_h = zeros(10, 6)
        native_h[[1, 2, 9, 10], :] .= -100
        native_h[3:8, 3] .= -20
        native_h[3:8, 4] .= -2
        native = (; longitude = native_longitude, latitude = native_latitude, h = native_h)

        regridded = zeros(5, 3)
        regridded[[1, 5], :] .= -100
        regridded[2:4, 2] .= -11

        restored = preserve_sill_depths(regridded, longitude, latitude, native)
        @test restored[2:4, 2] == fill(-20.0, 3)           # the channel is back at the source's sill
        @test restored[[1, 5], :] == regridded[[1, 5], :]  # the basins are untouched
        @test all(restored[2:4, [1, 3]] .== 0)             # and no land became water

        # A connection the grid already holds at the sill depth is left alone, and nothing is ever
        # made shallower.
        deep = copy(regridded)
        deep[2:4, 2] .= -25
        @test preserve_sill_depths(deep, longitude, latitude, native) == deep

        # A basin the grid does not reach below the sill is not resolved, so there is nothing to
        # connect it to.
        unresolved = copy(regridded)
        unresolved[5, :] .= -15
        @test preserve_sill_depths(unresolved, longitude, latitude, native) == unresolved

        # Two parallel channels on a 5 x 5 grid, each 20 m at the native resolution and 11 m after
        # the regrid: one is deepened, along the fewest cells, and the other is left as it was.
        native_h = zeros(10, 10)
        native_h[[1, 2, 9, 10], :] .= -100
        native_h[3:8, [3, 7]] .= -20
        native_h[3:8, [4, 8]] .= -2
        native = (; longitude = native_longitude, latitude = collect(0.75:0.5:5.25), h = native_h)
        regridded = zeros(5, 5)
        regridded[[1, 5], :] .= -100
        regridded[2:4, [2, 4]] .= -11

        restored = preserve_sill_depths(regridded, longitude, collect(1.0:5.0), native)
        @test count(restored .!= regridded) == 3
        @test sort([restored[3, 2], restored[3, 4]]) == [-20.0, -11.0]

        # Wired into smooth_bathymetry_gaps!, which takes the target cell centres from the field's
        # grid, and opt-in: without `preserve_sills` the native field is never read.
        grid = LatitudeLongitudeGrid(
            CPU();
            size = (5, 3, 1),
            halo = (1, 1, 1),
            longitude = (0.5, 5.5),
            latitude = (0.5, 3.5),
            z = [-200.0, 0.0],
        )
        native_h = zeros(10, 6)
        native_h[[1, 2, 9, 10], :] .= -100
        native_h[3:8, 3] .= -20
        native_h[3:8, 4] .= -2
        native = (; longitude = native_longitude, latitude = native_latitude, h = native_h)
        regridded = zeros(5, 3)
        regridded[[1, 5], :] .= -100
        regridded[2:4, 2] .= -11

        field = Field{Center, Center, Nothing}(grid)
        set!(field, regridded)
        FjordSim.Bathymetry.smooth_bathymetry_gaps!(field; preserve_sills = true, native)
        @test Array(interior(field, :, :, 1))[2:4, 2] == fill(-20.0, 3)

        set!(field, regridded)
        FjordSim.Bathymetry.smooth_bathymetry_gaps!(field)
        @test Array(interior(field, :, :, 1))[2:4, 2] == fill(-11.0, 3)
    end

    @testset "depth caps" begin
        cap_depths = FjordSim.Bathymetry.cap_depths
        # A 4×3 grid of 1° cells, 50 m deep, with land in the corner (4, 3).
        h = fill(-50.0, 4, 3)
        h[4, 3] = 1.0
        h[2, 2] = -3.0
        wall = DepthCap(longitude = [0.5, 3.9], latitude = [1.5, 1.5], depth = 6.0)
        capped = cap_depths(h, (0.0, 4.0), (0.0, 3.0), [wall])
        @test capped[:, 2] == [-6.0, -3.0, -6.0, -6.0]   # the 3 m cell stays shallower
        @test capped[:, [1, 3]] == h[:, [1, 3]]

        # A diagonal line marks every cell it passes through, so the cells it leaves on either
        # side meet only at corners and no face connects them.
        diagonal = DepthCap(longitude = [0.5, 2.5], latitude = [0.5, 2.5], depth = 6.0)
        capped = cap_depths(fill(-50.0, 3, 3), (0.0, 3.0), (0.0, 3.0), [diagonal])
        for i in 1:3
            @test capped[i, i] == -6.0
        end

        # Land and cells outside the domain are left alone.
        capped = cap_depths(h, (0.0, 4.0), (0.0, 3.0), [DepthCap(longitude = [3.5, 9.0], latitude = [2.5, 2.5], depth = 6.0)])
        @test capped[4, 3] == 1.0
        @test capped == h

        @test_throws ArgumentError DepthCap(longitude = [1.0], latitude = [1.0], depth = 6.0)
        @test_throws ArgumentError DepthCap(longitude = [1.0, 2.0], latitude = [1.0, 2.0], depth = -6.0)

        # Wired into smooth_bathymetry_gaps! after sill preservation: the cap survives the second
        # snap, as a partial cell at its own depth.
        grid = LatitudeLongitudeGrid(CPU(); size = (4, 3, 3), halo = (1, 1, 1), longitude = (0.0, 4.0),
                                     latitude = (0.0, 3.0), z = [-50.0, -8.0, -4.0, 0.0])
        bottom_height = Field{Center, Center, Nothing}(grid)
        set!(bottom_height, fill(-50.0f0, 4, 3))
        FjordSim.Bathymetry.smooth_bathymetry_gaps!(bottom_height; minimum_cell_fraction = 0.2,
                                                    depth_caps = [wall])
        @test interior(bottom_height, :, 2, 1) == fill(-6.0f0, 4)
        @test interior(bottom_height, :, 1, 1) == fill(-50.0f0, 4)
    end

    @testset "sounding gridding" begin
        # A basin sampled by one deep sounding inside a ring of shallow ones, the shape a chart's
        # selected soundings give a fjord basin. The cell holding the deep sounding has to keep its
        # depth: a mean over the nearest soundings would give it far less.
        ring = [(10.0 + 0.04cos(θ), 59.0 + 0.02sin(θ)) for θ in range(0, 2π; length = 13)[1:12]]
        points = [(10.0, 59.0), ring...]
        depths = [-150.0; fill(-20.0, 12)]

        region = FjordSim.Bathymetry.NativeRegion((9.95, 10.05), (58.975, 59.025), (21, 21, 1))
        gridded = ArchGDAL.importEPSG(4326; order = :trad) do srs
            ArchGDAL.create(ArchGDAL.getdriver("Memory")) do dataset
                ArchGDAL.createlayer(
                    name = "bathymetry_points",
                    dataset = dataset,
                    geom = ArchGDAL.wkbPoint,
                    spatialref = srs,
                ) do layer
                    ArchGDAL.addfielddefn!(layer, "z", ArchGDAL.OFTReal)
                    z = ArchGDAL.findfieldindex(layer, "z", false)
                    for ((x, y), depth) in zip(points, depths)
                        ArchGDAL.createfeature(layer) do feature
                            ArchGDAL.setfield!(feature, z, depth)
                            ArchGDAL.setgeom!(feature, 0, ArchGDAL.createpoint(x, y))
                        end
                    end
                    FjordSim.Bathymetry.grid_point_dataset(dataset, region)
                end
            end
        end

        @test size(gridded) == (21, 21)
        @test gridded[11, 11] < -140                 # the cell on the deep sounding keeps it
        @test minimum(gridded) >= -150               # and nothing is deeper than a sounding
        @test gridded[11, 11] == minimum(gridded)
    end

    @testset "NVE lake depth map" begin
        # A rectangular lake with a square island, one 20 m contour and one 100 m sounding, cached
        # the way `fetch_lake_features` caches the map service's answers, so nothing is downloaded.
        ring(λ₁, λ₂, φ₁, φ₂) = "[[$λ₁,$φ₁],[$λ₂,$φ₁],[$λ₂,$φ₂],[$λ₁,$φ₂],[$λ₁,$φ₁]]"
        collection(features...) = """{"type":"FeatureCollection","features":[$(join(features, ","))]}"""
        feature(geometry, properties) = """{"type":"Feature","geometry":$geometry,"properties":$properties}"""

        mktempdir() do tmp
            config = NVELakeBathymetryConfig(
                data_root = tmp, output_file = "bathymetry.nc", plot_file = "bathymetry.png",
                lake_number = 7, raw_resolution_factor = 2, interpolation_passes = 1,
            )
            mkpath(FjordSim.Bathymetry.lake_directory(config))
            path(kind) = FjordSim.Bathymetry.lake_feature_path(config, kind)
            write(path(:outline), collection(feature(
                """{"type":"Polygon","coordinates":[$(ring(10.0, 10.4, 59.0, 59.2)),$(ring(10.25, 10.3, 59.08, 59.12))]}""",
                """{"vatnlnr":7}""",
            )))
            write(path(:contours), collection(feature(
                """{"type":"LineString","coordinates":$(ring(10.05, 10.35, 59.03, 59.17))}""",
                """{"vatnlnr":7,"dybde_m":20.0}""",
            )))
            write(path(:points), collection(feature(
                """{"type":"Point","coordinates":[10.1,59.1]}""",
                """{"vatnlnr":7,"dybde_m":100.0}""",
            )))

            grid = LatitudeLongitudeGrid(
                CPU(); size = (25, 25, 1), longitude = (9.95, 10.45), latitude = (58.975, 59.225), z = (-200, 0),
            )
            dataset = bathymetry_dataset(grid, config)
            @test dataset isa FjordSim.Bathymetry.RawBathymetry
            @test size(dataset) == (50, 50, 1)

            raw_file = joinpath(dataset.default_download_directory, dataset.metadata_filename)
            longitude, latitude, z = NCDataset(raw_file) do ds
                Array(ds["lon"]), Array(ds["lat"]), Array(ds["z"])
            end
            inside(λ, φ, λ₁, λ₂, φ₁, φ₂) = λ₁ < λ < λ₂ && φ₁ < φ < φ₂
            lake = [inside(λ, φ, 10.0, 10.4, 59.0, 59.2) for λ in longitude, φ in latitude]
            island = [inside(λ, φ, 10.25, 10.3, 59.08, 59.12) for λ in longitude, φ in latitude]

            # Everything outside the shore, and the island, is land, and all the lake is water —
            # including any triangle the shore's own vertices span alone, which interpolates to 0 m.
            @test all(iszero, z[.!lake])
            @test all(iszero, z[island])
            @test all(<(0), z[lake .& .!island])
            # The deepest cell is the one by the sounding, and nothing is deeper than it.
            deepest = argmin(z)
            @test abs(longitude[deepest[1]] - 10.1) < 0.01 && abs(latitude[deepest[2]] - 59.1) < 0.005
            @test -100 <= minimum(z) < -90
        end
    end

    @testset "point sampling" begin
        # Synthetic dybdepunkt/dybdekurve-like layers in EPSG:25833, built on a Memory
        # dataset so this test needs no real Geonorge FileGDB.
        source_points = [(10000.0, 6_600_000.0), (10500.0, 6_600_500.0), (11000.0, 6_601_000.0)]
        source_depths = [5.0, -12.5, 30.0]

        contour_vertices =
            [(20000.0, 6_610_000.0), (20100.0, 6_610_100.0), (20200.0, 6_610_200.0), (20300.0, 6_610_300.0)]
        contour_depth = 42.0
        contour_stride = 2

        bathymetry_config = test_bathymetry_config(contour_stride = contour_stride)
        bounds = (0.0, 6_500_000.0, 100_000.0, 6_700_000.0)
        samples = FjordSim.Bathymetry.DepthSamples()
        xs, ys, bottom_heights = samples.xs, samples.ys, samples.bottom_heights

        ArchGDAL.importEPSG(25833; order = :trad) do source_srs
            ArchGDAL.create(ArchGDAL.getdriver("Memory")) do dataset
                ArchGDAL.createlayer(
                    name = "dybdepunkt",
                    dataset = dataset,
                    geom = ArchGDAL.wkbPoint,
                    spatialref = source_srs,
                ) do layer
                    ArchGDAL.addfielddefn!(layer, "dybde", ArchGDAL.OFTReal)
                    depth_index = ArchGDAL.findfieldindex(layer, "dybde", false)
                    for ((x, y), depth) in zip(source_points, source_depths)
                        ArchGDAL.createfeature(layer) do feature
                            ArchGDAL.setfield!(feature, depth_index, depth)
                            ArchGDAL.setgeom!(feature, 0, ArchGDAL.createpoint(x, y))
                            return nothing
                        end
                    end
                end

                ArchGDAL.createlayer(
                    name = "dybdekurve",
                    dataset = dataset,
                    geom = ArchGDAL.wkbMultiLineString,
                    spatialref = source_srs,
                ) do layer
                    ArchGDAL.addfielddefn!(layer, "dybde", ArchGDAL.OFTReal)
                    depth_index = ArchGDAL.findfieldindex(layer, "dybde", false)
                    wkt_points = join(("$x $y" for (x, y) in contour_vertices), ", ")
                    ArchGDAL.createfeature(layer) do feature
                        ArchGDAL.setfield!(feature, depth_index, contour_depth)
                        ArchGDAL.setgeom!(feature, 0, ArchGDAL.fromWKT("MULTILINESTRING (($wkt_points))"))
                        return nothing
                    end
                end

                FjordSim.Bathymetry.collect_depth_layer_coordinates!(
                    samples,
                    dataset,
                    "dybdepunkt",
                    bathymetry_config,
                    bounds;
                    geometry = :point,
                )
                FjordSim.Bathymetry.collect_depth_layer_coordinates!(
                    samples,
                    dataset,
                    "dybdekurve",
                    bathymetry_config,
                    bounds;
                    geometry = :line,
                )
            end
        end

        expected_contour_indices = FjordSim.Bathymetry.contour_point_indices(length(contour_vertices), contour_stride)
        n_points = length(source_points)

        @test length(xs) == n_points + length(expected_contour_indices)
        @test xs[1:n_points] == first.(source_points)
        @test ys[1:n_points] == last.(source_points)
        @test bottom_heights[1:n_points] == -abs.(source_depths)
        @test xs[n_points+1:end] == first.(contour_vertices[expected_contour_indices.+1])
        @test ys[n_points+1:end] == last.(contour_vertices[expected_contour_indices.+1])
        @test all(==(-abs(contour_depth)), bottom_heights[n_points+1:end])
    end

    @testset "sounding distance mask" begin
        far_from_points = FjordSim.Bathymetry.far_from_points
        metres_east(degrees, latitude) = degrees * 111_320 * cosd(latitude)

        # One sounding; cells due east of it and due north of it at known distances.
        longitude = [10.0, 10.01, 10.05]
        latitude = [59.0, 59.005, 59.01]
        far = far_from_points([10.0], [59.0], longitude, latitude, 1000.0)

        @test size(far) == (3, 3)
        @test !far[1, 1]
        @test metres_east(0.01, 59.0) < 1000 && !far[2, 1]
        @test far[3, 1]                                # 2.9 km east
        @test 0.005 * 110_574 < 1000 && !far[1, 2]
        @test far[1, 3]                                # 1.1 km north
        @test !far_from_points([10.0], [59.0], longitude, latitude, 1200.0)[1, 3]

        # A point just inside the distance but in a neighbouring bucket is still found.
        @test !far_from_points([10.0], [59.0 + 0.99 * 500 / 110_574], [10.0], [59.0], 500.0)[1, 1]
        @test all(far_from_points(Float64[], Float64[], longitude, latitude, 1000.0))
    end
end

@testset "Regridding" begin
    @testset "water mask" begin
        water_mask = FjordSim.Regridding.water_mask

        mktempdir() do tmp
            # A 4x2 channel deepening to the east. Column 1 is land, column 2's bottom sits inside
            # the deep cell (a partial cell), columns 3-4 are fully wet. Both rows are identical, so
            # the staggered assertions below can compare against the tracer row directly.
            (; grid) = immersed_test_grid(
                joinpath(tmp, "bathymetry.nc");
                size = (4, 2, 2),
                longitude = (10.0, 10.4),
                latitude = (59.0, 59.2),
                bottom_height = [0.0 0.0; -13.0 -13.0; -20.0 -20.0; -20.0 -20.0],
            )

            # The mask must agree with what the model treats as wet, which for PartialCellBottom is
            # decided by minimum_fractional_cell_height (0.2), not by a cell-centre test. Column 2's
            # deep cell keeps 7 m of its 10 m, so it is wet even though its centre (-15) is below the
            # bottom height (-13).
            tracer = water_mask(grid, Center, Center, :south)
            @test size(tracer) == (4, 2, 2)
            @test !tracer[1, 1, 1]      # land column, both levels
            @test !tracer[1, 1, 2]
            @test tracer[2, 1, 1]       # partial cell, still wet
            @test tracer[3, 1, 1]       # fully wet
            @test tracer[4, 1, 1]

            # A velocity face is land when either tracer cell it separates is land, matching
            # Oceananigans: a face against land is a wall.
            u = water_mask(grid, Face, Center, :south)
            @test size(u) == (5, 2, 2)
            @test !u[2, 1, 1]     # between land column 1 and wet column 2 -> wall
            @test u[3, 1, 1]      # between two wet columns
            @test !u[1, 1, 1]     # closed west wall
            @test !u[5, 1, 1]     # closed east wall

            # ...but an open boundary the config names must survive, because that is where the
            # setup puts its radiating NormalFlowBoundaryCondition and where `prepare_boundary_data`
            # samples the exterior velocity. peripheral_node alone marks it land, since the tracer
            # cell outside the domain is an inactive halo cell.
            v_south = water_mask(grid, Center, Face, :south)
            @test size(v_south) == (4, 3, 2)
            @test v_south[:, 1, :] == tracer[:, 1, :]      # southern row restored from the tracer row
            @test !any(v_south[:, 3, :])                   # northern row still a closed wall
            v_north = water_mask(grid, Center, Face, :north)
            @test !any(v_north[:, 1, :])                   # southern row now closed
            @test v_north[:, 3, :] == tracer[:, 2, :]      # northern row restored
            # A south edge must not touch the u mask, and a west edge must open its western column.
            @test water_mask(grid, Face, Center, :south)[1, 1, :] == [false, false]
            @test water_mask(grid, Face, Center, :west)[1, 1, :] == tracer[1, 1, :]

            # A setup naming no open-boundary data has no open edge: every lateral boundary stays the
            # closed wall `peripheral_node` calls it, which is the right reading with no exterior
            # state to read there.
            @test !any(water_mask(grid, Center, Face, nothing)[:, 1, :])
            @test !any(water_mask(grid, Center, Face, nothing)[:, 3, :])
            # ...and the tracer mask is edge-independent, which is why placing rivers needs no edge:
            # every `open_boundary_water!` method returns early unless the location is staggered
            # across its own edge.
            @test water_mask(grid, Center, Center, nothing) == water_mask(grid, Center, Center, :south)
            @test water_mask(grid, Center, Center, nothing) == water_mask(grid, Center, Center, :west)
        end
    end

    @testset "source chunk cache" begin
        record_chunks = FjordSim.Regridding.record_chunks

        # The cache must hold every chunk one record touches, which is the chunks across all but the
        # last dimension, partial edge chunks included, each a whole chunk once inflated.
        mktempdir() do tmp
            path = joinpath(tmp, "source.nc")
            NCDataset(path, "c") do ds
                defDim(ds, "X", 10)
                defDim(ds, "Y", 12)
                defDim(ds, "depth", 3)
                defDim(ds, "time", 8)
                defVar(ds, "temperature", Float32, ("X", "Y", "depth", "time"); chunksizes = [4, 5, 2, 2])
                defVar(ds, "zeta", Float64, ("X", "Y", "time"); chunksizes = [10, 12, 8])
                defVar(ds, "depth", Float32, ("depth",))
            end

            # temperature: 3 x 3 x 2 chunks of 4 x 5 x 2 x 2 Float32, 5760 bytes. zeta: one chunk of
            # 10 x 12 x 8 Float64, more bytes in fewer chunks, so each maximum comes from its own
            # variable. The contiguous `depth` needs no cache.
            @test record_chunks(path) == (count = 3 * 3 * 2, bytes = 10 * 12 * 8 * 8)
        end
    end
end

@testset "Forcing" begin
    @testset "preparation helpers" begin
        forcing_dimension_names = FjordSim.Regridding.forcing_dimension_names
        source_fill = FjordSim.Regridding.source_fill
        fill_source! = FjordSim.Regridding.fill_source!
        ProjectedSourceGrid = FjordSim.Regridding.ProjectedSourceGrid
        source_level_coordinate = FjordSim.Regridding.source_level_coordinate
        source_field_grid = FjordSim.Regridding.source_field_grid
        interpolate_to_target! = FjordSim.Regridding.interpolate_to_target!
        nearest_valid_map = FjordSim.Regridding.nearest_valid_map
        daily_time_steps = FjordSim.Forcing.daily_time_steps
        SourceRecord = FjordSim.Regridding.SourceRecord

        # Staggered variables are written on face dimensions, matching the layout
        # `forcing_from_file` builds its FieldTimeSeries with.
        @test forcing_dimension_names("T") == ("Nx", "Ny", "Nz", "time")
        @test forcing_dimension_names("S") == ("Nx", "Ny", "Nz", "time")
        @test forcing_dimension_names("u") == ("Nx_faces", "Ny", "Nz", "time")
        @test forcing_dimension_names("v") == ("Nx", "Ny_faces", "Nz", "time")

        # A source's depth levels are centres of a strongly non-uniform axis, which an Oceananigans
        # grid generally cannot put centres on — for the Norkyst-v3 hindcast's 25 levels no choice of
        # faces does. So the source grid's vertical axis is the level index, and target heights are
        # mapped onto it piecewise linearly; listed surface first, as the source files carry them.
        hindcast_depths = [
            0.0, 1, 2, 3, 5, 7, 10, 15, 25, 50, 65, 75, 100, 200, 300, 400, 500, 750, 1000, 1250, 1500,
            1750, 2000, 2250, 2500,
        ]
        source = ProjectedSourceGrid([0.0, 1.0, 2.0], [0.0, 1.0, 2.0], hindcast_depths, "")
        levels = source_level_coordinate(source, [-2500.0, -460.0, -12.5, -0.5, 0.0])
        @test levels[1] == 1                        # the deepest level is cell 1
        @test levels[2] ≈ 9.4                       # 40 % of the way from 500 m to 400 m
        @test levels[3] ≈ 18.5                      # halfway from 15 m to 10 m
        @test levels[4] ≈ 24.5
        @test levels[5] == length(hindcast_depths)  # the surface level is the last cell
        @test issorted(source_level_coordinate(source, collect(-2500.0:10.0:0.0)))

        # Through the interpolation kernel itself: a field linear in depth, set one value per level,
        # comes back exactly at heights between levels — the levels sit where the data is.
        grid = source_field_grid(source)
        field = Field{Center,Center,Center}(grid)
        set!(field, repeat(reshape(-reverse(hindcast_depths), 1, 1, :), 3, 3, 1))
        Oceananigans.fill_halo_regions!(field)
        heights = [-433.5, -333.0, -70.0, -12.5, -2.6, -0.5]
        output = zeros(Float32, 1, 1, length(heights))
        interpolate_to_target!(
            output, field, fill(1.0, 1, 1), fill(1.0, 1, 1),
            source_level_coordinate(source, heights), trues(1, 1, length(heights)), CPU(),
        )
        @test vec(output) ≈ Float32.(heights)

        # The source mask is filled before interpolation, because `interpolate` would otherwise
        # propagate NaN out of every stencil touching land. A masked cell takes its nearest valid
        # neighbour; a level with no data at all inherits the deepest level that has some. Nothing
        # may stay NaN — `interpolate` has no
        # NaN-awareness, and NumericalEarth's inpaint_mask! would have turned such a level into zeros.
        slab = Float32[
            1.0 2.0
            NaN 4.0
        ]
        slab = reshape(vcat(vec(slab), fill(NaN32, 4)), 2, 2, 2)   # level 2 entirely masked
        mask_fill = source_fill(isfinite.(slab))
        @test mask_fill.level_valid == [true, false]
        filled = fill_source!(copy(slab), mask_fill)
        @test count(isnan, filled) == 0
        @test filled[2, 1, 1] == 1.0f0             # nearest valid neighbour of the masked cell
        @test filled[:, :, 2] == filled[:, :, 1]   # dry level inherits the deepest level with data
        @test filled[1, 1, 1] == 1.0f0 && filled[2, 2, 1] == 4.0f0  # valid cells untouched
        @test_throws ErrorException source_fill(falses(2, 2, 2))  # no data anywhere
        @test_throws DimensionMismatch fill_source!(zeros(Float32, 3, 3, 3), mask_fill)

        # Below the source's bottom the target takes the nearest covered water of its own level
        # joined to it through the target's water, and otherwise the water above it. A channel of
        # six columns: a basin (1-2) behind a sill (3, surface only) and an open slope (4-6). The
        # source has the basin and column 4 only to 10 m; its fill alone gives the basin's 20 m the
        # outside water, 20 m of column 5.
        target_fill = FjordSim.Regridding.target_fill
        fill_target! = FjordSim.Regridding.fill_target!
        set_source_field! = FjordSim.Regridding.set_source_field!
        source = ProjectedSourceGrid(collect(1.0:6.0), [0.0, 1.0, 2.0], [0.0, 10.0, 20.0], "")
        valid = trues(6, 3, 3)
        valid[3, :, 2:3] .= false                    # the sill
        valid[[1, 2, 4], :, 3] .= false              # the source's basin and slope end at 10 m
        data = Float32[100level + i for i in 1:6, j in 1:3, level in 1:3]
        data[.!valid] .= NaN32
        mask_fill = source_fill(valid)
        field = Field{Center,Center,Center}(source_field_grid(source))
        set_source_field!(field, copy(data), mask_fill)
        mask = trues(6, 1, 3)                        # target levels from the bottom up: 20, 10, 0 m
        mask[3, 1, 1:2] .= false
        x, y = reshape(collect(1.0:6.0), 6, 1), fill(1.0, 6, 1)
        z = source_level_coordinate(source, [-20.0, -10.0, 0.0])
        output = zeros(Float32, 6, 1, 3)
        interpolate_to_target!(output, field, x, y, z, mask, CPU())
        @test output[1, 1, 1] == 305.0f0             # the source fill alone: the water outside
        fill_target!(output, target_fill(field.grid, x, y, z, mask, valid))
        @test output[1, 1, 1] == 201.0f0 && output[2, 1, 1] == 202.0f0  # the basin's own, from above
        @test output[4, 1, 1] == 305.0f0             # the slope: covered water of its level, joined
        @test output[5, 1, 1] == 305.0f0 && output[6, 1, 1] == 306.0f0  # covered cells untouched
        @test output[3, 1, 3] == 103.0f0             # the sill's surface, covered, untouched

        # `prepare_forcing` writes zero lambdas everywhere: the open boundary itself nudges towards
        # hourly exterior data, and an interior band relaxing the same variables would fight it.

        # Every cell resolves to the nearest valid source cell, so a fjord arm NorKyst treats as
        # land still receives data. Valid cells resolve to themselves.
        valid = falses(3, 3, 1)
        valid[2, 2, 1] = true
        @test all(==(Int32(5)), nearest_valid_map(valid, 1))  # 2 + (2 - 1) * 3
        valid[1, 1, 1] = true
        nearest = nearest_valid_map(valid, 1)
        @test nearest[1, 1] == 1
        @test nearest[2, 2] == 5
        @test nearest[3, 3] == 5  # closer to (2, 2) than to (1, 1)

        # A short month leaves a hole in the cyclical forcing period, so a missing day is the linear
        # blend of the records bracketing it rather than a copy of the previous one.
        records = [
            SourceRecord(DateTime(2020, 1, 1, 12), "a.nc", 1),
            SourceRecord(DateTime(2020, 1, 2, 12), "a.nc", 2),
            SourceRecord(DateTime(2020, 1, 5, 12), "b.nc", 7),
        ]
        steps = @test_logs (:warn,) daily_time_steps(records)
        @test [step.date for step in steps] == [DateTime(2020, 1, d, 12) for d in 1:5]
        # Present days read a single record.
        @test all(iszero(steps[n].weight) for n in (1, 2, 5))
        @test steps[2].lower === steps[2].upper === records[2]
        # The two missing days blend 2020-01-02 with 2020-01-05 at 1/3 and 2/3.
        @test steps[3].lower === records[2] && steps[3].upper === records[3]
        @test steps[3].weight ≈ 1 / 3
        @test steps[4].weight ≈ 2 / 3
        # A gap-free run needs no blending and emits no warning.
        contiguous = @test_logs daily_time_steps(records[1:2])
        @test [step.date for step in contiguous] == [record.date for record in records[1:2]]
        @test all(iszero(step.weight) for step in contiguous)

        # A gap longer than max_gap is still filled, but warned about separately: an archive can miss
        # whole weeks, and papering over those silently would mislead.
        long_gap = [records[1], SourceRecord(DateTime(2020, 1, 20, 12), "c.nc", 3)]
        @test_logs (:warn,) (:warn,) daily_time_steps(long_gap; max_gap = 6)
        @test_logs (:warn,) daily_time_steps(long_gap; max_gap = 30)  # only the summary warning

        # Sub-daily cadences are left alone rather than being collapsed onto a daily axis.
        hourly = [
            SourceRecord(DateTime(2020, 1, 1, 0), "a.nc", 1),
            SourceRecord(DateTime(2020, 1, 1, 1), "a.nc", 2),
        ]
        hourly_steps = @test_logs (:warn,) daily_time_steps(hourly)
        @test [step.date for step in hourly_steps] == [record.date for record in hourly]
        @test all(iszero(step.weight) for step in hourly_steps)
    end

    @testset "forcing terms" begin
        forcing_term_x_flux = FjordSim.Forcing.forcing_term_x_flux
        forcing_term_y_flux = FjordSim.Forcing.forcing_term_y_flux
        forcing_term_relax = FjordSim.Forcing.forcing_term_relax
        Ax = Oceananigans.Operators.Ax
        Ay = Oceananigans.Operators.Ay
        volume = Oceananigans.Operators.volume

        mktempdir() do tmp
            (; grid) = immersed_test_grid(joinpath(tmp, "bathymetry.nc"); size = (2, 3, 2))
            i, j, k = 1, 1, 1
            Ax_over_V = Ax(i, j, k, grid, Center(), Center(), Center()) /
                        volume(i, j, k, grid, Center(), Center(), Center())
            Ay_over_V = Ay(i, j, k, grid, Center(), Center(), Center()) /
                        volume(i, j, k, grid, Center(), Center(), Center())

            # Each formula is pinned against Oceananigans' own area/volume operators directly, rather
            # than re-deriving the expected numbers by hand.
            λ, flux = 3.7, 2.5
            @test forcing_term_x_flux(λ, flux, i, j, k, grid) == flux * Ax_over_V
            @test forcing_term_y_flux(λ, flux, i, j, k, grid) == flux * Ay_over_V

            field, value = 12.0, 5.0
            @test forcing_term_relax(0.3, value, i, j, k, grid, field) == -0.3 * (field - value)

            # The `ForcingFromFile` kernel routes to the matching term by λ's sign/magnitude. No
            # producer in this repo ever writes `|λ| > 1` (`prepare_forcing` writes zeros and the
            # rivers have a file of their own), so this is the only coverage of that routing.
            forcing_config = test_forcing_config(data_root = tmp)

            function forced_value(lambda)
                write_prepared_forcing(
                    forcing_path(forcing_config);
                    size = (2, 3, 2),
                    names = ("T",),
                    value = (name, index) -> 4.0f0,
                    lambda,
                )
                forcing = forcing_from_file(forcing_config; grid, tracers = (:T,))
                clock = (; time = 0.0)
                fields = (; T = zeros(Float64, 2, 3, 2))
                return forcing.T(i, j, k, grid, clock, fields)
            end

            @test forced_value(2.0f0) ≈ 4.0 * Ax_over_V     # λ > 1 -> x-flux
            @test forced_value(-2.0f0) ≈ 4.0 * Ay_over_V    # λ < -1 -> y-flux
            # λ read back from the (Float32-written) file is promoted to Float64 from the *rounded*
            # Float32 value, so the expected value is derived the same way rather than from a Float64
            # literal that would differ in the last bit.
            @test forced_value(0.3f0) ≈ -Float64(0.3f0) * (0.0 - 4.0)  # |λ| < 1 -> relaxation, field = 0
        end
    end

    @testset "file round-trip" begin
        mktempdir() do tmp
            (; grid) = immersed_test_grid(joinpath(tmp, "bathymetry.nc"); size = (2, 3, 2))

            forcing_config = test_forcing_config(data_root = tmp)

            # A file in exactly the layout prepare_forcing writes: staggered variables on
            # face dimensions, land as the NaN fill value, times decodable to DateTime.
            write_prepared_forcing(forcing_path(forcing_config); size = (2, 3, 2))

            # The config method resolves the path itself; the filepath method still works.
            forcing = forcing_from_file(forcing_config; grid, tracers = (:T, :S))
            @test forcing isa NamedTuple
            @test Set(keys(forcing)) == Set((:T, :S, :u, :v))
            @test forcing_from_file(; grid, filepath = forcing_path(forcing_config), tracers = (:T, :S)) isa NamedTuple

            # Only requested tracers are picked up, alongside the velocities.
            @test Set(keys(forcing_from_file(forcing_config; grid, tracers = (:T,)))) == Set((:T, :u, :v))

            # `simulation_forcing` is the hook `build_simulation` calls instead of a hardcoded
            # `forcing_from_file` — dispatched on the forcing config, taking the resolved filepath
            # rather than resolving it. Every built-in source shares the default, which just
            # forwards to `forcing_from_file`.
            @test Set(keys(simulation_forcing(
                forcing_config, grid, forcing_path(forcing_config), (:T, :S), nothing,
            ))) == Set((:T, :S, :u, :v))

            # A grid the file was not written for must be rejected rather than silently misread.
            other = immersed_test_grid(
                joinpath(tmp, "bathymetry_other.nc");
                size = (4, 3, 2),
                longitude = (10.0, 12.0),
                latitude = (59.0, 62.0),
            ).grid
            @test_throws DimensionMismatch forcing_from_file(
                forcing_config;
                grid = other,
                tracers = (:T, :S),
            )
        end
    end
end

@testset "Rivers" begin
    @testset "NVE rivers config" begin

        # Glomma is the reason an outlet names two stations: discharge at Solbergfoss and
        # temperature 40 km downstream at Sarpfossen, with no station carrying both.
        glomma = NVERiver(
            id = 1,
            name = "Glomma",
            longitude = 10.9709,
            latitude = 59.1859,
            discharge_station = "2.605.0",
            temperature_station = "2.1087.0",
        )
        # A small river taking only its location and its size: no temperature it can be trusted on,
        # and a stated mean discharge instead of a series.
        akerselva = NVERiver(
            id = 2,
            name = "Akerselva",
            longitude = 10.7604,
            latitude = 59.9010,
            mean_discharge = 3.0,
        )
        rivers = test_rivers_config(
            data_root = "/data/oslofjord",
            outlets = [glomma, akerselva],
            start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
            maximum_inflow_velocity = 1.0e-3,
        )

        @test rivers isa AbstractRiverConfig
        @test all(isconcretetype, fieldtypes(typeof(rivers)))
        @test all(isconcretetype, fieldtypes(NVERiver))

        @test river_forcing_path(rivers) == "/data/oslofjord/rivers_nve.nc"

        # The inflow speed is a stability bound on the setup's own grid and time step, so it has no
        # default to fall back on: a config that omits it fails at construction.
        @test_throws UndefKeywordError NVERiversConfig(
            data_root = "/data/oslofjord", outlets = [glomma], search_radius = 10,
            start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
        )

        # `river_locations` reads no file, so it works before anything is downloaded — which is what
        # lets the per-river hooks index back through it.
        locations = river_locations(rivers)
        @test [location.id for location in locations] == [1, 2]
        @test [location.name for location in locations] == ["Glomma", "Akerselva"]
        @test (locations[1].longitude, locations[1].latitude) == (10.9709, 59.1859)
        @test_throws ErrorException Rivers.nve_outlet(rivers, 99)

        # Only the series an outlet names are fetched, so an unnamed station costs no request.
        @test Rivers.nve_outlet_series(glomma) ==
              [(Rivers.NVE_WATER_TEMPERATURE, "2.1087.0"), (Rivers.NVE_DISCHARGE, "2.605.0")]
        @test isempty(Rivers.nve_outlet_series(akerselva))
        @test Rivers.nve_stations(Rivers.nve_outlets(rivers)) == ["2.1087.0", "2.605.0"]

        # Daily is the resolution the pipeline wants, since `river_series` matches by calendar date.
        url = Rivers.nve_observations_url(rivers, "2.605.0", Rivers.NVE_DISCHARGE, 2020)
        @test occursin("StationId=2.605.0", url)
        @test occursin("Parameter=1001", url)
        @test occursin("ResolutionTime=1440", url)
        # An ISO-8601 interval is mandatory: omitting it returns only the single latest record.
        @test occursin("ReferenceTime=2020-01-01/2021-01-01", url)

        mktempdir() do tmp
            keyed = test_rivers_config(
                data_root = tmp, outlets = [glomma],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                api_key = "stated",
                maximum_inflow_velocity = 1.0e-3,
            )
            @test Rivers.nve_api_key(keyed) == "stated"

            # A stated key wins over the environment; with neither, the error names the variable and
            # where to get a key, rather than surfacing as an HTTP 401 with an empty body.
            unkeyed = test_rivers_config(
                data_root = tmp, outlets = [glomma],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                maximum_inflow_velocity = 1.0e-3,
            )
            withenv(Rivers.NVE_API_KEY_VARIABLE => "from-env") do
                @test Rivers.nve_api_key(unkeyed) == "from-env"
                @test Rivers.nve_api_key(keyed) == "stated"
            end
            withenv(Rivers.NVE_API_KEY_VARIABLE => nothing) do
                @test_throws ErrorException Rivers.nve_api_key(unkeyed)
            end

            # A real response, cached the way `fetch_rivers` caches it. Note the 11:00 UTC stamp
            # on a daily mean — HydAPI's convention, and why matching is by calendar date — and the
            # `null` value on an otherwise gap-free axis.
            response = """
            {"currentLink":"…","apiVersion":"1.0","license":"https://data.norge.no/nlod/en",
             "itemCount":1,
             "data":[{"stationId":"2.1087.0","parameter":1003,"parameterName":"Vanntemperatur",
               "unit":"°C","serieVersionNo":1,"method":"Mean","observationCount":3,
               "observations":[
                 {"time":"2020-01-01T11:00:00Z","value":4.5,"correction":0,"quality":1},
                 {"time":"2020-01-02T11:00:00Z","value":null,"correction":0,"quality":1},
                 {"time":"2020-01-03T11:00:00Z","value":6.5,"correction":0,"quality":1}]}]}
            """
            path = Rivers.nve_observations_path(
                rivers, "2.1087.0", Rivers.NVE_WATER_TEMPERATURE, 2020,
            )
            @test endswith(path, "observations_2.1087.0_1003_2020.json")

            cached = test_rivers_config(
                data_root = tmp, outlets = [glomma],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                api_key = "stated",
                maximum_inflow_velocity = 1.0e-3,
            )
            mkpath(Rivers.nve_download_directory(cached))
            write(
                Rivers.nve_observations_path(
                    cached, "2.1087.0", Rivers.NVE_WATER_TEMPERATURE, 2020,
                ),
                response,
            )

            # A `null` value is dropped rather than carried as a marker, so two dates survive of
            # three records.
            records = Rivers.nve_daily_values(
                Rivers.nve_observations_path(
                    cached, "2.1087.0", Rivers.NVE_WATER_TEMPERATURE, 2020,
                ),
            )
            @test sort(collect(keys(records))) == [Date(2020, 1, 1), Date(2020, 1, 3)]
            @test records[Date(2020, 1, 1)] == 4.5

            # A series that exists but holds nothing in the requested window comes back as a
            # perfectly successful HTTP 200 carrying zero observations, so a status code cannot detect
            # it and `fetch_rivers` counts instead.
            empty_response = """
            {"apiVersion":"1.0","itemCount":1,
             "data":[{"stationId":"2.31.0","parameter":1003,"unit":"°C",
               "observationCount":0,"observations":[]}]}
            """
            empty_file = joinpath(tmp, "empty_window.json")
            write(empty_file, empty_response)
            @test Rivers.nve_observation_count(empty_file) == 0
            @test isempty(Rivers.nve_daily_values(empty_file))

            populated = joinpath(tmp, "populated.json")
            write(populated, response)
            @test Rivers.nve_observation_count(populated) == 3   # including the `null` one
            @test length(Rivers.nve_daily_values(populated)) == 2

            # A file with no `data` array at all counts as empty rather than throwing.
            @test Rivers.nve_observation_count(joinpath(tmp, "absent.json")) == 0

            # A JSON body starts `{`, so the download validator passes it — the check exists for an
            # HTML page served with HTTP 200, which starts `<`, and that page is rejected and
            # removed rather than left to masquerade as data. So is an empty body.
            json_file = joinpath(tmp, "response.json")
            write(json_file, response)
            @test Rivers.validate_river_download(json_file, "https://example.invalid") == json_file
            page = joinpath(tmp, "page.json")
            write(page, "<!DOCTYPE html>\n<html><title>Log in</title></html>")
            @test_throws ErrorException Rivers.validate_river_download(page, "https://example.invalid")
            @test !isfile(page)
            blank = joinpath(tmp, "blank.json")
            write(blank, "")
            @test_throws ErrorException Rivers.validate_river_download(blank, "https://example.invalid")

            # `river_series` matches by calendar date and fills the one-day hole from its nearest
            # neighbour, so a single missing observation is noise rather than a step with no Rivers.
            times = [DateTime(2020, 1, 1, 12), DateTime(2020, 1, 2, 12), DateTime(2020, 1, 3, 12)]
            series = @test_logs (:warn, r"Filled 1 of 3") river_series(cached, times)
            @test sort(collect(keys(series))) == ["S", "T"]
            @test series["T"][1, 1] == 4.5f0
            @test series["T"][1, 3] == 6.5f0
            @test isfinite(series["T"][1, 2])          # filled, not left as a hole
            @test series["T"][1, 2] ∈ (4.5f0, 6.5f0)
            # S is the constant, at every river and every step, because a river is fresh.
            @test all(iszero, series["S"])
            @test size(series["S"]) == (1, 3)

            # A river cannot be left without a temperature — the inflow has no "carries the water
            # it enters" — so a window no outlet has a record in is an error naming the fix.
            @test_throws "temperature_station" river_series(cached, [DateTime(2021, 6, 1)])

            # An outlet naming no temperature station is the documented escape for an untrustworthy
            # sensor: it borrows the gauged outlets' temperature, date by date.
            mixed = test_rivers_config(
                data_root = tmp, outlets = [glomma, akerselva],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                api_key = "stated",
                maximum_inflow_velocity = 1.0e-3,
            )
            series = @test_logs (:warn, r"Filled 1 of 3") (:info, r"Akerselva has no temperature") (
                river_series(mixed, times)
            )
            @test series["T"][2, :] == series["T"][1, :]
            @test all(iszero, series["S"])

            # With nothing gauged at all there is no temperature to borrow.
            quiet = test_rivers_config(
                data_root = tmp, outlets = [akerselva],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                api_key = "stated",
                maximum_inflow_velocity = 1.0e-3,
            )
            @test_throws "temperature_station" river_series(quiet, times)

            # A reading below fresh water's freezing point is a sensor under ice, not liquid water,
            # and is raised to 0 °C; the rest of the series is untouched.
            frozen_response = replace(
                replace(replace(response, "2.1087.0" => "2.43.0"), "\"value\":4.5" => "\"value\":-1.3"),
                "\"value\":null" => "\"value\":0.4",
            )
            write(
                Rivers.nve_observations_path(cached, "2.43.0", Rivers.NVE_WATER_TEMPERATURE, 2020),
                frozen_response,
            )
            frozen = test_rivers_config(
                data_root = tmp,
                outlets = [NVERiver(
                    id = 1, name = "Glomstadfoss", longitude = 11.3, latitude = 60.8,
                    temperature_station = "2.43.0", mean_discharge = 100.0,
                )],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                api_key = "stated", maximum_inflow_velocity = 1.0e-3,
            )
            series = @test_logs (:info, r"Glomstadfoss: 1 daily temperature below 0 °C") river_series(frozen, times)
            @test series["T"][1, :] == Float32[0, 0.4, 6.5]

            # A missing cache names the step that fills it rather than failing on a JSON read.
            absent = test_rivers_config(
                data_root = tmp, outlets = [glomma],
                start_date = DateTime(2019, 1, 1), stop_date = DateTime(2020, 1, 1),
                api_key = "stated",
                maximum_inflow_velocity = 1.0e-3,
            )
            @test_throws ErrorException river_series(absent, times)

            # The discharge, cached the same way: Solbergfoss with one missing day.
            discharge_response = """
            {"apiVersion":"1.0","itemCount":1,
             "data":[{"stationId":"2.605.0","parameter":1001,"unit":"m³/s","observationCount":3,
               "observations":[
                 {"time":"2020-01-01T11:00:00Z","value":900.0,"correction":0,"quality":1},
                 {"time":"2020-01-02T11:00:00Z","value":null,"correction":0,"quality":1},
                 {"time":"2020-01-03T11:00:00Z","value":1100.0,"correction":0,"quality":1}]}]}
            """
            write(
                Rivers.nve_observations_path(cached, "2.605.0", Rivers.NVE_DISCHARGE, 2020),
                discharge_response,
            )

            # A gauge gives the river its daily series, by calendar date, with the hole filled from
            # the nearest day — the one rule that carries the floods into the run.
            discharge = @test_logs (:warn, r"Filled 1 of 3") match_mode = :any river_discharge(cached, times)
            @test size(discharge) == (1, 3)
            @test discharge[1, 1] == 900.0
            @test discharge[1, 3] == 1100.0
            @test discharge[1, 2] ∈ (900.0, 1100.0)

            # `discharge_fraction` scales whatever answered, so two mouths can share one gauge.
            halved = test_rivers_config(
                data_root = tmp,
                outlets = [NVERiver(
                    id = 1, name = "Glomma", longitude = 10.9709, latitude = 59.1859,
                    discharge_station = "2.605.0", discharge_fraction = 0.5,
                )],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                api_key = "stated",
                maximum_inflow_velocity = 1.0e-3,
            )
            @test river_discharge(halved, times)[1, [1, 3]] == [450.0, 550.0]

            # A stated `mean_discharge` outranks the gauge, and is constant in time.
            stated = test_rivers_config(
                data_root = tmp,
                outlets = [NVERiver(
                    id = 1, name = "Glomma", longitude = 10.9709, latitude = 59.1859,
                    discharge_station = "2.605.0", mean_discharge = 5.0,
                )],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                api_key = "stated",
                maximum_inflow_velocity = 1.0e-3,
            )
            @test river_discharge(stated, times) == fill(5.0, 1, 3)
            @test river_discharge(quiet, times) == fill(3.0, 1, 3)
            @test Rivers.nve_mean_discharge(quiet, akerselva) == (3.0, "the config")

            # A lake outlet removes what the other rivers bring in, less what the lake stores: the
            # level rises 0.1 m a day, with the middle day missing and interpolated.
            level_response = """
            {"apiVersion":"1.0","itemCount":1,
             "data":[{"stationId":"2.101.0","parameter":1000,"unit":"m","observationCount":3,
               "observations":[
                 {"time":"2020-01-01T11:00:00Z","value":120.0,"correction":0,"quality":1},
                 {"time":"2020-01-02T11:00:00Z","value":null,"correction":0,"quality":1},
                 {"time":"2020-01-03T11:00:00Z","value":120.2,"correction":0,"quality":1}]}]}
            """
            write(
                Rivers.nve_observations_path(cached, "2.101.0", Rivers.NVE_WATER_LEVEL, 2020),
                level_response,
            )
            area = 1.0e6
            outlet = NVERiver(
                id = 2, name = "Outlet", longitude = 10.6, latitude = 59.6,
                level_station = "2.101.0", level_area = area,
            )
            @test (Rivers.NVE_WATER_LEVEL, "2.101.0") in Rivers.nve_outlet_series(outlet)
            lake = test_rivers_config(
                data_root = tmp, outlets = [akerselva, outlet],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                api_key = "stated",
                maximum_inflow_velocity = 1.0e-3,
            )
            storage = area * 0.1 / 86400
            @test river_discharge(lake, times) ≈ [fill(3.0, 1, 3); fill(storage - 3.0, 1, 3)]

            # A level rising faster than the inflows explain would need water entering through the
            # outlet, which it does not carry.
            dry = test_rivers_config(
                data_root = tmp,
                outlets = [
                    NVERiver(id = 1, name = "Trickle", longitude = 10.5, latitude = 59.5, mean_discharge = 1.0),
                    outlet,
                ],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                api_key = "stated", maximum_inflow_velocity = 1.0e-3,
            )
            @test (@test_logs (:warn, r"rises faster") match_mode = :any river_discharge(dry, times))[2, :] ==
                  zeros(3)

            # An outlet needs the lake's area, and a config closes one budget.
            @test_throws ArgumentError NVERiver(
                id = 3, name = "No area", longitude = 10.6, latitude = 59.6, level_station = "2.101.0",
            )
            twice = test_rivers_config(
                data_root = tmp, outlets = [outlet, Rivers.nve_river_with_id(outlet, 3)],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                api_key = "stated", maximum_inflow_velocity = 1.0e-3,
            )
            @test_throws "only one may" river_discharge(twice, times)

            # With neither, the catchment normal the outlet was discovered with, constant in time —
            # what lets a river with no gauge still enter at its own size.
            normal = test_rivers_config(
                data_root = tmp,
                outlets = [NVERiver(
                    id = 3, name = "Ungauged", longitude = 10.5, latitude = 59.5,
                    catchment_discharge = 7.0,
                )],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                api_key = "stated",
                maximum_inflow_velocity = 1.0e-3,
            )
            @test river_discharge(normal, times) == fill(7.0, 1, 3)

            # A river of unknown size is an error naming it: there is no neutral volume to add.
            sizeless = test_rivers_config(
                data_root = tmp,
                outlets = [NVERiver(id = 4, name = "Sizeless", longitude = 10.5, latitude = 59.5)],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                api_key = "stated",
                maximum_inflow_velocity = 1.0e-3,
            )
            @test_throws "Sizeless" river_discharge(sizeless, times)

            # A gauge whose cached years hold nothing in the window means the config's period does
            # not cover it — an error, not a silent fall through to the normal.
            @test_throws ErrorException river_discharge(cached, [DateTime(2021, 6, 1)])

            # A named discharge station whose year was never downloaded is an error naming the step
            # that fills the cache.
            @test_throws ErrorException river_discharge(absent, times)

            # HydAPI is asked for the years the config's period touches, its end exclusive: a period
            # ending at midnight on 1 January asks nothing of the year after.
            fall = test_rivers_config(
                data_root = tmp, outlets = [glomma], maximum_inflow_velocity = 1.0e-3,
                start_date = DateTime(2024, 10, 1), stop_date = DateTime(2027, 1, 1),
            )
            @test Rivers.nve_years(fall) == 2024:2026
        end
    end

    @testset "NVE outlet discovery" begin
        seconds_per_year = Rivers.NVE_SECONDS_PER_YEAR
        runoff(discharge) = discharge * seconds_per_year / 1e6

        # A hand-built ELVIS network, in the reduced form `nve_download_network` caches. No network
        # access: the map services are exercised only through the parsing and derivation below.
        #
        #   001.Z  a two-segment chain, so only its downstream end is a mouth
        #   002.Z  a single small segment, below the threshold in one of the cases
        #   003.Z  two mouths in one catchment — the distributary case
        #   004.Z  a mouth outside the domain, which `margin` is what makes possible
        #   999.Z  a mouth whose catchment REGINE does not call sea-draining
        segment(start, stop, catchment, number, strahler) = Dict{String,Any}(
            "start" => collect(start),
            "stop" => collect(stop),
            "vnrnfelt" => catchment,
            "vassdragsnr" => number,
            "strahler" => strahler,
        )
        segments = [
            segment((10.1, 59.1), (10.2, 59.2), "001.Z", "001.A", 5),
            segment((10.2, 59.2), (10.3, 59.3), "001.Z", "001.B", 6),
            segment((10.5, 59.5), (10.6, 59.6), "002.Z", "002.A", 3),
            segment((10.7, 59.7), (10.75, 59.75), "003.Z", "003.A", 4),
            segment((10.8, 59.7), (10.85, 59.75), "003.Z", "003.B", 2),
            segment((11.5, 59.5), (11.6, 59.6), "004.Z", "004.A", 4),
            segment((10.4, 59.4), (10.45, 59.45), "999.Z", "999.A", 3),
        ]
        catchments = Dict{String,Any}(
            "001.Z" => Dict{String,Any}("name" => "Storelva", "qnormal_mm3aar" => runoff(100.0)),
            "002.Z" => Dict{String,Any}("name" => "Lilleelva", "qnormal_mm3aar" => runoff(1.0)),
            "003.Z" => Dict{String,Any}("name" => "Toelva", "qnormal_mm3aar" => runoff(10.0)),
            "004.Z" => Dict{String,Any}("name" => "Utenfor", "qnormal_mm3aar" => runoff(10.0)),
        )
        domain = (10.0, 59.0, 11.0, 60.0)

        fixture(tmp; kwargs...) = begin
            config = test_rivers_config(;
                data_root = tmp, outlets = NVERiver[],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                maximum_inflow_velocity = 1.0e-3, kwargs...,
            )
            Rivers.nve_write_cache(Rivers.nve_catchment_path(config), domain, "catchments", catchments)
            Rivers.nve_write_cache(Rivers.nve_network_path(config), domain, "segments", segments)
            config
        end

        # `Q̄` from a catchment's normal annual runoff, and the guard on a catchment that has none.
        @test Rivers.nve_catchment_discharge(catchments["001.Z"]) ≈ 100.0
        @test isnothing(Rivers.nve_catchment_discharge(Dict{String,Any}()))
        @test isnothing(Rivers.nve_catchment_discharge(Dict{String,Any}("qnormal_mm3aar" => 0)))

        # A segment's two ends, from either GeoJSON line shape. The parts of a `MultiLineString`
        # are consecutive, so flattening them still leaves the feature's own two ends first and
        # last — which is why it is flattened rather than rejected.
        line = Dict{String,Any}(
            "geometry" => Dict{String,Any}(
                "type" => "LineString",
                "coordinates" => [[10.0, 59.0], [10.5, 59.5], [11.0, 60.0]],
            ),
        )
        multi = Dict{String,Any}(
            "geometry" => Dict{String,Any}(
                "type" => "MultiLineString",
                "coordinates" => [[[10.0, 59.0], [10.5, 59.5]], [[10.5, 59.5], [11.0, 60.0]]],
            ),
        )
        @test Rivers.nve_segment_endpoints(line) == ((10.0, 59.0), (11.0, 60.0))
        @test Rivers.nve_segment_endpoints(multi) == ((10.0, 59.0), (11.0, 60.0))
        @test isnothing(Rivers.nve_segment_endpoints(Dict{String,Any}()))

        # The query box is the domain grown on every side; the filter box is the domain itself.
        @test Rivers.nve_grown_domain(domain, 0.25) == (9.75, 58.75, 11.25, 60.25)

        mktempdir() do tmp
            # With no `minimum_discharge` nothing is discovered and nothing is read, so a config that
            # states its own outlets is unaffected.
            stated = test_rivers_config(
                data_root = tmp,
                outlets = [NVERiver(id = 7, name = "Manual", longitude = 10.5, latitude = 59.5)],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                maximum_inflow_velocity = 1.0e-3,
            )
            @test Rivers.nve_outlets(stated) == stated.outlets
            @test [location.id for location in river_locations(stated)] == [7]
        end

        mktempdir() do tmp
            config = fixture(tmp; minimum_discharge = 0.5)

            # 003.Z reaches the sea twice inside the domain, which is warned about rather than
            # silently halved: a real distributary is exactly what a setup would want to override.
            outlets = @test_logs (:warn, r"reaches the sea at 2 places") match_mode = :any Rivers.nve_outlets(config)

            # Three mouths: the chain's downstream end, the higher-Strahler of 003.Z's two, and the
            # small one. 004.Z is outside the domain and 999.Z has no sea-draining catchment.
            @test [outlet.vassdragsnr for outlet in outlets] == ["001.B", "003.A", "002.A"]
            # Ids are the discharge rank, so an id also says how large a river is.
            @test [outlet.id for outlet in outlets] == [1, 2, 3]
            @test [outlet.name for outlet in outlets] == ["Storelva", "Toelva", "Lilleelva"]
            @test [outlet.catchment_discharge for outlet in outlets] ≈ [100.0, 10.0, 1.0]
            # The mouth is the segment's downstream end, not its start.
            @test (outlets[1].longitude, outlets[1].latitude) == (10.3, 59.3)
            @test (outlets[2].longitude, outlets[2].latitude) == (10.75, 59.75)
            # A discovered outlet takes no gauge at all: a river with no station still enters at its
            # own size, through `catchment_discharge`.
            @test all(isempty(outlet.discharge_station) for outlet in outlets)
            @test isnan(outlets[1].mean_discharge)

            # Every hook derives the same outlets again, and the warning is not repeated.
            @test_logs (:warn, r"reaches the sea at 2 places") begin
                @test isequal(Rivers.nve_outlets(config), outlets)
                @test isequal(Rivers.nve_outlets(config), outlets)
            end
            @test [location.name for location in river_locations(config)] ==
                  ["Storelva", "Toelva", "Lilleelva"]

            # The catchment normal is rule 3, and `discharge_fraction` scales whatever answered.
            discharge, source = Rivers.nve_mean_discharge(config, outlets[1])
            @test discharge ≈ 100.0
            @test occursin("REGINE", source)
            halved = Rivers.nve_river_with_id(
                NVERiver(
                    vassdragsnr = "001.B", name = "Half", longitude = 10.3, latitude = 59.3,
                    discharge_fraction = 0.25, catchment_discharge = 100.0,
                ),
                1,
            )
            scaled, scaled_source = Rivers.nve_mean_discharge(config, halved)
            @test scaled ≈ 25.0
            @test occursin("scaled by 0.25", scaled_source)
        end

        mktempdir() do tmp
            # A higher threshold drops the small river, and the ranks close up behind it.
            config = fixture(tmp; minimum_discharge = 5.0)
            outlets = @test_logs (:warn,) match_mode = :any Rivers.nve_outlets(config)
            @test [outlet.vassdragsnr for outlet in outlets] == ["001.B", "003.A"]
            @test [outlet.id for outlet in outlets] == [1, 2]
        end

        mktempdir() do tmp
            # Two rivers of exactly equal size, which real catchments can be. `terminals` is a `Dict`,
            # so discharge alone would let them swap ids between runs, and an id is what a log line,
            # a plot legend and `nve_outlet` all identify a river by.
            tied_segments = [
                segment((10.1, 59.1), (10.2, 59.2), "010.Z", "010.B", 4),
                segment((10.3, 59.1), (10.4, 59.2), "020.Z", "020.A", 4),
            ]
            tied_catchments = Dict{String,Any}(
                "010.Z" => Dict{String,Any}("name" => "Bekk B", "qnormal_mm3aar" => runoff(2.0)),
                "020.Z" => Dict{String,Any}("name" => "Bekk A", "qnormal_mm3aar" => runoff(2.0)),
            )
            config = test_rivers_config(
                data_root = tmp, outlets = NVERiver[],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                minimum_discharge = 0.5,
                maximum_inflow_velocity = 1.0e-3,
            )
            Rivers.nve_write_cache(
                Rivers.nve_catchment_path(config), domain, "catchments", tied_catchments,
            )
            Rivers.nve_write_cache(
                Rivers.nve_network_path(config), domain, "segments", tied_segments,
            )
            @test [outlet.vassdragsnr for outlet in Rivers.nve_outlets(config)] ==
                  ["010.B", "020.A"]
        end

        mktempdir() do tmp
            # An override replaces only what it states. Everything it leaves unset — the name, the
            # mouth, the rank — keeps what discovery derived, and `catchment_discharge` is never
            # overridden because it is what NVE says the catchment is.
            config = fixture(
                tmp;
                minimum_discharge = 0.5,
                outlets = [
                    NVERiver(
                        vassdragsnr = "001.B", name = "Storelva (east)",
                        discharge_station = "1.1.0", temperature_station = "1.2.0",
                        discharge_fraction = 2 // 3,
                    ),
                    NVERiver(vassdragsnr = "002.A", discharge_station = "2.1.0"),
                ],
            )
            outlets = @test_logs (:warn,) match_mode = :any Rivers.nve_outlets(config)

            @test outlets[1].name == "Storelva (east)"
            @test (outlets[1].longitude, outlets[1].latitude) == (10.3, 59.3)
            @test outlets[1].id == 1
            @test outlets[1].discharge_station == "1.1.0"
            @test outlets[1].discharge_fraction == 2 / 3
            @test outlets[1].catchment_discharge ≈ 100.0
            # Unset fields keep the derivation: NVE's name, no temperature.
            @test outlets[3].name == "Lilleelva"
            @test isempty(outlets[3].temperature_station)
            # An untouched mouth is left exactly as discovered.
            @test outlets[2].name == "Toelva"
            @test isempty(outlets[2].discharge_station)

            @test Rivers.nve_stations(Rivers.nve_outlets(config)) == ["1.2.0", "1.1.0", "2.1.0"]
        end

        # Three ways an override list is wrong, all errors rather than warnings: each would
        # otherwise be a plausible-looking wrong answer no later stage can notice.
        mktempdir() do tmp
            config = fixture(
                tmp; minimum_discharge = 0.5,
                outlets = [NVERiver(vassdragsnr = "999.X", name = "Nowhere")],
            )
            @test_throws ErrorException Rivers.nve_outlets(config)
        end
        mktempdir() do tmp
            config = fixture(
                tmp; minimum_discharge = 0.5,
                outlets = [
                    NVERiver(vassdragsnr = "001.B", name = "One"),
                    NVERiver(vassdragsnr = "001.B", name = "Two"),
                ],
            )
            @test_throws ErrorException Rivers.nve_outlets(config)
        end
        mktempdir() do tmp
            # A manually stated outlet in a config that discovers: it names no `vassdragsnr`, so
            # there is nothing for it to override and it would otherwise vanish silently.
            config = fixture(
                tmp; minimum_discharge = 0.5,
                outlets = [NVERiver(id = 9, name = "Manual", longitude = 10.5, latitude = 59.5)],
            )
            @test_throws ErrorException Rivers.nve_outlets(config)
        end
        mktempdir() do tmp
            # An override id that collides with a rank, which would make `nve_outlet` hand a hook
            # the wrong river for every `RiverLocation` it looks back up.
            config = fixture(
                tmp; minimum_discharge = 0.5,
                outlets = [NVERiver(vassdragsnr = "002.A", id = 1)],
            )
            @test_throws ErrorException Rivers.nve_outlets(config)
        end
        mktempdir() do tmp
            # No mouth reaches the threshold: an error naming how many catchments were there,
            # rather than an empty river list that `add_rivers` would report as "0 of 0 placed".
            config = fixture(tmp; minimum_discharge = 1000.0)
            @test_throws ErrorException Rivers.nve_outlets(config)
        end

        # A manually stated outlet has to carry the fields that make it one; an override does not.
        @test_throws ArgumentError NVERiver(name = "No coordinates")
        @test_throws ArgumentError NVERiver(longitude = 10.0, latitude = 59.0)
        @test NVERiver(vassdragsnr = "001.B") isa NVERiver

        mktempdir() do tmp
            # The cache records the domain it was fetched for, so a grid change re-downloads
            # instead of silently reusing another domain's river network.
            config = fixture(tmp; minimum_discharge = 0.5)
            @test Rivers.nve_cache_covers(Rivers.nve_network_path(config), domain)
            @test !Rivers.nve_cache_covers(Rivers.nve_network_path(config), (0.0, 0.0, 1.0, 1.0))
            @test !Rivers.nve_cache_covers(joinpath(tmp, "absent.json"), domain)

            # Reading a cache that was never written names the step that writes it.
            missing_config = test_rivers_config(
                data_root = joinpath(tmp, "empty"), outlets = NVERiver[],
                start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
                minimum_discharge = 0.5, maximum_inflow_velocity = 1.0e-3,
            )
            @test_throws ErrorException Rivers.nve_outlets(missing_config)
        end
    end

    @testset "river mouth placement" begin
        is_coastal_cell = FjordSim.Rivers.is_coastal_cell
        nearest_coastal_cell = FjordSim.Rivers.nearest_coastal_cell
        grow_river_columns = FjordSim.Rivers.grow_river_columns
        river_mouths = FjordSim.Rivers.river_mouths
        column_areas = FjordSim.Rivers.column_areas

        # A hand-built mask exercises the two rules on their own: a cell is coastal when it is water
        # and touches land, so open water in the middle is not a valid river mouth.
        mask = trues(5, 5)
        mask[1, :] .= false          # a land column along the western edge
        @test !is_coastal_cell(mask, 1, 3)   # land itself
        @test is_coastal_cell(mask, 2, 3)    # water touching the land column
        @test !is_coastal_cell(mask, 4, 3)   # open water, no land neighbour
        @test !is_coastal_cell(mask, 0, 3)   # outside the grid

        # An open-water cell is pulled to the coast — column 2 is the only coastal column here, so
        # the search has to walk out to it rather than stopping at the first water cell it meets.
        @test nearest_coastal_cell(mask, 2, 3, 10) == (2, 3, 0.0)
        @test nearest_coastal_cell(mask, 4, 3, 10) == (2, 3, 2.0)
        @test isnothing(nearest_coastal_cell(mask, 5, 3, 1))  # coast is 3 cells away, radius is 1

        # Ties are broken by iteration order — latitude offset outermost, ascending — so of the two
        # cells one step away from (3, 3) the one with the lower j wins.
        tie_mask = trues(5, 5)
        tie_mask[3, 1] = false
        tie_mask[3, 5] = false
        @test nearest_coastal_cell(tie_mask, 3, 3, 10) == (3, 2, 1.0)

        # The columns a river enters through grow from its mouth, nearest first, until they hold the
        # area asked for. Unit areas make the count the area.
        areas = ones(5, 5)
        unclaimed = falses(5, 5)
        columns, area = grow_river_columns(mask, areas, 2, 3, 3.0, unclaimed)
        @test first(columns) == (2, 3)
        @test length(columns) == 3 && area == 3.0
        @test all(abs(i - 2) + abs(j - 3) == 1 for (i, j) in columns[2:end])
        @test allunique(columns)
        # A river always has its mouth, however small it is.
        @test grow_river_columns(mask, areas, 2, 3, 0.0, unclaimed) == ([(2, 3)], 1.0)

        # Connected rather than near: a land wall stops the growth, so a river that runs out of
        # water on its own side does not jump across to the nearer cells beyond.
        walled = trues(5, 5)
        walled[3, :] .= false
        columns, area = grow_river_columns(walled, areas, 2, 3, 20.0, unclaimed)
        @test area == 10.0
        @test all(i < 3 for (i, _) in columns)

        # A column another river took is passed through but never taken, so no column carries two.
        claimed = falses(5, 5)
        claimed[2, 3] = true
        columns, _ = grow_river_columns(mask, areas, 2, 3, 2.0, claimed)
        @test (2, 3) ∉ columns
        @test length(columns) == 2

        mktempdir() do tmp
            # Columns 1 and 3 are coastal, 4 and 5 open water, and column 1 is cut off from the rest
            # by the land column at i = 2.
            (; grid) = land_column_test_grid(joinpath(tmp, "bathymetry.nc"))
            longitudes = Array(Oceananigans.Grids.λnodes(grid, Center()))
            latitudes = Array(Oceananigans.Grids.φnodes(grid, Center()))
            cell_areas = column_areas(grid)
            @test size(cell_areas) == (5, 4)
            @test all(>(0), cell_areas)

            # An outlet on the land column relocates to the coast; one in open water does too; one
            # outside the domain is dropped rather than clamped to the nearest edge cell. A speed no
            # river reaches keeps each to its one mouth column.
            locations = [
                FjordSim.Rivers.RiverLocation(1, "on land", longitudes[2], latitudes[2]),
                FjordSim.Rivers.RiverLocation(2, "open water", longitudes[4], latitudes[2]),
                FjordSim.Rivers.RiverLocation(3, "outside", 20.0, latitudes[2]),
            ]
            mouths = river_mouths(grid, locations, 10, ones(3), Inf)
            @test [mouth.location.id for mouth in mouths] == [1, 2]
            @test (mouths[1].i, mouths[1].j, mouths[1].distance) == (1, 2, 1.0)
            @test (mouths[2].i, mouths[2].j, mouths[2].distance) == (3, 2, 1.0)
            @test [mouth.columns for mouth in mouths] == [[(1, 2)], [(3, 2)]]
            @test mouths[1].area == cell_areas[1, 2]

            # An outlet sitting exactly on the outermost node counts as outside, matching the
            # reference's strict bounds test; with no reach, the on-land outlet is dropped too
            # rather than written into land.
            edge = FjordSim.Rivers.RiverLocation(4, "on the edge", longitudes[1], latitudes[2])
            @test isempty(river_mouths(grid, [edge], 10, [1.0], Inf))
            @test isempty(river_mouths(grid, locations[1:1], 0, [1.0], Inf))

            # A river spreads over as many columns as its peak discharge needs to enter no faster
            # than the speed asked for, and only through water connected to its mouth.
            velocity = 1.0e-3
            peak = velocity * 2.5 * cell_areas[3, 2]
            spread = only(river_mouths(grid, locations[2:2], 10, [peak], velocity))
            @test length(spread.columns) == 3
            @test peak / spread.area <= velocity
            @test first(spread.columns) == (3, 2)
            @test all(i >= 3 for (i, _) in spread.columns)

            # Two rivers on one mouth: the larger is placed first and keeps it, the smaller spreads
            # around it, and neither shares a column. The result keeps the order it was given.
            small = FjordSim.Rivers.RiverLocation(5, "small", longitudes[4], latitudes[2])
            large = FjordSim.Rivers.RiverLocation(6, "large", longitudes[3], latitudes[2])
            pair = river_mouths(grid, [small, large], 10, [peak / 2, peak], velocity)
            @test [mouth.location.id for mouth in pair] == [5, 6]
            @test first(pair[2].columns) == (3, 2)
            @test (3, 2) ∉ pair[1].columns
            @test isempty(intersect(pair[1].columns, pair[2].columns))

            # Column 1 holds four cells of water, so a river there needing more takes all of them
            # and says it enters faster than asked.
            stranded = @test_logs (:warn, r"reaches only") river_mouths(
                grid, locations[1:1], 10, [velocity * 10 * cell_areas[1, 2]], velocity,
            )
            @test sort(only(stranded).columns) == [(1, j) for j in 1:4]
        end
    end

    @testset "river beds" begin
        narrow_water = FjordSim.Rivers.narrow_water
        river_bed_head = FjordSim.Rivers.river_bed_head
        river_mouths = FjordSim.Rivers.river_mouths

        # A basin along the south with a one-cell channel running up from it at i = 6: the basin is
        # wide enough for the disk, so only the channel is narrow, and the open southern and side
        # edges do not make the water beside them narrow.
        water = falses(12, 12)
        water[:, 1:6] .= true
        water[6, 7:11] .= true
        narrow = narrow_water(water, 2)
        @test findall(narrow) == [CartesianIndex(6, j) for j in 7:11]

        # An outlet at the channel's seaward end, or beside it, moves to the head; one on the
        # basin's coast away from any channel stays.
        @test river_bed_head(water, narrow, 6, 6) == (6, 11)
        @test river_bed_head(water, narrow, 5, 6) == (6, 11)
        @test river_bed_head(water, narrow, 2, 6) == (2, 6)

        # A water body narrow all through has no open water to measure from, so nothing moves.
        strip = falses(12, 12)
        strip[3, 3:8] .= true
        @test river_bed_head(strip, narrow_water(strip, 2), 3, 3) == (3, 3)

        mktempdir() do tmp
            bottom_height = [water[i, j] ? -20.0 : 0.0 for i in 1:12, j in 1:12]
            (; grid) = immersed_test_grid(
                joinpath(tmp, "bathymetry.nc"); size = (12, 12, 2), bottom_height,
            )
            longitudes = Array(Oceananigans.Grids.λnodes(grid, Center()))
            latitudes = Array(Oceananigans.Grids.φnodes(grid, Center()))
            areas = FjordSim.Rivers.column_areas(grid)

            # The river enters at the head and its columns grow down the bed.
            outlet = FjordSim.Rivers.RiverLocation(1, "channel", longitudes[6], latitudes[6])
            velocity = 1.0e-3
            peak = velocity * 2.5 * maximum(areas)
            mouths = @test_logs (:info, r"up the river bed") river_mouths(
                grid, [outlet], 10, [peak], velocity,
            )
            mouth = only(mouths)
            @test (mouth.i, mouth.j) == (6, 11)
            @test mouth.columns == [(6, 11), (6, 10), (6, 9)]
        end
    end

    @testset "add rivers round-trip" begin
        column_areas = FjordSim.Rivers.column_areas

        mktempdir() do tmp
            (; grid) = land_column_test_grid(joinpath(tmp, "bathymetry.nc"))
            longitudes = Array(Oceananigans.Grids.λnodes(grid, Center()))
            latitudes = Array(Oceananigans.Grids.φnodes(grid, Center()))
            cell_areas = column_areas(grid)

            # The axis is daily from the window's first instant, extended past its last.
            start = DateTime(2020, 1, 1)
            coverage = (start, start + Day(1) + Hour(6))
            times = FjordSim.Rivers.river_forcing_times(coverage)
            @test times == [start, start + Day(1), start + Day(2)]

            # One outlet on the land column, which relocates to the coastal cell (1, 2), with a peak
            # discharge needing 1.5 columns at the speed asked for — so it takes two. "N" names no
            # tracer of any model here, and is written all the same: the file carries what the
            # dataset offers, and the run picks what it needs.
            discharge = [10.0 20.0 30.0]
            rivers = StubRivers(
                tmp,
                "rivers.nc",
                [FjordSim.Rivers.RiverLocation(7, "test river", longitudes[2], latitudes[2])],
                discharge,
                Dict(
                    "T" => Float32[3 4 5],
                    "S" => Float32[0 0 0],
                    "N" => Float32[9 9 9],
                );
                maximum_inflow_velocity = 30.0 / (1.5 * cell_areas[1, 2]),
            )
            forcing_config = test_forcing_config(data_root = tmp)

            # No prepared forcing exists, and none is needed: the river file stands alone.
            @test !isfile(forcing_path(forcing_config))
            result = place_rivers(grid, rivers; coverage)
            @test !isfile(forcing_path(forcing_config))
            @test result.output_file == joinpath(tmp, "rivers.nc")
            @test result.variables == ["N", "S", "T"]
            @test result.times == times

            mouth = only(result.mouths)
            @test (mouth.i, mouth.j) == (1, 2)
            @test first(mouth.columns) == (1, 2)
            @test length(mouth.columns) == 2
            @test all(i == 1 for (i, _) in mouth.columns)   # column 1 is cut off by the land

            NCDataset(result.output_file) do ds
                @test DateTime.(ds["time"][:]) == times
                # The grid check the reader makes against a prepared forcing file holds unchanged.
                @test (ds.dim["Nx"], ds.dim["Ny"], ds.dim["Nz"]) == (5, 4, 2)

                owner = ds["river"][:, :]
                @test sort(Tuple.(findall(>(0), owner))) == sort(mouth.columns)
                @test ds["river_id"][:] == [7]
                @test ds["river_name"][:] == ["test river"]
                @test (ds["river_i"][1], ds["river_j"][1]) == (1, 2)
                @test ds["discharge"][:, :] == discharge

                # The inflow is the discharge over the river's own area, so the volume it adds is
                # exactly the discharge, record by record, and nothing enters anywhere else.
                inflow = ds["inflow"][:, :, :]
                for index in eachindex(times)
                    @test sum(inflow[:, :, index] .* cell_areas) ≈ discharge[index] rtol = 1e-6
                    @test all(iszero, inflow[:, :, index][owner .== 0])
                end

                # The values sit on the river's columns, and nowhere else — which the run reads as
                # "nothing enters here".
                T = coalesce.(ds["T"][:, :, :], NaN32)
                for (i, j) in mouth.columns
                    @test T[i, j, :] == Float32[3, 4, 5]
                end
                @test all(isnan, T[:, :, 1][owner .== 0])
                @test all(==(9.0f0), coalesce.(ds["N"][1, 2, :], NaN32))
            end

            # The output must never be the prepared forcing it sits beside.
            clash = StubRivers(
                tmp, basename(forcing_path(forcing_config)), rivers.locations, discharge, rivers.series,
            )
            @test_throws ErrorException FjordSim.Rivers.validate_river_output(clash, forcing_config)
            @test isnothing(FjordSim.Rivers.validate_river_output(clash, nothing))
            @test isnothing(FjordSim.Rivers.validate_river_output(rivers, forcing_config))

            # A discharge of the wrong shape, or a non-finite one, is refused rather than written;
            # so is an inflow speed that could never be met. A negative one is an outlet.
            short = StubRivers(tmp, "short.nc", rivers.locations, [10.0 20.0], rivers.series)
            @test_throws ErrorException place_rivers(grid, short; coverage)
            undefined = StubRivers(tmp, "undefined.nc", rivers.locations, [10.0 NaN 0.0], rivers.series)
            @test_throws ErrorException place_rivers(grid, undefined; coverage)
            still = StubRivers(
                tmp, "still.nc", rivers.locations, discharge, rivers.series; maximum_inflow_velocity = 0.0,
            )
            @test_throws ArgumentError place_rivers(grid, still; coverage)
        end
    end

    @testset "river forcing terms" begin
        river_forcing = FjordSim.Rivers.river_forcing
        combine_forcing = FjordSim.Rivers.combine_forcing
        read_river_columns = FjordSim.Rivers.read_river_columns

        # Two forcing sets as one: a field forced by both gets the pair, which Oceananigans adds up.
        @test combine_forcing((T = 1, u = 2), (T = 3, η = 4)) == (T = (1, 3), u = 2, η = 4)
        @test combine_forcing((T = 1,), (;)) == (T = 1,)

        # A setup with no rivers adds no term, and has no columns.
        @test river_forcing(nothing, nothing, nothing, (:T, :S), nothing) == (;)
        @test isnothing(read_river_columns(nothing))
        @test isnothing(FjordSim.Rivers.river_date_range(nothing))

        mktempdir() do tmp
            (; grid) = land_column_test_grid(joinpath(tmp, "bathymetry.nc"))
            longitudes = Array(Oceananigans.Grids.λnodes(grid, Center()))
            latitudes = Array(Oceananigans.Grids.φnodes(grid, Center()))
            start = DateTime(2020, 1, 1)
            coverage = (start, start + Day(1))
            location = FjordSim.Rivers.RiverLocation(7, "test river", longitudes[2], latitudes[2])

            # Temperature changes over the day and the second river carries none at all.
            rivers = StubRivers(
                tmp, "rivers.nc", [location], [10.0 10.0],
                Dict("T" => Float32[3 5], "S" => Float32[0 0]); maximum_inflow_velocity = Inf,
            )
            mouth = only(place_rivers(grid, rivers; coverage).mouths)
            @test FjordSim.Rivers.river_date_range(rivers) == (start, start + Day(1))
            @test read_river_columns(rivers) == (; target_i = [1], target_j = [2])

            # Every tracer the model carries, whether or not the file has it: `N` is in neither
            # here, `e` is carried but no river has any.
            forcing = @test_logs (:info, r"names no e") match_mode = :any river_forcing(
                rivers, grid, river_forcing_path(rivers), (:T, :S, :e), start,
            )
            @test keys(forcing) == (:η, :T, :S, :e)
            @test forcing.η isa FjordSim.Rivers.RiverInflow
            @test forcing.S isa FjordSim.Rivers.RiverTracerSource

            clock = Oceananigans.TimeSteppers.Clock(time = 0.0)
            Nz = size(grid, 3)
            w = 10.0 / mouth.area

            # The free surface rises at the inflow speed in the river column, and nowhere else. It
            # reads no field at all, which is what lets the split-explicit substeps call it.
            @test forcing.η(1, 2, Nz + 1, grid, clock, nothing) ≈ w rtol = 1e-6
            @test forcing.η(4, 2, Nz + 1, grid, clock, nothing) == 0

            # In the top cell, the inflow replaces what it carried in — the cell's own value — with
            # the river's: w (c_r − c) / Δz.
            T = CenterField(grid)
            S = CenterField(grid)
            set!(T, 10)
            set!(S, 35)
            fields = (; T, S)
            Δz = 10.0
            @test forcing.S(1, 2, Nz, grid, clock, fields) ≈ w * (0 - 35) / Δz rtol = 1e-6
            @test forcing.T(1, 2, Nz, grid, clock, fields) ≈ w * (3 - 10) / Δz rtol = 1e-6
            # Below the top cell, and outside the river's columns, it is zero.
            @test forcing.S(1, 2, Nz - 1, grid, clock, fields) == 0
            @test forcing.S(4, 2, Nz, grid, clock, fields) == 0

            # Halfway through the day the river value is halfway between its two records.
            noon = Oceananigans.TimeSteppers.Clock(time = 12 * 3600.0)
            @test forcing.T(1, 2, Nz, grid, noon, fields) ≈ w * (4 - 10) / Δz rtol = 1e-6

            # A tracer the model carries and the file does not name enters at zero: `e` here.
            e = CenterField(grid)
            set!(e, 2)
            @test forcing.e(1, 2, Nz, grid, clock, (; T, S, e)) ≈ w * (0 - 2) / Δz rtol = 1e-6
            @test forcing.e(4, 2, Nz, grid, clock, (; T, S, e)) == 0

            # An outlet — negative discharge — lowers the free surface and adds no tracer term,
            # whatever its series says: its water leaves carrying the cell's own value.
            outlet = StubRivers(
                tmp, "outlet.nc", [location], [-10.0 -10.0],
                Dict("T" => Float32[3 5], "S" => Float32[0 0]); maximum_inflow_velocity = Inf,
            )
            outlet_mouth = only(place_rivers(grid, outlet; coverage).mouths)
            drain = river_forcing(outlet, grid, river_forcing_path(outlet), (:T, :S), start)
            @test drain.η(1, 2, Nz + 1, grid, clock, nothing) ≈ -10.0 / outlet_mouth.area rtol = 1e-6
            @test drain.S(1, 2, Nz, grid, clock, fields) == 0
            @test drain.T(1, 2, Nz, grid, clock, fields) == 0

            # A river whose value is `NaN` would carry the water it enters, which is unstable, so
            # the file is refused rather than written.
            ambient = StubRivers(
                tmp, "ambient.nc", [location], [10.0 10.0],
                Dict("T" => Float32[NaN NaN], "S" => Float32[0 0]); maximum_inflow_velocity = Inf,
            )
            @test_throws "non-finite T" place_rivers(grid, ambient; coverage)

            # A river file with no inflow variable is refused with the step that rewrites it rather
            # than read as no rivers at all.
            stale = StubRivers(tmp, "stale.nc", [location], [10.0 10.0], Dict{String,Matrix{Float32}}())
            NCDataset(river_forcing_path(stale), "c") do ds
                FjordSim.Regridding.define_forcing_dimensions!(ds, grid, [start, start + Day(1)])
            end
            @test_throws "add_rivers" river_forcing(stale, grid, river_forcing_path(stale), (:T,), start)
        end
    end

    @testset "river budget" begin
        # The point of rivers as a volume source: the free surface takes up exactly the volume the
        # rivers add, and the salt in the domain changes only by what the river water carries. A
        # closed basin, so nothing leaves through a boundary.
        mktempdir() do tmp
            Nx, Ny, Nz = 8, 8, 4
            bottom_height = fill(-40.0, (Nx, Ny))
            bottom_height[1, :] .= 0.0      # a coast on the west, for the mouth to snap to
            (; grid) = immersed_test_grid(
                joinpath(tmp, "bathymetry.nc"); size = (Nx, Ny, Nz), halo = (7, 7, 7), bottom_height,
            )
            longitudes = Array(Oceananigans.Grids.λnodes(grid, Center()))
            latitudes = Array(Oceananigans.Grids.φnodes(grid, Center()))
            start = DateTime(2020, 1, 1)
            discharge = 1000.0
            S₀ = 35.0
            T₀ = 10.0
            Δt = 60.0
            steps = 200
            elapsed = steps * Δt

            wet(i, j, k) = !Oceananigans.Grids.inactive_node(i, j, k, grid, Center(), Center(), Center())
            volumes = [
                Oceananigans.Operators.volume(i, j, k, grid, Center(), Center(), Center()) * wet(i, j, k)
                for i in 1:Nx, j in 1:Ny, k in 1:Nz
            ]
            areas = FjordSim.Rivers.column_areas(grid) .* [wet(i, j, Nz) for i in 1:Nx, j in 1:Ny]
            water = volumes .> 0

            function run_river(name, river_values; discharges = [discharge])
                river_count = length(discharges)
                rivers = StubRivers(
                    tmp, name,
                    [
                        FjordSim.Rivers.RiverLocation(n, "river $n", longitudes[2], latitudes[2 + 2n])
                        for n in 1:river_count
                    ],
                    repeat(discharges, 1, 2),
                    Dict(key => fill(Float32(value), river_count, 2) for (key, value) in river_values),
                )
                place_rivers(
                    grid, rivers;
                    coverage = (start, start + Day(1)),
                )
                model = HydrostaticFreeSurfaceModel(
                    grid;
                    tracers = (:T, :S),
                    buoyancy = SeawaterBuoyancy(equation_of_state = LinearEquationOfState()),
                    free_surface = SplitExplicitFreeSurface(grid; substeps = 30),
                    tracer_advection = WENO(),
                    momentum_advection = WENOVectorInvariant(),
                    forcing = FjordSim.Rivers.river_forcing(
                        rivers, grid, river_forcing_path(rivers), (:T, :S), start,
                    ),
                )
                set!(model; T = T₀, S = S₀)
                for _ in 1:steps
                    time_step!(model, Δt)
                end
                η = Array(interior(model.free_surface.displacement))[:, :, 1]
                return Array(interior(model.tracers.S)), Array(interior(model.tracers.T)), η
            end

            # A river carrying exactly the water it enters changes nothing but the volume: S and T
            # stay uniform to round-off, and the free surface holds the discharge.
            S, T, η = run_river("ambient.nc", ("S" => S₀, "T" => T₀))
            @test sum(η .* areas) ≈ discharge * elapsed rtol = 1e-6
            @test all(≈(S₀; rtol = 1e-12), S[water])
            @test all(≈(T₀; rtol = 1e-12), T[water])

            # A fresh river at the basin's temperature: the salt in the water column falls by the
            # salt the inflow displaced, while the salt content of a linear free surface — the
            # fixed cells plus the layer η above the top one — is unchanged, because fresh water
            # brings none. T is untouched.
            S, T, η = run_river("fresh.nc", ("S" => 0.0, "T" => T₀))
            @test sum(η .* areas) ≈ discharge * elapsed rtol = 1e-6
            content = sum(S .* volumes) + sum(S[:, :, Nz] .* η .* areas)
            @test content ≈ S₀ * sum(volumes) rtol = 1e-6
            @test sum(S .* volumes) - S₀ * sum(volumes) ≈ -S₀ * discharge * elapsed rtol = 1e-2
            @test minimum(S[water]) < S₀
            @test all(≈(T₀; rtol = 1e-12), T[water])

            # A lake: an outlet removing what an ambient inflow adds keeps the volume, and S and T
            # stay uniform.
            S, T, η = run_river("through.nc", ("S" => S₀, "T" => T₀); discharges = [discharge, -discharge])
            @test abs(sum(η .* areas)) < 1e-6 * discharge * elapsed
            @test all(≈(S₀; rtol = 1e-10), S[water])
            @test all(≈(T₀; rtol = 1e-10), T[water])

            # An outlet alone takes the volume out and, whatever its series says, carries away the
            # water's own values, so the basin stays uniform.
            S, T, η = run_river("outlet.nc", ("S" => 0.0, "T" => 0.0); discharges = [-discharge])
            @test sum(η .* areas) ≈ -discharge * elapsed rtol = 1e-6
            @test all(≈(S₀; rtol = 1e-10), S[water])
            @test all(≈(T₀; rtol = 1e-10), T[water])
        end
    end
end

@testset "BoundaryData" begin
    @testset "boundary preparation helpers" begin
        boundary_dimension_names = FjordSim.BoundaryData.boundary_dimension_names
        boundary_location = FjordSim.BoundaryData.boundary_location
        boundary_variable_name = FjordSim.BoundaryData.boundary_variable_name
        boundary_mask_slice = FjordSim.BoundaryData.boundary_mask_slice
        boundary_domain = FjordSim.BoundaryData.boundary_domain
        fill_boundary_gaps! = FjordSim.BoundaryData.fill_boundary_gaps!
        hourly_time_steps = records -> FjordSim.BoundaryData.uniform_boundary_steps(records, Hour(1))
        SourceRecord = FjordSim.Regridding.SourceRecord

        boundary_source_slab = FjordSim.BoundaryData.boundary_source_slab
        blended_slab = FjordSim.Regridding.blended_slab

        # `ubar`/`vbar` are the one pair NorKyst publishes along its own curvilinear axes rather than
        # derotated, so they are rotated to eastward/northward on the source grid. Every other
        # variable, and every other source, keeps the plain `blended_slab` read.
        mktempdir() do tmp
            dates = [DateTime(2020, 1, 1), DateTime(2020, 1, 1, 1)]
            config = test_boundaries_config(data_root = tmp, architecture = :cpu)
            mkpath(boundary_data_directory(config))
            stub = write_hourly_source_stub(
                joinpath(
                    boundary_data_directory(config),
                    FjordSim.BoundaryData.boundary_monthly_filename(config, 2020, 1),
                );
                dates,
                longitude = (10.0, 11.0),
                latitude = (59.0, 60.0),
                # A quarter turn makes the rotation unmistakable: east becomes north exactly.
                grid_angle = π / 2,
                value = (name, level, index) -> name == "ubar" ? 3.0f0 :
                                                name == "vbar" ? 4.0f0 : Float32(level + index),
            )

            steps = hourly_time_steps([SourceRecord(date, stub, index)
                                       for (index, date) in enumerate(dates)])
            # The reader raises netCDF's chunk cache for its own open only, so every other file the
            # process opens keeps the library's setting.
            cache = NCDatasets.get_chunk_cache()
            reader = FjordSim.Regridding.SourceReader(stub)
            @test NCDatasets.get_chunk_cache() == cache
            try
                step = first(steps)

                # angle = pi/2: (3, 4) -> (-4, 3).
                @test all(≈(-4.0f0), boundary_source_slab(config, reader, step, "ubar"))
                @test all(≈(3.0f0), boundary_source_slab(config, reader, step, "vbar"))

                # A rotation preserves speed, which the raw pair does not have in common with a
                # component-wise rescale — this is what catches a sign or transpose slip.
                rotated = hypot.(
                    boundary_source_slab(config, reader, step, "ubar"),
                    boundary_source_slab(config, reader, step, "vbar"),
                )
                @test all(≈(5.0f0), rotated)

                # Everything else is the untouched default, byte for byte.
                for name in ("temperature", "salinity", "u_eastward", "v_northward", "zeta")
                    @test boundary_source_slab(config, reader, step, name) ==
                          blended_slab(reader, step, name)
                end

                # And the supertype default is what a source that overrides nothing gets, including
                # for the two velocity names.
                other = test_boundaries_config(data_root = tmp)
                invoke_default = FjordSim.Configs.AbstractBoundaryDataConfig
                for name in ("ubar", "vbar", "zeta")
                    @test invoke(
                        boundary_source_slab,
                        Tuple{invoke_default,Any,Any,Any},
                        other, reader, step, name,
                    ) == blended_slab(reader, step, name)
                end
            finally
                close(reader)
            end
        end

        # The side is in the variable name, not the filename, so one file holds several boundaries.
        @test boundary_variable_name(:south, "T") == "south_T"
        @test boundary_variable_name(:west, "eta") == "west_eta"
        @test_throws ArgumentError boundary_variable_name(:middle, "T")

        # A boundary variable drops the dimension across the edge, and a surface variable drops the
        # vertical one too. The staggering follows the variable, as in the forcing file.
        @test boundary_dimension_names(Val(:south), "T") == ("Nx", "Nz", "time")
        @test boundary_dimension_names(Val(:south), "u") == ("Nx_faces", "Nz", "time")
        @test boundary_dimension_names(Val(:south), "v") == ("Nx", "Nz", "time")
        @test boundary_dimension_names(Val(:south), "eta") == ("Nx", "time")
        @test boundary_dimension_names(Val(:south), "vbar") == ("Nx", "time")
        @test boundary_dimension_names(Val(:west), "T") == ("Ny", "Nz", "time")
        @test boundary_dimension_names(Val(:west), "v") == ("Ny_faces", "Nz", "time")
        @test boundary_dimension_names(Val(:east), "ubar") == ("Ny", "time")
        @test_throws ArgumentError boundary_dimension_names(Val(:middle), "T")

        # The reduced locations are exactly the flavours `getbc` accepts as a boundary condition —
        # `XZFTS` on a south or north edge, `YZFTS` on a west or east one — which is what lets a
        # series be passed straight through with no discrete-form wrapper.
        @test boundary_location(Val(:south), "T") == (Center, Nothing, Center)
        @test boundary_location(Val(:south), "u") == (Face, Nothing, Center)
        @test boundary_location(Val(:south), "eta") == (Center, Nothing, Nothing)
        @test boundary_location(Val(:west), "v") == (Nothing, Face, Center)
        @test boundary_location(Val(:west), "ubar") == (Nothing, Center, Nothing)

        # The boundary row is one cell thick across the edge, so every three-dimensional structure
        # in the forcing core applies to it unchanged. A surface variable also takes the top level,
        # which is the surface because `znodes` increases upwards.
        mask = reshape(1:24, 4, 3, 2) .> 0
        @test size(boundary_mask_slice(Val(:south), mask, false)) == (4, 1, 2)
        @test size(boundary_mask_slice(Val(:south), mask, true)) == (4, 1, 1)
        @test size(boundary_mask_slice(Val(:west), mask, false)) == (1, 3, 2)
        marked = trues(4, 3, 2)
        marked[:, 3, :] .= false
        @test all(boundary_mask_slice(Val(:south), marked, false))     # the low end of the axis
        @test !any(boundary_mask_slice(Val(:north), marked, false))    # the high end

        # The download covers the full extent along the edge and only a margin across it — a thin
        # band, because an hourly whole-domain download is far larger than a thin one.
        grid = LatitudeLongitudeGrid(
            CPU(); size = (2, 2, 1), halo = (1, 1, 1),
            longitude = (10.0, 11.0), latitude = (59.0, 60.0), z = (-10.0, 0.0),
        )
        longitude, latitude = boundary_domain(Val(:south), grid, 0.1)
        @test all(isapprox.(longitude, (9.9, 11.1)))
        @test all(isapprox.(latitude, (58.9, 59.1)))
        longitude, latitude = boundary_domain(Val(:east), grid, 0.1)
        @test all(isapprox.(longitude, (10.9, 11.1)))
        @test all(isapprox.(latitude, (58.9, 60.1)))
        @test_throws ArgumentError boundary_domain(Val(:middle), grid, 0.1)

        # A dry boundary cell is `NaN` in the file and is filled from its nearest wet neighbour on
        # read. Not cosmetic: the tangential velocity's faces at both ends of a south edge are
        # peripheral, so the file always has holes there, and `NormalRadiation` does not zero them —
        # `immersed_peripheral_node` is false at a wet domain-edge face.
        # The middle gap takes whichever side is nearer, not whichever comes first.
        line = reshape(Float64[NaN, 2.0, NaN, NaN, 5.0], 5, 1, 1, 1)
        @test vec(fill_boundary_gaps!(copy(line))) == [2.0, 2.0, 2.0, 5.0, 5.0]
        @test all(iszero, fill_boundary_gaps!(fill(NaN, 3, 1, 1, 1)))  # a wholly dry line
        # A west edge is reduced in x instead, so the line lies along the second axis.
        west_line = reshape(Float64[NaN, 4.0, NaN], 1, 3, 1, 1)
        @test vec(fill_boundary_gaps!(copy(west_line))) == [4.0, 4.0, 4.0]

        # The boundary axis is hourly rather than daily, which is the whole reason it is a separate
        # file. Gap filling is the same argument as for the interior forcing, one unit down.
        hours = [
            SourceRecord(DateTime(2020, 1, 1, hour), "one.nc", hour + 1) for hour in (0, 1, 4)
        ]
        steps = @test_logs (:warn,) hourly_time_steps(hours)
        @test [step.date for step in steps] ==
              [DateTime(2020, 1, 1, hour) for hour in 0:4]
        @test steps[3].weight ≈ 1 / 3          # 02:00 is one third of the way across the gap
        @test iszero(steps[2].weight)          # a downloaded hour reads a single record
    end

    @testset "boundary round-trip" begin
        # The only test in this suite that drives a real regrid-and-write pipeline end to end:
        # `write_prepared_forcing` hand-rolls the *output* layout, so a rank or staggering bug in
        # `write_boundaries_file` would otherwise be invisible. It also pins the two things the
        # boundary file does that the forcing file does not — a one-cell-thick target slab, and
        # surface variables interpolated on a single-level source grid.
        mktempdir() do tmp
            longitude, latitude = (10.0, 11.0), (59.0, 60.0)
            dates = [DateTime(2020, 1, 1) + Hour(hour) for hour = 0:2]

            # A land column on the southern boundary row, so a dry boundary cell is exercised.
            bottom_height = fill(-20.0, 4, 3)
            bottom_height[2, 1] = 0.0
            (; grid) = immersed_test_grid(
                joinpath(tmp, "bathymetry.nc");
                size = (4, 3, 2),
                longitude,
                latitude,
                z_faces = [-20.0, -10.0, 0.0],
                bottom_height,
            )

            boundaries_config = test_boundaries_config(
                data_root = tmp, architecture = :cpu,
                start_date = first(dates), stop_date = last(dates),
            )
            mkpath(boundary_data_directory(boundaries_config))
            write_hourly_source_stub(
                joinpath(
                    boundary_data_directory(boundaries_config),
                    FjordSim.BoundaryData.boundary_monthly_filename(boundaries_config, 2020, 1),
                );
                dates,
                # Wider than the target grid, so every target node has source cells around it.
                longitude = (longitude[1] - 0.2, longitude[2] + 0.2),
                latitude = (latitude[1] - 0.2, latitude[2] + 0.2),
            )

            result = regrid_boundary_data(grid, boundaries_config)
            @test result.output_file == boundary_data_path(boundaries_config)
            @test result.times == dates
            @test Set(result.variables) == Set(
                "south_" * name for name in ("T", "S", "u", "v", "eta", "ubar", "vbar")
            )

            NCDataset(result.output_file) do ds
                # The file states its own side as well as its variable names do.
                @test ds.attrib["open_edge"] == "south"

                # Shapes and staggering, straight from `boundary_dimension_names`.
                @test size(ds["south_T"]) == (4, 2, length(dates))
                @test size(ds["south_u"]) == (5, 2, length(dates))
                @test size(ds["south_eta"]) == (4, length(dates))
                @test size(ds["south_ubar"]) == (5, length(dates))
                @test NCDatasets.dimnames(ds["south_v"]) == ("Nx", "Nz", "time")
                @test NCDatasets.dimnames(ds["south_vbar"]) == ("Nx", "time")

                # No `_lambda` twins: this file is boundary data, not a relaxation forcing. The
                # timescales are the boundary *condition*'s, not the dataset's.
                @test !any(occursin("_lambda", name) for name in keys(ds))

                # The land column is `NaN` in the file, exactly as `water_mask` marks it.
                @test all(ismissing, ds["south_T"][2, :, 1])
                @test ismissing(ds["south_eta"][2, 1])
                @test !any(ismissing, ds["south_T"][1, :, 1])

                # A surface variable is interpolated at the single-level source grid's own cell
                # centre, so it comes back exactly rather than interpolated in the vertical.
                @test ds["south_eta"][1, 2] ≈ 3.0f0      # value(name, level = 1, index = 2)

                # A full-depth variable lands on the target cell centres: -5 m is the source's own
                # second level, -15 m is two thirds of the way to its third.
                @test ds["south_T"][1, 2, 1] ≈ 3.0f0
                @test ds["south_T"][1, 1, 1] ≈ 3.0f0 + 2 / 3
            end

            # Reading it back gives reduced series on the model grid, keyed by the bare names, with
            # the dry column filled and the time axis zeroed at the instant the run starts.
            all_series = FjordSim.BoundaryData.boundary_series(boundaries_config, grid, DateTime(2020, 1, 1))
            @test keys(all_series) == (:south,)
            series = all_series.south
            @test Set(keys(series)) == Set((:T, :S, :u, :v, :eta, :ubar, :vbar))
            @test size(series.T) == (4, 1, 2, length(dates))
            @test size(series.u) == (5, 1, 2, length(dates))
            @test size(series.eta) == (4, 1, 1, length(dates))
            @test series.T.times == [0, 3600, 7200]
            @test all(isfinite, interior(series.T, :, :, :, :))
            @test interior(series.eta, 2, 1, 1, 1) ≈ interior(series.eta, 1, 1, 1, 1)  # filled

            # An `Hour(1)` axis zeroed at a later instant is negative before it, which is what keeps
            # the boundary in phase with the forcing and the atmosphere rather than with its own
            # first record.
            shifted = FjordSim.BoundaryData.boundary_series(boundaries_config, grid, DateTime(2020, 1, 1, 2))
            @test shifted.south.T.times == [-7200, -3600, 0]

            # A file written for one edge cannot be read as a config that opens another: the
            # variables would be missing, and the stated edge says so first.
            @test_throws ErrorException FjordSim.BoundaryData.boundary_series(
                test_boundaries_config(data_root = tmp, open_edges = :north), grid, DateTime(2020, 1, 1),
            )

            # The plot reads both panel shapes out of the same file, taking the side from the config.
            @test isfile(plot_boundary_data(boundaries_config, boundary_data_path(boundaries_config)))
        end
    end

    @testset "boundary paging spans the substeps" begin
        # The split-explicit free surface fills the barotropic halos at substep times up to two
        # baroclinic steps past the clock, so a boundary series is paged for every record between
        # the clock and the last substep.
        mktempdir() do tmp
            window = FjordSim.BoundaryData.BOUNDARY_RECORDS_IN_MEMORY
            longitude, latitude = (10.0, 11.0), (59.0, 60.0)
            dates = [DateTime(2020, 1, 1) + Hour(hour) for hour = 0:2window]
            (; grid) = immersed_test_grid(
                joinpath(tmp, "bathymetry.nc");
                size = (4, 3, 2),
                longitude,
                latitude,
                z_faces = [-20.0, -10.0, 0.0],
                bottom_height = fill(-20.0, 4, 3),
            )

            boundaries_config = test_boundaries_config(
                data_root = tmp, architecture = :cpu,
                start_date = first(dates), stop_date = last(dates),
            )
            mkpath(boundary_data_directory(boundaries_config))
            write_hourly_source_stub(
                joinpath(
                    boundary_data_directory(boundaries_config),
                    FjordSim.BoundaryData.boundary_monthly_filename(boundaries_config, 2020, 1),
                );
                dates,
                longitude = (longitude[1] - 0.2, longitude[2] + 0.2),
                latitude = (latitude[1] - 0.2, latitude[2] + 0.2),
            )
            regrid_boundary_data(grid, boundaries_config)

            eta = FjordSim.BoundaryData.boundary_series(boundaries_config, grid, DateTime(2020, 1, 1)).south.eta
            stored = NCDataset(ds -> Float64.(ds["south_eta"][1, :]), boundary_data_path(boundaries_config))

            # Record n is at hour n - 1. Ten seconds before the hour of the window's last record,
            # the clock's pair is its last two records, and a substep ten minutes on reads the
            # record after them, outside the window, so the window moves to start at the clock's pair.
            clock_time = (window - 1) * 3600 - 10.0
            substep_time = clock_time + 600
            Oceananigans.OutputReaders.update_field_time_series!(
                eta, Oceananigans.Units.Time(clock_time), Oceananigans.Units.Time(substep_time),
            )
            @test collect(Oceananigans.OutputReaders.time_indices(eta)) == collect(window-1:2window-2)
            @test interior(eta)[1, 1, 1, :] ≈ stored[window-1:2window-2]

            # The substep reads between records `window` and `window + 1` from memory.
            fraction = (substep_time - (window - 1) * 3600) / 3600
            expected = stored[window] + fraction * (stored[window+1] - stored[window])
            @test eta[1, 1, 1, Oceananigans.Units.Time(substep_time)] ≈ expected

            # A `Cyclical()` window wrapping past the last record reads it as two runs, in order.
            last_record = length(dates)
            wrapped = FjordSim.BoundaryData.load_boundary_data(;
                path = boundary_data_path(boundaries_config),
                variable_name = "south_eta",
                series_size = size(eta)[1:end-1],
                time_indices_in_memory = (last_record - 1, last_record, 1, 2),
            )
            @test wrapped[1, 1, 1, :] ≈ stored[[last_record - 1, last_record, 1, 2]]
        end
    end

    @testset "forcing and river paging spans the substeps" begin
        # Daily records: a step ten seconds before the second record, whose substeps end ten minutes
        # after it, reads all three.
        clock_time, substep_time = 86400 - 10.0, 86400 + 600.0
        span(fts) = Oceananigans.OutputReaders.update_field_time_series!(
            fts, Oceananigans.Units.Time(clock_time), Oceananigans.Units.Time(substep_time),
        )

        mktempdir() do tmp
            (; grid) = immersed_test_grid(joinpath(tmp, "bathymetry.nc"); size = (2, 3, 2))
            path = write_prepared_forcing(
                joinpath(tmp, "forcing.nc");
                size = (2, 3, 2),
                dates = [DateTime(2020, 1, day, 12) for day = 1:3],
                value = (name, index) -> Float32(index),
            )
            fts = forcing_from_file(; grid, filepath = path, tracers = (:T,)).T.fts_value
            span(fts)
            @test collect(Oceananigans.OutputReaders.time_indices(fts)) == [1, 2, 3]
            @test fts[1, 1, 1, Oceananigans.Units.Time(substep_time)] ≈ 2 + 600 / 86400
        end

        mktempdir() do tmp
            (; grid) = land_column_test_grid(joinpath(tmp, "bathymetry.nc"))
            longitudes = Array(Oceananigans.Grids.λnodes(grid, Center()))
            latitudes = Array(Oceananigans.Grids.φnodes(grid, Center()))
            start = DateTime(2020, 1, 1)
            location = FjordSim.Rivers.RiverLocation(7, "test river", longitudes[2], latitudes[2])
            rivers = StubRivers(
                tmp, "rivers.nc", [location], [10.0 20.0 30.0],
                Dict("T" => Float32[3 5 7], "S" => Float32[0 0 0]); maximum_inflow_velocity = Inf,
            )
            place_rivers(grid, rivers; coverage = (start, start + Day(2)))
            fts = FjordSim.Rivers.river_field_series(grid, river_forcing_path(rivers), "T", start)
            span(fts)
            @test collect(Oceananigans.OutputReaders.time_indices(fts)) == [1, 2, 3]
        end
    end

    @testset "NorKyst reads keep the land mask" begin
        NorKyst = FjordSim.NorKyst
        mktempdir() do tmp
            longitude, latitude = (10.0, 11.0), (59.0, 60.0)
            dates = [DateTime(2020, 1, 1) + Hour(hour) for hour = 0:3]
            source_path = write_hourly_source_stub(
                joinpath(tmp, "source.nc"); dates, longitude, latitude, source_size = (20, 10),
            )
            # Land along the first X row, at every depth and time.
            NCDataset(ds -> ds["salinity"][1, :, :, :] = fill(NaN32, 10, 3, 4), source_path, "a")

            # A month of two files: the second is checked against the first record written.
            NCDataset(source_path) do source
                subset = NorKyst.subset_ranges(source, longitude, latitude, ["salinity"])
                output = NorKyst.define_output_file(joinpath(tmp, "month.nc"), source, subset, 8)
                @test NorKyst.write_parameter_chunk!(output, source, "salinity", subset, 1) == 4
                @test NorKyst.write_parameter_chunk!(output, source, "salinity", subset, 5) == 4
                @test all(isnan, coalesce.(output["salinity"][1, :, :, :], NaN))
                close(output)
            end

            # A garbage read, land filled in one record or zeros everywhere, fails the check; the
            # tide drying a few cells does not.
            good = coalesce.(NCDataset(ds -> ds["salinity"][:, :, :, :], source_path), NaN)
            check(data) = NorKyst.check_land_mask(data, good[:, :, :, 1], 4, "salinity")
            @test isnothing(check(good))
            dried = copy(good); dried[2, 1, 1, 3] = NaN
            @test isnothing(check(dried))
            filled = copy(good); filled[1, :, :, 3] .= 30
            @test_throws "returned garbage" check(filled)
            @test_throws "returned garbage" check(zeros(size(good)))
        end
    end

    @testset "open ocean round-trip" begin
        # A domain open on all four sides, through the real regrid-and-write path: one file with four
        # sides in it, which is what the layout was built for — variables named per side, all six
        # spatial dimensions defined, one time axis. The single-edge round-trip above cannot catch a
        # writer or reader that assumed one side.
        mktempdir() do tmp
            longitude, latitude = (10.0, 11.0), (59.0, 60.0)
            dates = [DateTime(2020, 1, 1) + Hour(hour) for hour = 0:2]
            edges = (:south, :north, :west, :east)

            (; grid) = immersed_test_grid(
                joinpath(tmp, "bathymetry.nc");
                size = (4, 3, 2),
                halo = (1, 1, 1),
                longitude,
                latitude,
                z_faces = [-20.0, -10.0, 0.0],
                bottom_height = fill(-20.0, 4, 3),
            )

            config = test_boundaries_config(
                data_root = tmp, architecture = :cpu, open_edges = edges,
                start_date = first(dates), stop_date = last(dates),
            )
            mkpath(boundary_data_directory(config))
            write_hourly_source_stub(
                joinpath(
                    boundary_data_directory(config),
                    FjordSim.BoundaryData.boundary_monthly_filename(config, 2020, 1),
                );
                dates,
                longitude = (longitude[1] - 0.2, longitude[2] + 0.2),
                latitude = (latitude[1] - 0.2, latitude[2] + 0.2),
            )

            # The download box is the bounding box of the four bands, which for opposite edges is the
            # whole domain — the thin-band saving is a single-edge one, and this is where that shows.
            box_longitude, box_latitude = FjordSim.BoundaryData.boundary_domain(edges, grid, 0.05)
            @test box_longitude == (longitude[1] - 0.05, longitude[2] + 0.05)
            @test box_latitude == (latitude[1] - 0.05, latitude[2] + 0.05)

            result = regrid_boundary_data(grid, config)
            @test length(result.variables) == 4 * 7
            @test Set(result.variables) ==
                  Set("$(edge)_$name" for edge in edges
                      for name in ("T", "S", "u", "v", "eta", "ubar", "vbar"))

            NCDataset(result.output_file) do ds
                # One file, four sides, one time axis, and the attribute lists every side.
                @test Set(Symbol.(split(ds.attrib["open_edge"], ","))) == Set(edges)
                @test ds.dim["time"] == length(dates)
                # The along-boundary axis and the staggering follow the edge: a south section runs
                # along x, a west one along y, and each normal velocity is on its own face axis.
                @test size(ds["south_T"]) == (4, 2, length(dates))
                @test size(ds["west_T"]) == (3, 2, length(dates))
                @test size(ds["south_v"]) == (4, 2, length(dates))
                @test size(ds["west_u"]) == (3, 2, length(dates))
                @test size(ds["north_eta"]) == (4, length(dates))
                # ...and a *tangential* component is staggered along the edge it runs down, so `vbar`
                # on an east edge sits on y-faces: one node more than the tracer row beside it.
                @test size(ds["east_vbar"]) == (4, length(dates))
                @test size(ds["south_ubar"]) == (5, length(dates))
            end

            series = FjordSim.BoundaryData.boundary_series(config, grid, DateTime(2020, 1, 1))
            @test Set(keys(series)) == Set(edges)
            for edge in edges
                @test Set(keys(getproperty(series, edge))) ==
                      Set((:T, :S, :u, :v, :eta, :ubar, :vbar))
                @test all(isfinite, interior(getproperty(series, edge).T, :, :, :, :))
            end
            # Each group is reduced across its own edge, so a south series is one cell thick in y and
            # a west series one cell thick in x.
            @test size(series.south.T) == (4, 1, 2, length(dates))
            @test size(series.west.T) == (1, 3, 2, length(dates))

            # The forcing land mask opens all four velocity face rows at once.
            u_mask = FjordSim.Regridding.water_mask(grid, Face, Center, edges)
            v_mask = FjordSim.Regridding.water_mask(grid, Center, Face, edges)
            @test any(u_mask[1, :, :]) && any(u_mask[5, :, :])
            @test any(v_mask[:, 1, :]) && any(v_mask[:, 4, :])

            # One plot, one block of rows per edge.
            @test isfile(plot_boundary_data(config, boundary_data_path(config)))
        end
    end
end

@testset "Atmosphere" begin
    atmospheres = FjordSim.Atmospheres

    @testset "preparation helpers" begin
        uniform_centers = atmospheres.uniform_centers
        nora3_runs = atmospheres.nora3_runs
        nora3_month_dates = atmospheres.nora3_month_dates
        grid_rotation_angle = FjordSim.Regridding.grid_rotation_angle
        rotate_to_east_north = FjordSim.Regridding.rotate_to_east_north
        interpolate_to_target! = atmospheres.interpolate_to_target!
        projected_atmosphere_nodes = atmospheres.projected_atmosphere_nodes
        validate_target_coverage = atmospheres.validate_target_coverage
        validate_atmosphere_records = atmospheres.validate_atmosphere_records

        # The prepared axis starts on a whole multiple of the resolution, is uniform, and covers the
        # domain plus the padding on both sides.
        centers = uniform_centers((10.2, 11.02), 0.1, 0.02)
        # Both ends are computed products, so they are compared with a tolerance rather than exactly —
        # `floor(10.1 / 0.02) * 0.02` lands on 10.1 only by luck.
        @test first(centers) ≈ 10.1
        @test all(isapprox(0.02), diff(centers))
        @test last(centers) > 11.12 - 1e-9
        @test length(centers) == 52

        config = test_atmosphere_config()
        @test_throws ArgumentError atmosphere_target_axes(
            LatitudeLongitudeGrid(CPU(); size = (1, 1, 1), longitude = (10.0, 11.0), latitude = (59.0, 60.0), z = (-1.0, 0.0)),
            test_atmosphere_config(resolution = 0.0),
        )

        # NORA3 stores its projected axes as Float32, so a 3000 m axis read back is regular only to
        # Float32 rounding (a step of 2999.992 m). That is accepted; a step that is genuinely off is
        # not.
        validate_regular_axis = atmospheres.validate_regular_axis
        stored = Float64.(Float32.(100523.0234375 .+ 3000 .* (0:38)))
        @test !all(isapprox(stored[2] - stored[1]), diff(stored))
        @test isnothing(validate_regular_axis(stored, "y"))
        irregular = collect(0.0:3000.0:30000.0)
        irregular[6:end] .+= 1.0
        @test_throws ErrorException validate_regular_axis(irregular, "y")

        # One run covers six hours, so a day needs its four runs plus the previous day's 18Z run for
        # hours 00:00 to 03:00.
        runs = nora3_runs(2020, 1)
        @test first(runs) == DateTime(2019, 12, 31, 18)
        @test last(runs) == DateTime(2020, 1, 31, 18)
        @test length(runs) == 1 + 31 * 4

        # Every hour of the month is supplied exactly once, with no gap and no duplicate — the
        # property that lets all eight variables share one time axis.
        january = nora3_month_dates(2020, 1)
        @test length(january) == 31 * 24
        @test first(january) == DateTime(2020, 1, 1, 0)
        @test last(january) == DateTime(2020, 1, 31, 23)
        @test allunique(january)
        @test all(==(Hour(1)), diff(january))

        # ...including across month and year boundaries, and in a leap February.
        @test length(nora3_month_dates(2020, 2)) == 29 * 24
        @test length(nora3_month_dates(2021, 2)) == 28 * 24
        year = vcat((nora3_month_dates(2020, month) for month in 1:12)...)
        @test length(year) == 366 * 24
        @test allunique(year)
        @test all(==(Hour(1)), diff(year))
        @test first(year) == DateTime(2020, 1, 1, 0)
        @test last(year) == DateTime(2020, 12, 31, 23)

        # The URL layout is deterministic, so no catalog listing is needed.
        @test atmospheres.nora3_url(config, DateTime(2020, 1, 1, 0), 4) ==
              "https://thredds.met.no/thredds/dodsC/nora3/2020/01/01/00/fc2020010100_004_fp.nc"
        @test atmospheres.nora3_monthly_filename(config, 2020, 3) == "NORA3_202003.nc"

        # Snowfall is opt-in, and its monthly files keep the name.
        snowy = test_atmosphere_config(snowfall = true)
        @test atmospheres.nora3_monthly_filename(snowy, 2020, 3) == "NORA3_202003.nc"
        @test !haskey(atmosphere_variable_names(config), "snowfall")
        @test atmosphere_variable_names(snowy)["snowfall"] == "snowfall"
        @test atmospheres.nora3_accumulated_variables(snowy)["snowfall"] == "snowfall_amount_acc"

        # A lead is one DAP2 request: the constraint is zero-based and percent-encoded, and the
        # response's arrays come back in file order, not the requested one, with the fill as NaN.
        subset = atmospheres.NORA3Subset(2:3, 5:7, zeros(2), zeros(3), zeros(2, 3), zeros(2, 3), zeros(2, 3))
        @test atmospheres.dods_constraint(["a"], subset) == "a.a%5B0%5D%5B0%5D%5B4:6%5D%5B1:2%5D"
        header =
            "Dataset {\n    Structure {\n        Float32 b[time = 1][height = 1][y = 3][x = 2];\n    } b;\n" *
            "    Structure {\n        Float32 a[time = 1][height = 1][y = 3][x = 2];\n    } a;\n} f.nc;\n\nData:\n"
        a = Float32.(reshape(1:6, 2, 3))
        b = a .+ 10
        b[2, 3] = NCDatasets.fillvalue(Float32)
        encode(slab) = vcat(
            reinterpret(UInt8, hton.(UInt32[length(slab), length(slab)])),
            reinterpret(UInt8, hton.(vec(slab))),
        )
        response = vcat(Vector{UInt8}(header), encode(b), encode(a))
        slabs = atmospheres.parse_dods(response, ["a", "b"], subset)
        @test slabs["a"] == a
        @test slabs["b"][1, 1] == 11
        @test isnan(slabs["b"][2, 3])
        @test_throws ErrorException atmospheres.parse_dods(response, ["a", "c"], subset)

        # One hour accumulating 3 kg/m² of precipitation, 2 of it solid: with snowfall the liquid
        # part is written as precipitation, floored at zero where rounding puts solid above total;
        # without, precipitation is the total.
        mktempdir() do tmp
            for (case, expected_precipitation) in ((config, 3), (snowy, 1))
                accumulated = atmospheres.nora3_accumulated_variables(case)
                slab(value) = fill(Float32(value), 2, 3)
                previous = Dict(source => slab(0) for source in values(accumulated))
                slabs = Dict(source => slab(3600) for source in values(accumulated))
                slabs["precipitation_amount_acc"] = slab(3 * 3600)
                slabs[atmospheres.NORA3_SNOWFALL_SOURCE] = slab(2 * 3600)
                slabs[atmospheres.NORA3_SNOWFALL_SOURCE][1, 1] = 3 * 3600 + 1
                for source in values(atmospheres.NORA3_INSTANTANEOUS_VARIABLES)
                    slabs[source] = slab(1)
                end
                slabs[atmospheres.NORA3_EASTWARD_SOURCE] = slab(1)
                slabs[atmospheres.NORA3_NORTHWARD_SOURCE] = slab(0)

                NCDataset(joinpath(tmp, "$(case.snowfall).nc"), "c") do output
                    variables = atmospheres.nora3_prepared_variables(case)
                    atmospheres.define_monthly_file!(output, subset, [DateTime(2020, 1, 1)], variables)
                    atmospheres.write_step!(output, 1, slabs, previous, subset, accumulated)

                    @test output["precipitation"][2, 2, 1] == expected_precipitation
                    @test output["swrad"][2, 2, 1] == 1
                    @test haskey(output, "snowfall") == case.snowfall
                    if case.snowfall
                        @test output["snowfall"][2, 2, 1] == 2
                        @test output["precipitation"][1, 1, 1] == 0
                    end
                end
            end
        end

        # The rotation angle is measured from east to the source grid's local x axis.
        east_aligned_longitude = [10.0 10.0; 10.1 10.1; 10.2 10.2]
        east_aligned_latitude = [59.0 59.5; 59.0 59.5; 59.0 59.5]
        @test all(isapprox(0.0), grid_rotation_angle(east_aligned_longitude, east_aligned_latitude))

        north_aligned_longitude = [10.0 10.5; 10.0 10.5; 10.0 10.5]
        north_aligned_latitude = [59.0 59.0; 59.1 59.1; 59.2 59.2]
        @test all(isapprox(π / 2), grid_rotation_angle(north_aligned_longitude, north_aligned_latitude))

        # The last column repeats the previous difference rather than being left undefined.
        angle = grid_rotation_angle(east_aligned_longitude, east_aligned_latitude)
        @test size(angle) == size(east_aligned_longitude)
        @test angle[end, 1] == angle[end-1, 1]

        # Rotating by zero is the identity; by π/2 sends (u, v) to (-v, u).
        eastward, northward = rotate_to_east_north(zeros(2, 2), fill(3.0, 2, 2), fill(4.0, 2, 2))
        @test all(eastward .== 3.0) && all(northward .== 4.0)
        eastward, northward = rotate_to_east_north(fill(π / 2, 2, 2), fill(3.0, 2, 2), fill(4.0, 2, 2))
        @test all(isapprox(-4.0), eastward) && all(isapprox(3.0), northward)

        # Rotating and unrotating returns the original components.
        angle = [0.3 -1.2; 2.0 0.7]
        u = [1.0 -2.0; 3.0 0.5]
        v = [-1.5 2.5; 0.0 4.0]
        eastward, northward = rotate_to_east_north(angle, u, v)
        back_u, back_v = rotate_to_east_north(-angle, eastward, northward)
        @test all(isapprox.(back_u, u; atol = 1e-12))
        @test all(isapprox.(back_v, v; atol = 1e-12))

        # Bilinear interpolation is exact for a field linear in the projected coordinates.
        source = ProjectedAtmosphereGrid(collect(0.0:100.0:400.0), collect(0.0:100.0:300.0), "+proj=longlat +datum=WGS84")
        slab = Float32[1 + 2 * x + 3 * y for x in source.x, y in source.y]
        x = [50.0 150.0; 250.0 375.0]
        y = [25.0 175.0; 100.0 290.0]
        output = Matrix{Float32}(undef, 2, 2)
        interpolate_to_target!(output, slab, x, y, source)
        expected = Float32[1 + 2 * x[index] + 3 * y[index] for index in eachindex(x)]
        @test all(isapprox.(vec(output), expected; rtol = 1e-5))

        # A target node outside the source window is refused rather than extrapolated, because the
        # usual cause is a download that predates a change to `resolution` or `padding`.
        @test isnothing(validate_target_coverage(x, y, source))
        @test_throws ErrorException validate_target_coverage([500.0;;], [0.0;;], source)

        # An empty or unsorted record axis is an error; a hole in it is a warning.
        @test_throws ErrorException validate_atmosphere_records(AtmosphereRecord[])
        contiguous = [AtmosphereRecord(DateTime(2020, 1, 1, hour), "a.nc", hour + 1) for hour in 0:3]
        @test isnothing(validate_atmosphere_records(contiguous))
        gapped = [
            AtmosphereRecord(DateTime(2020, 1, 1, 0), "a.nc", 1),
            AtmosphereRecord(DateTime(2020, 1, 1, 5), "a.nc", 2),
        ]
        @test_logs (:warn,) validate_atmosphere_records(gapped)
    end

    @testset "file round-trip" begin
        # The real NORA3 projection, so the coordinate transform is exercised for real.
        proj4 = "+proj=lcc +lat_0=66.3 +lon_0=-42 +lat_1=66.3 +lat_2=66.3 +no_defs +R=6.371e+06"

        mktempdir() do tmp
            # The twelve hours the fixture month below holds.
            period = (; start_date = DateTime(2020, 1, 1), stop_date = DateTime(2020, 1, 1, 11))
            config = test_atmosphere_config(; data_root = tmp, period...)
            grid = LatitudeLongitudeGrid(
                CPU();
                size = (8, 10, 2),
                longitude = (10.2, 11.02),
                latitude = (59.0, 59.93),
                z = (-10.0, 0.0),
            )
            longitude, latitude = atmosphere_target_axes(grid, config)

            # A source window in projected meters that comfortably covers the prepared grid, found by
            # projecting the prepared nodes and padding the result by two source cells.
            probe = ProjectedAtmosphereGrid([0.0, 1.0], [0.0, 1.0], proj4)
            probe_x, probe_y = atmospheres.projected_atmosphere_nodes(longitude, latitude, probe)
            spacing = 3000.0
            source_x = collect(
                range(
                    (floor(minimum(probe_x) / spacing) - 2) * spacing,
                    step = spacing,
                    length = ceil(Int, (maximum(probe_x) - minimum(probe_x)) / spacing) + 5,
                ),
            )
            source_y = collect(
                range(
                    (floor(minimum(probe_y) / spacing) - 2) * spacing,
                    step = spacing,
                    length = ceil(Int, (maximum(probe_y) - minimum(probe_y)) / spacing) + 5,
                ),
            )
            Nx, Ny = length(source_x), length(source_y)
            x_matrix = repeat(source_x, 1, Ny)
            y_matrix = repeat(reshape(source_y, 1, Ny), Nx, 1)

            # Linear in the projected coordinates, so bilinear interpolation must reproduce it.
            analytic(x, y) = 1.0 + 2.0e-5 * x + 3.0e-5 * y

            # `MultiYearNORA3`'s default backend keeps ten time indices in memory, so the fixture
            # needs at least that many steps.
            dates = atmospheres.nora3_month_dates(2020, 1)[1:12]
            mkpath(atmosphere_directory(config))
            source_file = joinpath(atmosphere_directory(config), "NORA3_202001.nc")

            NCDataset(source_file, "c") do ds
                defDim(ds, "x", Nx)
                defDim(ds, "y", Ny)
                defDim(ds, "time", length(dates))
                defVar(ds, "x", Float64, ("x",))[:] = source_x
                defVar(ds, "y", Float64, ("y",))[:] = source_y
                defVar(ds, "time", dates, ("time",))
                defVar(ds, "projection_lambert", Int32, (); attrib = ["proj4" => proj4])
                for variable in atmospheres.ATMOSPHERE_VARIABLES
                    written = defVar(ds, variable.name, Float32, ("x", "y", "time"))
                    for step in 1:length(dates)
                        written[:, :, step] = Float32.(analytic.(x_matrix, y_matrix) .+ step)
                    end
                end
            end

            result = regrid_atmosphere(grid, config)
            @test result.output_file == atmosphere_path(config)
            @test length(result.times) == length(dates)
            @test result.times == dates
            @test sort(result.variables) == sort([v.name for v in atmospheres.ATMOSPHERE_VARIABLES])

            NCDataset(result.output_file) do ds
                # The layout the simulation-time reader requires: (longitude, latitude, time) in
                # Julia order, uniform 1D centers, CF time.
                @test NCDatasets.dimnames(ds["air_temperature_2m"]) == ("lon", "lat", "time")
                @test size(ds["air_temperature_2m"]) == (length(longitude), length(latitude), length(dates))
                @test all(isapprox(ds["lon"][2] - ds["lon"][1]), diff(ds["lon"][:]))
                @test all(isapprox(ds["lat"][2] - ds["lat"][1]), diff(ds["lat"][:]))
                @test ds["time"][:] == dates
                @test ds["air_temperature_2m"].attrib["units"] == "K"
                @test ds["swrad"].attrib["units"] == "W m-2"

                # Every variable is present and finite — an atmospheric field has no land mask to
                # excuse a NaN.
                for variable in atmospheres.ATMOSPHERE_VARIABLES
                    @test haskey(ds, variable.name)
                    @test all(isfinite, ds[variable.name][:, :, :])
                end

                # The regridded values match the analytic field at the prepared nodes.
                source = ProjectedAtmosphereGrid(source_x, source_y, proj4)
                node_x, node_y = atmospheres.projected_atmosphere_nodes(ds["lon"][:], ds["lat"][:], source)
                for step in (1, 7, 12)
                    expected = Float32.(analytic.(node_x, node_y) .+ step)
                    @test all(isapprox.(ds["swrad"][:, :, step], expected; rtol = 1e-5))
                end
            end

            # A second month cut to a different source window is refused rather than read with the
            # first month's coordinates — the hazard when `padding` changes and the download skips
            # months already present.
            february = atmospheres.nora3_month_dates(2020, 2)[1:3]
            NCDataset(joinpath(atmosphere_directory(config), "NORA3_202002.nc"), "c") do ds
                defDim(ds, "x", Nx - 1)
                defDim(ds, "y", Ny)
                defDim(ds, "time", length(february))
                defVar(ds, "x", Float64, ("x",))[:] = source_x[1:end-1]
                defVar(ds, "y", Float64, ("y",))[:] = source_y
                defVar(ds, "time", february, ("time",))
                defVar(ds, "projection_lambert", Int32, (); attrib = ["proj4" => proj4])
                for variable in atmospheres.ATMOSPHERE_VARIABLES
                    defVar(ds, variable.name, Float32, ("x", "y", "time"))[:, :, :] .= 1.0f0
                end
            end
            both_months = test_atmosphere_config(data_root = tmp, start_date = first(dates),
                                                 stop_date = last(february))
            @test_throws ErrorException regrid_atmosphere(grid, both_months)
            rm(joinpath(atmosphere_directory(config), "NORA3_202002.nc"))

            # ...and the produced file satisfies the reader contract end to end.
            dataset = MultiYearNORA3(config)
            @test dataset.size == (length(longitude), length(latitude))
            @test dataset.all_dates == dates
            @test_nowarn NORA3PrescribedAtmosphere(CPU(), Float32; dataset)
            @test_nowarn NORA3PrescribedRadiation(CPU(), Float32; dataset)
            # In the grid's float type: Float64 beside a Float32 grid leaves NumericalEarth's air–ice
            # skin temperature uninferable, which fails the GPU compile.
            surfaces = NORA3PrescribedRadiation(CPU(), Float32; dataset).surface_properties
            @test surfaces.sea_ice.albedo isa Float32 && surfaces.sea_ice.emissivity isa Float32
            @test surfaces.ocean.albedo isa Float32 && surfaces.ocean.emissivity isa Float32
            @test isnothing(prescribed_atmosphere(config, CPU()).precipitation_flux.snow)

            # A month holding total precipitation is refused by a snowfall config, and a month
            # holding snowfall by a config without, since either would get the snow wrong.
            @test_throws ErrorException regrid_atmosphere(
                grid,
                test_atmosphere_config(; data_root = tmp, snowfall = true, output_file = "snowy.nc", period...),
            )
            snowy = test_atmosphere_config(;
                data_root = tmp,
                output_directory = "nora3_snow",
                snowfall = true,
                output_file = "snowy.nc",
                period...,
            )
            mkpath(atmosphere_directory(snowy))
            snowy_source = joinpath(atmosphere_directory(snowy), "NORA3_202001.nc")
            cp(source_file, snowy_source)
            NCDataset(snowy_source, "a") do ds
                written = defVar(ds, "snowfall", Float32, ("x", "y", "time"))
                for step in 1:length(dates)
                    written[:, :, step] = Float32.(analytic.(x_matrix, y_matrix) .+ 100step)
                end
            end
            @test atmospheres.nora3_month_matches(snowy, snowy_source)
            @test !atmospheres.nora3_month_matches(config, snowy_source)
            @test_throws ErrorException regrid_atmosphere(
                grid,
                test_atmosphere_config(; data_root = tmp, output_directory = "nora3_snow", period...),
            )

            # ...and a snowfall config reading its own months prepares `snowfall`, which the
            # atmosphere carries as snow.
            snowy_result = regrid_atmosphere(grid, snowy)
            @test "snowfall" in snowy_result.variables
            snow = prescribed_atmosphere(snowy, CPU()).precipitation_flux.snow
            @test snow isa FieldTimeSeries
            prepared_snowfall = NCDataset(ds -> Float32.(ds["snowfall"][:, :, 1]), atmosphere_path(snowy))
            @test interior(snow, :, :, 1, 1) ≈ prepared_snowfall
            @test prepared_snowfall ≉ NCDataset(ds -> Float32.(ds["precipitation"][:, :, 1]), atmosphere_path(snowy))

            nora3 = FjordSim.Atmospheres.NORA3
            series(; kw...) = nora3.NORA3FieldTimeSeries(
                :temperature,
                CPU(),
                Float32;
                dataset,
                start_date = first(dates),
                end_date = last(dates),
                kw...,
            )
            record(step) = NCDataset(result.output_file) do ds
                Float32.(coalesce.(ds["air_temperature_2m"][:, :, step], NaN32))
            end

            full = series()
            # The time axis must carry the grid's float type. `native_times` gives `Float64` seconds,
            # and against a `Float32` grid that makes the interpolation weight — and so the
            # interpolated value — `Float64`, which boxes inside GPU kernels.
            @test eltype(full.times) === eltype(full.grid)
            @test full.times[1] == 0
            @test full.times[2] - full.times[1] == 3600
            @test interior(full, :, :, 1, 1) ≈ record(1)

            # A sub-range must read the records it is timestamped for. `time_indices` counts slots of
            # the series, which coincide with records of the file only when the series spans it, so
            # reading the file by slot would shift the whole atmosphere by the selection's offset.
            offset = 4
            shifted = nora3.NORA3FieldTimeSeries(
                :temperature,
                CPU(),
                Float32;
                dataset,
                start_date = dates[offset],
                end_date = last(dates),
            )
            @test interior(shifted, :, :, 1, 1) ≈ record(offset)
            @test interior(shifted, :, :, 1, 1) ≉ record(1)
            @test length(shifted.times) == length(dates) - offset + 1
            @test shifted.times[1] == 0

            # `reference_date` moves where t = 0 sits without touching which records are read, which
            # is what lets the atmosphere and the forcing share an origin.
            anchored = series(reference_date = first(dates) - Hour(3))
            @test anchored.times[1] == 3 * 3600
            @test interior(anchored, :, :, 1, 1) ≈ record(1)

            # A date the file does not carry is refused. Dropping it would leave the series one slot
            # short of the axis it was built for, so every later slot would read the wrong record.
            @test_throws ErrorException nora3.nora3_time_indices(
                dataset,
                [first(dates), first(dates) - Hour(1)],
                :temperature,
            )
        end
    end

    @testset "reader window" begin
        # A prepared file with fewer steps than the backend's default window. Written by hand rather
        # than through `prepare_atmosphere`, because the point is the reader, not the regrid.
        nora3 = atmospheres.NORA3

        mktempdir() do tmp
            config = test_atmosphere_config(data_root = tmp)
            dates = [DateTime(2020, 1, 1) + Hour(step - 1) for step in 1:3]
            longitude = collect(10.0:0.02:10.1)
            latitude = collect(59.0:0.02:59.1)

            NCDataset(atmosphere_path(config), "c") do ds
                defDim(ds, "lon", length(longitude))
                defDim(ds, "lat", length(latitude))
                defDim(ds, "time", length(dates))
                defVar(ds, "lon", Float64, ("lon",))[:] = longitude
                defVar(ds, "lat", Float64, ("lat",))[:] = latitude
                defVar(ds, "time", dates, ("time",))
                for variable in atmospheres.ATMOSPHERE_VARIABLES
                    written = defVar(ds, variable.name, Float32, ("lon", "lat", "time"))
                    for step in eachindex(dates)
                        written[:, :, step] = fill(Float32(step), length(longitude), length(latitude))
                    end
                end
            end

            dataset = MultiYearNORA3(config)
            @test dataset.size == (length(longitude), length(latitude))
            @test atmosphere_date_range(config) == (first(dates), last(dates))

            # The default backend asks for ten slots. Left unclamped that wraps `time_indices` past 1
            # more than once, which the wrap split cannot express: the first chunk comes out empty and
            # `copyto!` accepts the short read, leaving the tail of the window stale.
            fts = nora3.NORA3FieldTimeSeries(
                :temperature,
                CPU(),
                Float32;
                dataset,
                start_date = first(dates),
                end_date = last(dates),
            )
            @test length(fts.times) == length(dates)
            for step in eachindex(dates)
                @test all(isapprox(Float32(step)), interior(fts, :, :, 1, step))
            end
        end
    end
end

@testset "Simulations" begin
    @testset "field snapshot writer" begin
        # The JLD2 writer exists for what NetCDF will not take. Its config validates like the NetCDF
        # one, so the checks that matter are the shared ones.
        writer = FieldSnapshotWriter(
            name = :surface,
            output_file = "snapshots_surface.jld2",
            variables = (:η,),
            interval = 3hour,
            overwrite_existing = true,
        )
        @test writer.variables === (:η,)
        @test writer.interval == 3hour
        @test_throws ArgumentError FieldSnapshotWriter(
            name = :surface, output_file = "s.jld2", variables = (:η,),
            interval = 0, overwrite_existing = true,
        )
        @test_throws ArgumentError FieldSnapshotWriter(
            name = :surface, output_file = "s.jld2", variables = (),
            interval = 3hour, overwrite_existing = true,
        )

        # It names a file, so `results_path` resolves one; and it is not a checkpointer, so a setup
        # naming only this one still gets `checkpoint_at_end = false`.
        @test FjordSim.Simulations.output_path_trait(writer) isa
              FjordSim.Simulations.NamesOutputFile
        @test FjordSim.Simulations.checkpoint_trait(writer) isa
              FjordSim.Simulations.NotCheckpointing

        # `snapshot_outputs` is shared with `SnapshotWriter` — the same resolution and the same error
        # for a name the model lacks, whatever the file format.
        mktempdir() do tmp
            # An immersed grid needs one halo point more than a bare one, and the model checks it.
            (; grid) = immersed_test_grid(
                joinpath(tmp, "bathymetry.nc"); size = (4, 4, 3), halo = (3, 3, 3),
            )
            model = HydrostaticFreeSurfaceModel(
                grid;
                tracers = (:T, :S),
                buoyancy = SeawaterBuoyancy(),
                free_surface = SplitExplicitFreeSurface(grid, cfl = 0.7),
            )
            outputs = FjordSim.Simulations.snapshot_outputs(writer, model)
            @test keys(outputs) == (:η,)
            @test_throws ArgumentError FjordSim.Simulations.snapshot_outputs(
                FieldSnapshotWriter(
                    name = :surface, output_file = "s.jld2", variables = (:nope,),
                    interval = 3hour, overwrite_existing = true,
                ),
                model,
            )
        end
    end

    @testset "config" begin
        simulation_forcing_path = FjordSim.Simulations.simulation_forcing_path
        checkpoints = FjordSim.Simulations.checkpoints
        loop_output_paths = FjordSim.Simulations.loop_output_paths
        validate_writers = FjordSim.Simulations.validate_writers

        # No field has a default, so omitting any is an UndefKeywordError rather than a
        # plausible-looking run. Every field is swept, not a hand-picked subset, so adding one to
        # `RunConfig` without a default is covered the moment `test_run_fields` names it.
        fields = test_run_fields()
        @test Set(keys(fields)) == Set(fieldnames(RunConfig))
        for name in fieldnames(RunConfig)
            @test_throws UndefKeywordError RunConfig(; delete!(copy(fields), name)...)
        end
        @test_throws UndefKeywordError RunConfig()

        # The same rule holds one level down, and that is where it matters most: the model config
        # is where the scientific choices live, so a default there would be one fjord's physics
        # silently applied to another's.
        model_fields = test_model_fields()
        @test Set(keys(model_fields)) == Set(fieldnames(CoupledHydrostaticModel))
        for name in fieldnames(CoupledHydrostaticModel)
            @test_throws UndefKeywordError CoupledHydrostaticModel(;
                delete!(copy(model_fields), name)...
            )
        end

        # `Base.@kwdef` on a *parametric* struct dispatches on the declared field types instead of
        # converting. So a field given in another type is a MethodError, not a silent conversion.
        @test_throws MethodError test_run_config(loops = 2.0)
        @test test_run_config(loops = 2).loops === 2
        # The run lasts from `start_date` to `stop_date`, in the seconds Oceananigans' clock counts.
        @test FjordSim.Simulations.run_duration(test_run_config(
            start_date = DateTime(2020, 1, 1), stop_date = DateTime(2020, 1, 1, 1),
        )) === 3600.0
        # The nested configs are the other exception, and deliberately so: each has a hand-written
        # keyword constructor that converts, so the rule a reader learns from `RunConfig` does
        # not silently mislead them about the four types they will write far more often.
        @test test_checkpoint_writer(interval = 3600).interval === 3600.0
        @test test_snapshot_writer(interval = 3600).interval === 3600.0
        @test test_time_stepping(cfl = 1//10).cfl === 0.1

        # A writer with no schedule, or with nothing to write, is rejected at construction — that is
        # a struct invariant, not something `build_simulation` should be discovering.
        @test_throws ArgumentError test_snapshot_writer(interval = 0.0)
        @test_throws ArgumentError test_snapshot_writer(variables = ())
        @test_throws ArgumentError test_checkpoint_writer(interval = 0.0)
        @test_throws ArgumentError test_progress_callback(interval = 0.0)

        # `extra_kwargs` is the escape hatch, and it can only *add*. A slot that reaches no
        # constructor, and a key that would win the splat over a keyword `coupled_model` already
        # passes, are both rejected at construction — where the setup file that made the
        # mistake is still what the error is about. Without the second check, a stray `tracers`
        # would silently disagree with `model_tracers`, which `build_simulation` already used to
        # pick the forcing terms and the open tracer boundaries before the model existed.
        @test_throws ArgumentError test_model_config(extra_kwargs = (ocean_mdoel = (;),))
        @test_throws ArgumentError test_model_config(
            extra_kwargs = (ocean_model = (tracers = (:T,),),),
        )
        @test_throws ArgumentError test_model_config(
            extra_kwargs = (ocean_model = (free_surface = nothing,),),
        )
        @test_throws ArgumentError test_model_config(extra_kwargs = (coupled_model = (radiation = nothing,),))
        @test_throws ArgumentError test_model_config(extra_kwargs = (ocean_simulation = (Δt = 1.0,),))
        # A slot holding something that is not a keyword set says so, rather than failing at the
        # splat inside `coupled_model` after the grid has been built.
        @test_throws ArgumentError test_model_config(extra_kwargs = (ocean_model = 1,))
        # An omitted slot is empty rather than missing, so `coupled_model` splats all three
        # unconditionally.
        empty_slots = test_model_config()
        for slot in keys(FjordSim.Simulations.EXTRA_KWARG_SLOTS)
            @test FjordSim.Simulations.extra_kwargs(empty_slots, slot) === (;)
        end
        # A keyword the built-in method does not already pass goes through untouched.
        timestepped = test_model_config(extra_kwargs = (ocean_model = (timestepper = :SplitRungeKutta3,),))
        @test FjordSim.Simulations.extra_kwargs(timestepped, :ocean_model) ==
              (timestepper = :SplitRungeKutta3,)

        # Two callbacks under one name replace each other in `simulation.callbacks`, so only the
        # last would ever fire — the same failure `validate_writers` rejects for writers.
        @test_throws ArgumentError FjordSim.Simulations.validate_callbacks(
            test_run_config(
                callbacks = (test_progress_callback(), test_progress_callback()),
            ),
        )
        @test isnothing(
            FjordSim.Simulations.validate_callbacks(test_run_config(callbacks = ())),
        )

        config = test_run_config()
        # Every field is concrete or parameterized — `isconcretetype(typeof(config))` would be vacuous,
        # since `typeof` never returns an abstract type.
        @test all(isconcretetype, fieldtypes(typeof(config)))
        @test all(isconcretetype, fieldtypes(typeof(test_snapshot_writer())))
        @test all(isconcretetype, fieldtypes(CheckpointWriter))
        @test all(isconcretetype, fieldtypes(AdaptiveTimeStep))

        # The tracer list reaches `build_simulation` through a hook rather than a field read, so a
        # model config that names its tracers differently still composes.
        @test model_tracers(test_model_config()) == (:T, :S)
        # A simulated setup with no model config is told to name one, at the first thing that needs it.
        @test_throws "model_config" model_tracers(nothing)

        # `free_surface` is dispatched, not a plain scalar: a fixture grid is enough to build the
        # object `coupled_model` would hand `HydrostaticFreeSurfaceModel`.
        free_surface_grid = LatitudeLongitudeGrid(CPU(), test_grid_config())
        @test free_surface(SplitExplicitFreeSurfaceConfig(cfl = 0.7), free_surface_grid) isa
              SplitExplicitFreeSurface

        # `model_biogeochemistry`'s fallback is the identity, so a setup naming `nothing` or a
        # pre-built biogeochemistry never sees the hook.
        @test isnothing(model_biogeochemistry(nothing, free_surface_grid))

        # A config without the hook is an error naming the method to define, not passed on as if it
        # were the built object.
        @test_throws "FjordSim.Simulations.model_closure(config::HooklessClosure" model_closure(
            HooklessClosure(), free_surface_grid, nothing, nothing,
        )
        @test_throws "FjordSim.Simulations.model_biogeochemistry(config::HooklessBiogeochemistry" model_biogeochemistry(
            HooklessBiogeochemistry(), free_surface_grid,
        )
        @test_throws "FjordSim.Simulations.model_sea_ice(config::HooklessSeaIce" FjordSim.Simulations.model_sea_ice(
            HooklessSeaIce(), free_surface_grid, nothing,
        )

        # `run_tag` is the wall-clock launch instant, so every invocation names its own files, and moving
        # `start_date` leaves it alone. It is constant for the life of the process, since
        # `results_path`, `log_path` and the checkpointer all have to agree.
        @test occursin(r"^\d{8}T\d{6}$", run_tag(config))
        @test run_tag(config) == FjordSim.Simulations.LAUNCH_TAG[]
        @test run_tag(test_run_config(start_date = DateTime(1999, 12, 31))) ==
              FjordSim.Simulations.LAUNCH_TAG[]

        # The tag is inserted before the extension either way, and the loop index goes on top of it so a
        # looped run gives each repetition its own file. The filename is the writer's; only the root
        # is the run config's.
        writer = test_snapshot_writer()
        with_run_tag() do
            @test results_path(writer, config) ==
                  joinpath(TEST_RESULTS_ROOT, "snapshots_test_$PINNED_RUN_TAG.nc")
            @test results_path(writer, config, 7) ==
                  joinpath(TEST_RESULTS_ROOT, "snapshots_test_$(PINNED_RUN_TAG)_loop07.nc")

            # An absolute path relocates just that file.
            relocated = test_snapshot_writer(output_file = "/elsewhere/run.nc")
            @test results_path(relocated, config) == "/elsewhere/run_$PINNED_RUN_TAG.nc"
        end

        # A single run keeps the shorter name; only a looped one gains the index.
        @test FjordSim.Simulations.loop_output_path(writer, config, 1) ==
              results_path(writer, config)
        looped = test_run_config(loops = 3)
        @test FjordSim.Simulations.loop_output_path(writer, looped, 1) ==
              results_path(writer, looped, 1)

        # Which writers checkpoint, and which name a file the run should report, are traits rather
        # than `isa` tests — so a setup naming no `CheckpointWriter` writes none, and the reported
        # list is the snapshots alone even though the checkpointer also writes files.
        @test !checkpoints(test_snapshot_writer())
        @test checkpoints(test_checkpoint_writer())
        @test checkpoints(config)
        snapshots_only = test_run_config(writers = (test_snapshot_writer(),))
        @test !checkpoints(snapshots_only)
        @test !checkpoints(test_run_config(writers = ()))
        with_run_tag() do
            @test loop_output_paths(config, 1) == [results_path(writer, config)]
            @test loop_output_paths(test_run_config(writers = ()), 1) == String[]
        end

        # Two checkpointing writers, or two writers under one name, are rejected before anything is
        # read: `run!` cannot tell which checkpoint to resume from, and the second writer under a
        # name silently replaces the first so one of the requested files is never written.
        @test isnothing(validate_writers(config))
        @test_throws ArgumentError validate_writers(test_run_config(
            writers = (test_checkpoint_writer(), test_checkpoint_writer()),
        ))
        @test_throws ArgumentError validate_writers(test_run_config(
            writers = (test_snapshot_writer(), test_snapshot_writer(output_file = "other.nc")),
        ))

        # The window every loop replays, which every prepared input must span. It does not grow
        # with `loops`, since each repetition replays the same interval.
        window = test_run_config(
            start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
        )
        @test coverage_window(window) == (DateTime(2020, 1, 1), DateTime(2021, 1, 1))
        @test coverage_window(test_run_config(
            start_date = DateTime(2020, 1, 1),
            stop_date = DateTime(2021, 1, 1),
            loops = 5,
        )) == coverage_window(window)
        @test isnothing(coverage_window(nothing))     # a setup naming no run config
        # A dataset's own period, independent of the run's.
        @test coverage_window(test_atmosphere_config(
            start_date = DateTime(2019, 6, 1), stop_date = DateTime(2022, 1, 1),
        )) == (DateTime(2019, 6, 1), DateTime(2022, 1, 1))

        # The months a download fetches and a prepare step reads: every month the period touches,
        # its end exclusive, so a period ending at midnight on the first fetches nothing of that
        # month.
        coverage_months = FjordSim.Utils.coverage_months
        @test coverage_months((DateTime(2024, 10, 1), DateTime(2026, 10, 1))) ==
              [(year, month) for year in 2024:2026 for month in 1:12
               if DateTime(2024, 10, 1) <= DateTime(year, month, 1) < DateTime(2026, 10, 1)]
        @test coverage_months((DateTime(2020, 12, 15), DateTime(2021, 1, 1, 1))) ==
              [(2020, 12), (2021, 1)]
        @test coverage_months(coverage_window(window)) == [(2020, month) for month in 1:12]

        # The checkpoint prefix carries the loop index because the checkpoint itself does not: the state
        # records the clock but not which repetition produced it. It carries no run tag, so a later launch
        # can name — and so resume — the checkpoints of the one before it.
        @test FjordSim.Simulations.checkpoint_prefix(3) == "checkpoint_loop03"

        # Architecture resolution shares `interpolation_architecture`'s Val methods, so :cpu pins the
        # CPU and an unknown selector is rejected rather than silently defaulted.
        @test run_architecture(test_run_config(architecture = :cpu)) isa CPU
        @test_throws ArgumentError run_architecture(
            test_run_config(architecture = :tpu),
        )

        # Every prerequisite is reported as the command that produces it, and every check runs before
        # anything is read or allocated, so the temporary root stays empty apart from the stub.
        mktempdir() do tmp
            bathymetry_config = test_bathymetry_config(data_root = tmp)
            fjord(forcing_config, river_config) = FjordConfig(;
                grid_config = test_grid_config(),
                bathymetry_config,
                forcing_config,
                river_config,
                run_config = test_run_config(results_root = tmp),
            )

            forcing_config = test_forcing_config(data_root = tmp)
            rivers = StubRivers(
                tmp, "rivers.nc", FjordSim.Rivers.RiverLocation[], zeros(0, 0),
                Dict{String,Matrix{Float32}}(),
            )
            with_rivers = fjord(forcing_config, rivers)
            without_rivers = fjord(forcing_config, nothing)
            rivers_only = fjord(nothing, rivers)

            @test_throws "prepare_bathymetry" build_simulation(with_rivers)

            touch(bathymetry_path(bathymetry_config))
            # A setup naming forcing is told to prepare it next, since the rivers are not in it...
            @test simulation_forcing_path(without_rivers.forcing_config) == forcing_path(forcing_config)
            @test_throws "prepare_forcing" build_simulation(without_rivers)
            @test_throws "prepare_forcing" build_simulation(with_rivers)

            # ...one naming none is asked for no forcing at all, rivers or not...
            @test isnothing(simulation_forcing_path(rivers_only.forcing_config))
            @test_throws "add_rivers" build_simulation(rivers_only)

            # ...and a config naming rivers is then told to run add_rivers, which writes their file.
            touch(forcing_path(forcing_config))
            @test_throws "add_rivers" build_simulation(with_rivers)
        end
    end

    @testset "time coverage" begin
        validate_time_coverage = FjordSim.Simulations.validate_time_coverage
        covered = (DateTime(2020, 1, 1, 12), DateTime(2020, 12, 31, 12))

        # Both readers use `Cyclical()` time indexing, which wraps rather than failing outside its
        # data, so a run that outlasts its forcing would quietly replay the beginning.
        day = Day(1)
        @test isnothing(validate_time_coverage(
            "forcing", covered, DateTime(2020, 1, 1, 12), DateTime(2020, 1, 1, 12) + day, "x",
        ))
        @test isnothing(validate_time_coverage(
            "forcing", covered, DateTime(2020, 6, 1), DateTime(2020, 6, 1) + day, "x",
        ))
        # A source that cannot report its dates is skipped rather than blocking the run.
        @test isnothing(validate_time_coverage(
            "atmosphere", nothing, DateTime(2019, 1, 1), DateTime(2060, 1, 1), "x",
        ))

        @test_throws ErrorException validate_time_coverage(
            "forcing", covered, DateTime(2020, 1, 1), DateTime(2020, 1, 2), "x",   # starts before the data
        )
        @test_throws ErrorException validate_time_coverage(
            "forcing", covered, DateTime(2020, 12, 31), DateTime(2021, 1, 1), "x", # runs past the data
        )

        mktempdir() do tmp
            filepath = joinpath(tmp, "forcing.nc")
            dates = [DateTime(2020, 1, 1, 12) + Hour(24 * (step - 1)) for step in 1:5]
            NCDataset(filepath, "c") do ds
                defDim(ds, "time", length(dates))
                defVar(ds, "time", dates, ("time",))
            end
            # A hook on the forcing config, the mirror of `atmosphere_date_range`, rather than a bare
            # read of a path dispatched on nothing — so a source whose prepared files are not this
            # NetCDF layout is not validated by a reader it does not use.
            forcing_config = test_forcing_config(data_root = tmp)
            @test forcing_date_range(forcing_config, filepath) == (first(dates), last(dates))
            @test isnothing(forcing_date_range(nothing, filepath))
        end
    end

    @testset "time axis padding" begin
        pad_time_steps = FjordSim.Regridding.pad_time_steps
        pad_atmosphere_records = FjordSim.Atmospheres.pad_atmosphere_records
        ForcingTimeStep = FjordSim.Regridding.ForcingTimeStep
        SourceRecord = FjordSim.Regridding.SourceRecord

        step(date, index) =
            ForcingTimeStep(date, SourceRecord(date, "a.nc", index), SourceRecord(date, "a.nc", index), 0.0f0)
        steps = [step(DateTime(2020, 1, 1, 12), 1), step(DateTime(2020, 1, 2, 12), 2)]

        # A period the axis already spans leaves it alone.
        @test length(pad_time_steps(steps, (DateTime(2020, 1, 1, 12), DateTime(2020, 1, 2, 12)))) == 2

        # A window reaching past either end gets one replicated record there, carrying the same source
        # records and blend weight, so the written field is identical to its neighbour.
        padded = pad_time_steps(steps, (DateTime(2020, 1, 1), DateTime(2020, 1, 3)))
        @test [entry.date for entry in padded] == [
            DateTime(2020, 1, 1),
            DateTime(2020, 1, 1, 12),
            DateTime(2020, 1, 2, 12),
            DateTime(2020, 1, 3),
        ]
        @test first(padded).lower.index == 1 && first(padded).upper.index == 1
        @test last(padded).lower.index == 2 && last(padded).weight == 0.0f0

        # A pad may reach at most one record spacing. Unbounded it would manufacture the very coverage
        # `validate_time_coverage` exists to verify: one replicated December would "cover" a window a
        # year past the data, and the run would interpolate twelve months between identical records.
        @test_throws ErrorException pad_time_steps(
            steps, (DateTime(2019, 12, 31, 11), DateTime(2020, 1, 2, 12)),
        )
        @test_throws ErrorException pad_time_steps(
            steps, (DateTime(2020, 1, 1, 12), DateTime(2020, 1, 3, 13)),
        )
        # Exactly one spacing is allowed at each end.
        @test length(pad_time_steps(steps, (DateTime(2019, 12, 31, 12), DateTime(2020, 1, 3, 12)))) == 4
        # A one-record axis has no spacing to bound a pad by, and says so instead of guessing.
        @test_throws ErrorException pad_time_steps(
            [first(steps)], (DateTime(2020, 1, 1), DateTime(2020, 1, 1, 12)),
        )

        records = [
            AtmosphereRecord(DateTime(2020, 1, 1, 0), "n.nc", 1),
            AtmosphereRecord(DateTime(2020, 1, 1, 1), "n.nc", 2),
        ]

        # A pad points at the same file and index, so `validate_source_consistency` sees no new file.
        padded = pad_atmosphere_records(records, (DateTime(2019, 12, 31, 23), DateTime(2020, 1, 1, 2)))
        @test [entry.date for entry in padded] == [
            DateTime(2019, 12, 31, 23),
            DateTime(2020, 1, 1, 0),
            DateTime(2020, 1, 1, 1),
            DateTime(2020, 1, 1, 2),
        ]
        @test [entry.index for entry in padded] == [1, 1, 2, 2]
        @test all(entry -> entry.filepath == "n.nc", padded)

        @test_throws ErrorException pad_atmosphere_records(
            records, (DateTime(2019, 12, 31, 22), DateTime(2020, 1, 1, 1)),
        )
        @test_throws ErrorException pad_atmosphere_records(
            records, (DateTime(2020, 1, 1, 0), DateTime(2020, 1, 1, 3)),
        )
    end

    @testset "loop restart clocks" begin
        # `restart_loop!` resets clocks with NumericalEarth's `reset_clock!`, which reaches every
        # component, including a sea-ice component with no clock of its own.
        @test isnothing(Oceananigans.Simulations.reset_clock!(FreezingLimitedOceanTemperature()))
    end

    @testset "penetrating shortwave" begin
        model_radiative_forcing = FjordSim.Simulations.model_radiative_forcing
        add_radiative_forcing = FjordSim.Simulations.add_radiative_forcing

        # `nothing` keeps the whole shortwave in the top cell: no forcing, nothing added.
        @test isnothing(model_radiative_forcing(nothing, nothing))
        forcing = (; S = 1)
        @test add_radiative_forcing(forcing, nothing) === forcing

        # The blue-green decay scale stands for a chlorophyll, which clear water bounds.
        @test_throws ArgumentError TwoColorRadiationConfig(
            first_color_fraction = 0.58, first_decay_scale = 0.35, second_decay_scale = 50,
        )

        # One column of 1 m cells, so each cell's share of the shortwave is the exponential's.
        grid = RectilinearGrid(CPU(), Float32; size = (1, 1, 20), x = (0, 1), y = (0, 1), z = (-20, 0),
                               topology = (Periodic, Periodic, Bounded))
        config = TwoColorRadiationConfig(first_color_fraction = 0.58, first_decay_scale = 0.35,
                                         second_decay_scale = 3)
        radiation = model_radiative_forcing(config, grid)
        @test radiation isa NumericalEarth.TwoColorRadiation
        @test radiation.first_color_fraction === 0.58f0
        @test 1 / radiation.second_absorption_coefficient ≈ 3 rtol = 1e-4

        # Added to the temperature forcing, beside whatever is there, which is where
        # `OceanSeaIceModel` looks for it.
        @test add_radiative_forcing((; T = 1, S = 2), radiation) == (; T = (1, radiation), S = 2)
        @test add_radiative_forcing((;), radiation).T === radiation
        model = HydrostaticFreeSurfaceModel(grid; tracers = (:T, :S), buoyancy = nothing,
                                            forcing = add_radiative_forcing((;), radiation))
        @test NumericalEarth.Oceans.get_radiative_forcing(model) === radiation

        # The column absorbs the whole surface flux, the part reaching the seabed in the bottom cell,
        # and the top cell only the share both bands lose in its first metre.
        radiation.surface_flux[1, 1, 1] = 1
        heating = [radiation(1, 1, k, grid, nothing, nothing) for k in 1:20]
        @test sum(heating) ≈ 1 rtol = 1e-5
        @test heating[20] ≈ 0.58 * (1 - exp(-1 / 0.35)) + 0.42 * (1 - exp(-1 / 3)) rtol = 1e-4
    end

    @testset "downslope flow" begin
        Downslope = FjordSim.Downslope
        @test_throws ArgumentError DownslopeFlow(name = :downslope, tracers = (:T, :S), friction_timescale = 0)
        @test_throws ArgumentError DownslopeFlow(name = :downslope, tracers = (), friction_timescale = 1000)

        # Column i = 1 is a 20 m shelf, i = 2 and 3 are 60 m deep, on 10 m levels.
        mktempdir() do dir
            bottom_height = fill(-60.0, 3, 3)
            bottom_height[1, :] .= -20.0
            (; grid) = immersed_test_grid(joinpath(dir, "bathymetry.nc"); size = (3, 3, 6), halo = (3, 3, 3),
                                          bottom_height)
            FT = eltype(grid)
            buoyancy = SeawaterBuoyancy(FT; equation_of_state = TEOS10EquationOfState(FT))
            model = HydrostaticFreeSurfaceModel(grid; buoyancy, tracers = (:T, :S))
            volume = [Oceananigans.Operators.Vᶜᶜᶜ(i, j, k, grid) for i in 1:3, j in 1:3, k in 1:6]
            wet = [!Oceananigans.Grids.inactive_node(i, j, k, grid, Center(), Center(), Center())
                   for i in 1:3, j in 1:3, k in 1:6]
            content(c) = sum(interior(c)[wet] .* volume[wet])

            # Shelf water saltier, the deep columns stratified so it sinks to level 2 and no further.
            salinity = fill(32.0, 3, 3, 6)
            salinity[1, :, :] .= 34.0
            salinity[2:3, :, 1] .= 35.0
            set!(model; T = 8.0, S = salinity)
            step = Downslope.DownslopeStep(model, (:T, :S), 1000.0)
            before = copy(interior(model.tracers.S))
            salt = content(model.tracers.S)

            Downslope.downslope_step!(model, step, 60.0)
            S = interior(model.tracers.S)
            @test content(model.tracers.S) ≈ salt rtol = 1e-6
            @test all(S[1, :, 5] .< 34)                           # the shelf's bottom cell gave water
            @test all(S[2, :, 2] .> 32)                           # and it arrived at the neutral level
            @test S[2, :, 1] == before[2, :, 1]                   # not below it
            @test S[3, :, :] == before[3, :, :]                   # a deep column beside a deep one is left alone
            @test all(32 .<= S[wet] .<= 35)
            @test all(interior(model.tracers.T)[wet] .== 8)       # a uniform tracer stays uniform

            # Lighter shelf water stays where it is.
            salinity[1, :, :] .= 31.0
            set!(model; T = 8.0, S = salinity)
            before = copy(interior(model.tracers.S))
            Downslope.downslope_step!(model, step, 60.0)
            @test interior(model.tracers.S) == before

            @test_throws ArgumentError Downslope.DownslopeStep(model, (:T, :e), 1000.0)

            # With a state update, the same water moves and the model's diagnosed state follows it;
            # the hydrostatic pressure stands for that state. Without one, it is left a step behind.
            attach_callback! = FjordSim.Simulations.attach_callback!
            flow = DownslopeFlow(name = :downslope, tracers = (:T, :S), friction_timescale = 1000)
            salinity[1, :, :] .= 34.0
            pressure = model.pressure.pHY′
            function after_callback(callback)
                simulation = (; model = (; ocean = (; model)), callbacks = Dict{Symbol,Any}(), Δt = 60.0)
                attach_callback!(simulation, callback, test_run_config())
                set!(model; T = 8.0, S = salinity)
                Oceananigans.TimeSteppers.update_state!(model)
                simulation.callbacks[:downslope](simulation)
                moved, diagnosed = copy(interior(model.tracers.S)), copy(interior(pressure))
                Oceananigans.TimeSteppers.update_state!(model)
                return moved, diagnosed, copy(interior(pressure))
            end
            moved, stale, current = after_callback(flow)
            @test stale != current
            moved_with_update, diagnosed, current = after_callback(DownslopeFlowWithStateUpdate(flow))
            @test moved_with_update == moved
            @test diagnosed == current
        end
    end

    @testset "slab sea ice" begin
        model_sea_ice = FjordSim.Simulations.model_sea_ice
        time_step! = Oceananigans.TimeSteppers.time_step!

        # A plain component passes through untouched.
        liquidus = FreezingLimitedOceanTemperature()
        @test model_sea_ice(liquidus, nothing, nothing) === liquidus

        # Float32, because `sea_ice_simulation`'s own default heat flux is in the global float type
        # and fails against the snow slab on such a grid.
        grid = LatitudeLongitudeGrid(
            CPU(), Float32;
            size = (4, 4, 2),
            halo = (4, 4, 4),
            longitude = (10, 11),
            latitude = (60, 61),
            z = (-20, 0),
        )
        ocean = ocean_simulation(
            grid;
            momentum_advection = nothing,
            tracer_advection = nothing,
            closure = nothing,
            coriolis = nothing,
        )
        sea_ice = model_sea_ice(SlabSeaIce(ice_salinity = 0, conductivity = 2), grid, ocean)
        @test sea_ice.model.ice_thermodynamics.internal_heat_flux.conductivity === 2.0f0
        @test eltype(sea_ice.model.ice_consolidation_thickness) === Float32
        @test eltype(sea_ice.model.sea_ice_density) === Float32
        @test eltype(sea_ice.model.snow_density) === Float32
        @test isnothing(sea_ice.model.dynamics)
        @test sea_ice.model.clock isa Oceananigans.TimeSteppers.Clock{Float64}

        # Fresh water supercooled after the first step, since supercooling present when the coupled
        # model initializes is not passed to the ice. Freezing it back to its freezing point, which
        # falls with depth, must turn all the released heat into ice and take no salt from the water.
        coupled = OceanSeaIceModel(ocean, sea_ice)
        set!(ocean.model; T = 1, S = 0)
        time_step!(coupled, 600)
        supercooling = 0.5
        set!(ocean.model; T = -supercooling, S = 0)
        for _ in 1:3
            time_step!(coupled, 600)
        end

        ocean_properties = coupled.interfaces.ocean_properties
        phase_transitions = sea_ice.model.phase_transitions
        z = Oceananigans.Grids.znodes(grid, Center())
        freezing = ClimaSeaIce.SeaIceThermodynamics.melting_temperature.(Ref(phase_transitions.liquidus), 0, z)
        released = ocean_properties.reference_density * ocean_properties.heat_capacity *
                   sum((freezing .+ supercooling) .* diff(Oceananigans.Grids.znodes(grid, Face())))
        ice_volume = interior(sea_ice.model.ice_thickness) .* interior(sea_ice.model.ice_concentration)
        expected = released / (phase_transitions.density * phase_transitions.reference_latent_heat)
        @test all(isapprox.(ice_volume, expected; rtol = 0.01))
        @test all(iszero, interior(ocean.model.tracers.S))
        # The ice base is at the surface freezing point, a little above the top cell's, so a small
        # interface heat flux keeps warming that cell after the freeze.
        @test all(k -> all(isapprox.(interior(ocean.model.tracers.T)[:, :, k], freezing[k]; atol = 1e-4)), 1:2)

        # The sea-ice snapshot writer goes on the sea-ice simulation, which the coupled model steps,
        # and splits its file as Oceananigans names the parts: the first renamed `_part1` at the
        # split, the next `_part2`. The VM's sync relies on those names to find finished parts.
        writer = SeaIceSnapshotWriter(
            name = :sea_ice,
            output_file = "snapshots_sea_ice.jld2",
            variables = (:h, :ℵ),
            interval = 600,
            split_times = [sea_ice.model.clock.time + 900],
            overwrite_existing = true,
        )
        @test_throws ArgumentError FjordSim.Simulations.sea_ice_simulation_of(liquidus, writer)
        mktempdir() do tmp
            run_config = test_run_config(; results_root = tmp)
            simulation = Simulation(coupled; Δt = 600, verbose = false)
            attach_writer!(simulation, writer, run_config, 1)
            @test haskey(sea_ice.output_writers, :sea_ice)
            for _ in 1:3
                time_step!(simulation)
            end

            filepath = FjordSim.Simulations.loop_output_path(writer, run_config, 1)
            stem = splitext(filepath)[1]
            @test !isfile(filepath)
            @test isfile(stem * "_part1.jld2")
            jldopen(stem * "_part2.jld2") do file
                iterations = sort(parse.(Int, filter(name -> all(isdigit, name), keys(file["timeseries/h"]))))
                @test !isempty(iterations)
                @test file["timeseries/h/$(last(iterations))"] ≈ interior(sea_ice.model.ice_thickness)
            end
        end
    end

    @testset "initial conditions" begin
        resolve_initial_conditions = FjordSim.Simulations.resolve_initial_conditions
        initial_conditions_date = FjordSim.Simulations.initial_conditions_date
        forcing_state = FjordSim.Simulations.forcing_state
        results_state = FjordSim.Simulations.results_state

        # An unnamed date reads the run's own start_date; a named one is taken as given.
        @test initial_conditions_date(FromForcing(), DateTime(2020, 1, 1, 12)) == DateTime(2020, 1, 1, 12)
        @test initial_conditions_date(FromForcing(DateTime(2020, 6, 1)), DateTime(2020, 1, 1, 12)) ==
              DateTime(2020, 6, 1)

        # A literal NamedTuple is already what `set!` wants, so it passes through by identity.
        constants = (T = 5.0, S = 33.0)
        @test resolve_initial_conditions(constants, nothing, nothing, (:T, :S)) === constants
        @test FromForcing() isa FjordSim.Configs.AbstractInitialConditionsConfig

        Nx, Ny, Nz = 6, 5, 4

        mktempdir() do tmp
            bathymetry_config = test_bathymetry_config(data_root = tmp)
            (; grid_config, grid) = immersed_test_grid(
                bathymetry_path(bathymetry_config);
                size = (Nx, Ny, Nz),
                halo = (3, 3, 3),
            )

            # A prepared forcing file: land is NaN, and every variable has a `_lambda` twin the state
            # reader must ignore. Each record is filled with its own index, so a state read from the
            # wrong record is visible.
            dates = [DateTime(2020, 1, 1, 12), DateTime(2020, 1, 2, 12)]
            forcing_file = write_prepared_forcing(
                joinpath(tmp, "forcing.nc");
                size = (Nx, Ny, Nz),
                dates,
                value = (name, index) -> index,
                land = (1, 1, 1),
            )

            state = forcing_state(forcing_file, grid, DateTime(2020, 1, 2, 12), (:T, :S))
            @test keys(state) == (:T, :S, :u, :v)
            @test size(state.T) == (Nx, Ny, Nz)
            @test size(state.u) == (Nx + 1, Ny, Nz)     # u is on x faces
            @test size(state.v) == (Nx, Ny + 1, Nz)     # v is on y faces
            # Converted to the grid's element type, since a Union{Missing,Float32} array cannot be
            # moved to a GPU and a mismatched element type need not convert on the device.
            @test all(array -> eltype(array) === eltype(grid), values(state))
            @test all(array -> all(isfinite, array), values(state))
            @test state.T[1, 1, 1] == 0                 # land zeroed
            @test state.T[2, 2, 2] == 2                 # the second record, not the first

            # The date must be on the axis: a nearest-record fallback would silently start the run
            # somewhere else.
            @test_throws ErrorException forcing_state(forcing_file, grid, DateTime(2020, 1, 3, 12), (:T, :S))

            # A results file: time is seconds from the writing run's model zero, so a calendar date
            # needs the `start_date` attribute `build_simulation` records.
            function write_results(filepath, attributes; times = [0.0, 3600.0, 7200.0])
                NCDataset(filepath, "c"; attrib = attributes) do ds
                    defDim(ds, "λ_caa", Nx)
                    defDim(ds, "φ_aca", Ny)
                    defDim(ds, "z_aac", Nz)
                    defDim(ds, "λ_faa", Nx + 1)
                    defDim(ds, "φ_afa", Ny + 1)
                    defDim(ds, "time", 3)
                    defVar(ds, "time", times, ("time",))
                    for (name, xdim, ydim, nx, ny) in (
                        ("T", "λ_caa", "φ_aca", Nx, Ny),
                        ("S", "λ_caa", "φ_aca", Nx, Ny),
                        ("u", "λ_faa", "φ_aca", Nx + 1, Ny),
                        ("v", "λ_caa", "φ_afa", Nx, Ny + 1),
                    )
                        defVar(ds, name, Float32, (xdim, ydim, "z_aac", "time"))
                        for index in 1:3
                            ds[name][:, :, :, index] = fill(Float32(10 * index), (nx, ny, Nz))
                        end
                    end
                end

                return filepath
            end

            tagged = joinpath(tmp, "snapshots_tagged.nc")
            write_results(tagged, ["start_date" => string(DateTime(2020, 1, 1, 12))])

            # No date takes the last record, which is the only thing an untagged file can offer.
            untagged = joinpath(tmp, "snapshots_untagged.nc")
            write_results(untagged, Pair{String,String}[])
            @test results_state(untagged, grid, nothing, (:T, :S)).T[1, 1, 1] == 30
            @test_throws ErrorException results_state(untagged, grid, DateTime(2020, 1, 1, 13), (:T, :S))

            # With the attribute, a date resolves to its record.
            @test results_state(tagged, grid, DateTime(2020, 1, 1, 13), (:T, :S)).T[1, 1, 1] == 20
            @test results_state(tagged, grid, DateTime(2020, 1, 1, 12), (:T, :S)).T[1, 1, 1] == 10
            @test_throws ErrorException results_state(tagged, grid, DateTime(2020, 6, 1), (:T, :S))
            # With no `interval` there is no schedule to be near, so a date between records is not one.
            @test_throws ErrorException results_state(tagged, grid, DateTime(2020, 1, 1, 13, 0, 30), (:T, :S))

            # An adaptive time step writes each record a little after its scheduled instant; the
            # writer's `interval` lets the scheduled instant still name it, up to half an interval
            # either side, and no further.
            drifted = write_results(
                joinpath(tmp, "snapshots_drifted.nc"),
                ["start_date" => string(DateTime(2020, 1, 1, 12)), "interval" => 3600.0];
                times = [0.0, 3634.6, 7221.0],
            )
            @test results_state(drifted, grid, DateTime(2020, 1, 1, 13), (:T, :S)).T[1, 1, 1] == 20
            @test results_state(drifted, grid, DateTime(2020, 1, 1, 14), (:T, :S)).T[1, 1, 1] == 30
            @test_throws ErrorException results_state(drifted, grid, DateTime(2020, 1, 1, 15), (:T, :S))

            # A state file from another grid is a clear error rather than a silent misread.
            wrong = joinpath(tmp, "wrong_grid.nc")
            NCDataset(wrong, "c") do ds
                defDim(ds, "λ_caa", Nx + 1)
                defDim(ds, "φ_aca", Ny)
                defDim(ds, "z_aac", Nz)
                defDim(ds, "time", 1)
                defVar(ds, "time", [0.0], ("time",))
            end
            @test_throws DimensionMismatch results_state(wrong, grid, nothing, (:T, :S))

            # The hook takes the whole setup, and each source reads the component its data is in.
            forcing_config = ConstantForcing(tmp, basename(forcing_file), "forcing.png", 8.0)
            setup = FjordConfig(; grid_config, bathymetry_config, forcing_config,
                run_config = test_run_config(results_root = tmp))

            # `FromResults` resolves a relative path against `results_root`, like `output_file` does.
            @test resolve_initial_conditions(FromResults("snapshots_tagged.nc"), grid, setup, (:T, :S)).T[1, 1, 1] == 30
            @test_throws ErrorException resolve_initial_conditions(FromResults("absent.nc"), grid, setup, (:T, :S))

            # And `FromForcing` with no date reads the run's own start_date, which the fixture puts at
            # noon to match the axis `write_prepared_forcing` writes.
            @test resolve_initial_conditions(FromForcing(), grid, setup, (:T, :S)).T[2, 2, 2] == 1
            # With no forcing config there is no file to read a state from.
            unforced = FjordConfig(; grid_config, bathymetry_config, run_config = setup.run_config)
            @test_throws "forcing_config" resolve_initial_conditions(FromForcing(), grid, unforced, (:T, :S))
        end
    end

    @testset "initial state" begin
        resolve_initial_conditions = FjordSim.Simulations.resolve_initial_conditions
        initial_state_filename = FjordSim.InitialState.initial_state_filename

        Nx, Ny, Nz = 6, 5, 4
        start_date = DateTime(2020, 1, 1)

        mktempdir() do tmp
            bathymetry_config = test_bathymetry_config(data_root = tmp)
            # A land column, so the regridded state has dry cells to mark.
            bottom_height = fill(-40.0, (Nx, Ny))
            bottom_height[1, 1] = 0.0
            (; grid_config, grid) = immersed_test_grid(
                bathymetry_path(bathymetry_config);
                size = (Nx, Ny, Nz),
                bottom_height,
            )
            config = NorKystInitialStateConfig(
                data_root = tmp,
                output_directory = "norkyst_initial",
                parameters = ["temperature", "salinity", "u_eastward", "v_northward"],
                start_date = start_date,
            )

            # Nothing downloaded is an error naming the step that downloads it.
            @test_throws "download_initial_state" regrid_initial_state(grid, config, start_date)

            # The download for the day `start_date` falls in: one daily mean, stamped at noon.
            mkpath(initial_state_directory(config))
            downloaded = write_hourly_source_stub(
                joinpath(initial_state_directory(config), initial_state_filename(config, start_date));
                dates = [DateTime(2020, 1, 1, 12)],
                longitude = (9.9, 11.1),
                latitude = (58.9, 60.1),
                depths = [0.0, 20.0, 50.0],
                value = (name, level, index) -> name == "temperature" ? 7.0f0 :
                                                name == "salinity" ? 34.0f0 : 0.1f0,
            )

            result = regrid_initial_state(grid, config, start_date)
            @test result.output_file == initial_state_path(config)
            @test result.date == DateTime(2020, 1, 1, 12)    # the source record's own instant
            @test sort(result.variables) == ["S", "T", "u", "v"]
            NCDataset(result.output_file) do ds
                @test DateTime(ds.attrib["start_date"]) == start_date
                @test ds.dim["time"] == 1
                @test !haskey(ds, "T_lambda")
            end

            run_config = test_run_config(results_root = tmp, start_date = start_date)
            initialized(; kwargs...) = FjordConfig(; grid_config, bathymetry_config, run_config, kwargs...)
            state = resolve_initial_conditions(
                FromInitialState(), grid, initialized(initial_state_config = config), (:T, :S),
            )
            @test keys(state) == (:T, :S, :u, :v)
            @test size(state.u) == (Nx + 1, Ny, Nz)
            @test state.T[3, 3, 2] ≈ 7
            @test state.S[3, 3, 2] ≈ 34
            @test state.T[1, 1, 2] == 0                       # land zeroed

            # The record is chosen when the file is prepared, so a file prepared for another
            # start_date is refused rather than read.
            later = test_run_config(results_root = tmp, start_date = DateTime(2020, 1, 2))
            @test_throws "prepared for start_date" resolve_initial_conditions(
                FromInitialState(), grid, initialized(initial_state_config = config, run_config = later),
                (:T, :S),
            )
            absent = NorKystInitialStateConfig(
                data_root = tmp,
                output_directory = "norkyst_initial",
                output_file = "absent.nc",
                parameters = config.parameters,
                start_date = start_date,
            )
            @test_throws "prepare_initial_state" resolve_initial_conditions(
                FromInitialState(), grid, initialized(initial_state_config = absent), (:T, :S),
            )
            @test_throws "initial_state_config" resolve_initial_conditions(
                FromInitialState(), grid, initialized(), (:T, :S),
            )

            # The setup-level drivers take the date from the initial-state config. A day already
            # downloaded is not fetched again, which is what lets this run offline.
            setup = FjordConfig(; grid_config, bathymetry_config, initial_state_config = config, run_config)
            @test download_initial_state(setup) == downloaded
            @test prepare_initial_state(setup).date == DateTime(2020, 1, 1, 12)
            # What the step stores is what a run expects. The initial state takes the bathymetry's
            # settings from its file, so one made on an outdated bathymetry is refused as well.
            from_state = test_run_config(results_root = tmp, initial_conditions = FromInitialState())
            validate() = FjordSim.Provenance.validate_prepared_files(
                FjordSim.Simulations.prepared_files(setup, from_state),
            )
            stamp_bathymetry(bathymetry) = FjordSim.Provenance.record_settings(
                bathymetry_path(bathymetry_config),
                FjordSim.Bathymetry.bathymetry_settings(grid_config, bathymetry, nothing),
            )
            stamp_bathymetry(bathymetry_config)
            prepare_initial_state(setup)
            @test_logs @test isnothing(validate())
            stamp_bathymetry(test_bathymetry_config(data_root = tmp, minimum_depth = 99.0))
            prepare_initial_state(setup)
            stamp_bathymetry(bathymetry_config)
            @test_throws "in this order: prepare_initial_state." validate()
            # Independent of the run config, so a setup naming none prepares it just the same.
            @test prepare_initial_state(
                FjordConfig(; grid_config, bathymetry_config, initial_state_config = config),
            ).date == DateTime(2020, 1, 1, 12)
        end
    end

    @testset "checkpoint resume" begin
        resume_loop = FjordSim.Simulations.resume_loop
        checkpoint_prefix = FjordSim.Simulations.checkpoint_prefix

        mktempdir() do tmp
            resuming(; kwargs...) =
                test_run_config(; results_root = tmp, loops = 4, pickup = true, kwargs...)

            # Without `pickup` the run always starts at the first repetition.
            @test resume_loop(resuming(pickup = false)) == 1

            # With `pickup` but no checkpoints, it warns and starts from the beginning rather than
            # failing — `run!` itself tolerates a missing checkpoint the same way.
            @test (@test_logs (:warn,) resume_loop(resuming())) == 1

            # The loop index is read back out of the checkpoint filename, because the checkpoint state
            # records the clock but not which repetition produced it.
            touch(joinpath(tmp, checkpoint_prefix(1) * "_iteration50.jld2"))
            touch(joinpath(tmp, checkpoint_prefix(3) * "_iteration7.jld2"))
            touch(joinpath(tmp, checkpoint_prefix(3) * "_iteration90.jld2"))
            @test resume_loop(resuming()) == 3

            # Checkpoints carry no run tag, so they are resumed whichever launch wrote them and whatever
            # `start_date` it ran — there is one resumable run per results directory. Snapshots are named
            # per launch but checkpoints are not, so `pickup` still finds them.
            with_run_tag() do
                @test resume_loop(resuming(start_date = DateTime(2021, 5, 6, 7))) == 3
            end

            # For the same reason a fresh run is refused where checkpoints already are: it would leave
            # them beside its own, and a later `pickup` would resume the highest-numbered one, likely
            # the earlier run's.
            @test_throws r"already holds checkpoints" resume_loop(resuming(pickup = false))

            # `pickup` with no checkpointing writer is a config contradicting itself — nothing this
            # run writes could ever be resumed from — so it is rejected rather than left to fail
            # inside `run!`.
            @test_throws ArgumentError resume_loop(
                resuming(writers = (test_snapshot_writer(),)),
            )
        end
    end

    @testset "checks before the model build" begin
        # Building the model is the slow stage, so a setup that cannot run is refused before it.
        mktempdir() do tmp
            bathymetry_config = test_bathymetry_config(data_root = tmp)
            (; grid_config) = immersed_test_grid(
                bathymetry_path(bathymetry_config); size = (8, 8, 4), halo = (3, 3, 3),
            )
            build(; kwargs...) = build_simulation(FjordConfig(;
                grid_config,
                bathymetry_config,
                model_config = UnbuiltModel(),
                boundary_condition_configs = (),
                run_config = test_run_config(;
                    results_root = tmp,
                    writers = (test_snapshot_writer(),),
                    kwargs...,
                ),
            ))
            downslope(tracers) = DownslopeFlow(; name = :downslope, tracers, friction_timescale = 1000)

            @test_throws "reached the model build" build()
            @test_throws "reached the model build" build(callbacks = (downslope((:T, :S)),))

            @test_throws "not_a_field" build(writers = (test_snapshot_writer(variables = (:T, :not_a_field)),))
            @test_throws "missing_tracer" build(callbacks = (downslope((:T, :missing_tracer)),))
            @test_throws "missing_tracer" build(
                callbacks = (DownslopeFlowWithStateUpdate(downslope((:T, :missing_tracer))),),
            )

            # The setup is saved before the model is built, so a run that fails there has it too.
            @test any(startswith("setup_"), readdir(tmp))

            # A bathymetry made with other settings than the setup has is refused, naming the step.
            made_from(; kwargs...) = FjordSim.Bathymetry.bathymetry_settings(
                grid_config, test_bathymetry_config(; data_root = tmp, kwargs...), nothing,
            )
            stamp(settings) = FjordSim.Provenance.record_settings(bathymetry_path(bathymetry_config), settings)
            stamp(made_from())
            @test_logs min_level = Base.CoreLogging.Warn @test_throws "reached the model build" build()
            stamp(made_from(minimum_depth = bathymetry_config.minimum_depth + 1))
            @test_throws "bathymetry.minimum_depth" build()
            @test_throws "prepare_bathymetry" build()
            stamp(made_from())

            touch(joinpath(tmp, FjordSim.Simulations.checkpoint_prefix(1) * "_iteration50.jld2"))
            @test_throws "already holds checkpoints" build()
        end

        # A model config that does not state its fields is not checked here.
        validate_required_fields = FjordSim.Simulations.validate_required_fields
        @test isnothing(validate_required_fields(test_run_config(), nothing))

        # The tracer a closure adds is a field too, also when a closure config holds that closure.
        grid = LatitudeLongitudeGrid(CPU(), test_grid_config())
        names(closure) = FjordSim.Simulations.model_field_names(
            test_model_config(; closure), grid;
            biogeochemistry = nothing, boundary_data_config = nothing, river_columns = nothing,
        )
        catke = CATKEVerticalDiffusivity()
        @test :e ∉ names(nothing)
        @test :e in names(catke)
        @test :e in names(BoundarySponge(base = catke, width_cells = 2, viscosity = 1, diffusivity = 1))
    end

    @testset "build simulation" begin
        # The "Run config" testset only reaches build_simulation's two prerequisite errors, so
        # everything past them — the HydrostaticFreeSurfaceModel, the coupled OceanSeaIceModel and the
        # tracer top boundary conditions NumericalEarth reads its freshwater exchange out of — is
        # otherwise never executed. Synthetic inputs keep it on the CPU with no ~/FjordSim_data.
        mktempdir() do tmp
            # Small, but the halo is a real setup's: WENO plus a biharmonic closure sets the floor, and
            # an ImmersedBoundaryGrid needs one point more than that in every direction.
            Nx, Ny, Nz = 16, 16, 8
            bathymetry_config = test_bathymetry_config(data_root = tmp)
            (; grid_config) = immersed_test_grid(
                bathymetry_path(bathymetry_config);
                size = (Nx, Ny, Nz),
                halo = (7, 7, 7),
            )

            # The open lateral boundary reads its exterior state from the prepared boundary file, so
            # this build needs one — the file is what makes the boundary open rather than a wall.
            boundaries_config = test_boundaries_config(data_root = tmp)
            forcing_config = test_forcing_config(data_root = tmp)
            write_prepared_forcing(forcing_path(forcing_config); size = (Nx, Ny, Nz))
            write_prepared_boundaries(
                boundary_data_path(boundaries_config);
                size = (Nx, Ny, Nz),
                dates = [DateTime(2020, 1, 1, 12), DateTime(2020, 1, 2, 12)],
            )

            # `atmosphere_config` stays unnamed, so both prescribed_atmosphere hooks yield nothing and the
            # coupled model runs ocean-only — which is what keeps this off the network and off a GPU.
            #
            # Every build below varies only String/Float64/Int/Bool fields, so all of them share one
            # `RunConfig` instantiation and one `build_simulation` specialization. Overriding
            # any of the nested-config fields here — `writers` above all — or the model config would
            # change a type and recompile the whole coupled model.
            #
            # `extra_kwargs` passes `verbose = false`, against `Simulation`'s default of `true`, so the
            # build below also shows the splat reaching the constructor it names.
            model_config = test_model_config(extra_kwargs = (ocean_simulation = (verbose = false,),))
            fjord(; kwargs...) = FjordConfig(;
                grid_config,
                bathymetry_config,
                forcing_config,
                boundary_data_config = boundaries_config,
                model_config,
                boundary_condition_configs = test_boundary_conditions(),
                run_config = test_run_config(; results_root = tmp, kwargs...),
            )

            config = fjord()
            run_config = config.run_config
            snapshot, checkpointer = run_config.writers
            @test isnothing(config.atmosphere_config)
            @test isnothing(config.river_config)

            simulation = build_simulation(config)
            @test simulation isa Simulation
            @test simulation.stop_time == FjordSim.Simulations.run_duration(run_config)

            ocean_model = simulation.model.ocean.model
            @test Set(keys(ocean_model.tracers)) ⊇ Set((:T, :S))

            # The names the writers are checked against before the build are the built model's own.
            stated_names = FjordSim.Simulations.model_field_names(
                model_config, ocean_model.grid;
                biogeochemistry = nothing, config.boundary_data_config, river_columns = nothing,
            )
            @test Set(stated_names) == Set(keys(Oceananigans.fields(ocean_model)))

            # The coupled model must have accepted (ocean, sea_ice) in that order — the flipped call
            # throws rather than mis-assembling, so reaching here at all pins the argument order.
            @test simulation.model.ocean isa Simulation
            @test !isnothing(simulation.model.sea_ice)

            # And the model's own tracer top conditions still expose the freshwater exchange after
            # passing through HydrostaticFreeSurfaceModel's boundary-condition materialization.
            S_top = ocean_model.tracers.S.boundary_conditions.top
            @test NumericalEarth.Oceans.extract_freshwater_flux(S_top.condition) isa AbstractField

            # The progress callback is attached under the name its config names.
            @test haskey(simulation.callbacks, :progress)

            # `extra_kwargs` reaches the constructor it names.
            @test simulation.model.ocean.verbose == false

            # The open boundary landed on the velocity normal to the boundary config's open edge, and
            # it radiates rather than being a wall — something only a real model build can show.
            edge = only(open_edges(config.boundary_data_config))
            normal_velocity = edge in (:south, :north) ? :v : :u
            edge_bc = getproperty(
                getproperty(ocean_model.velocities, normal_velocity).boundary_conditions, edge,
            )
            @test edge_bc.classification isa
                  Oceananigans.BoundaryConditions.NormalFlow{<:Oceananigans.BoundaryConditions.NormalRadiation}

            # The barotropic transport carries the Flather condition, and Oceananigans paired the
            # Chapman condition onto η by itself — which is why nothing in FjordSim states it.
            barotropic = edge in (:south, :north) ? :V : :U
            free_surface = ocean_model.free_surface
            barotropic_bc = getproperty(
                getproperty(free_surface.barotropic_velocities, barotropic).boundary_conditions, edge,
            )
            @test barotropic_bc.classification isa
                  Oceananigans.BoundaryConditions.NormalFlow{<:Oceananigans.BoundaryConditions.GravityWaveRadiation}
            @test getproperty(free_surface.displacement.boundary_conditions, edge).classification isa
                  Oceananigans.BoundaryConditions.Value{<:Oceananigans.BoundaryConditions.SurfaceWaveRadiation}

            # The tracer open boundaries landed on the same edge, on T and S, with a real
            # NormalRadiation scheme — proving the wiring reaches a real model, not just the
            # isolated `boundary_condition_sides` function.
            for name in (:T, :S)
                tracer_edge_bc =
                    getproperty(getproperty(ocean_model.tracers, name).boundary_conditions, edge)
                @test tracer_edge_bc.classification.scheme isa
                      Oceananigans.BoundaryConditions.NormalRadiation
            end

            # The snapshot writer lands under its own name, writes exactly the variables the config
            # asked for — the check that closes the gap between "the writer is attached" and
            # "`snapshot_outputs` resolved those Symbols to the right model fields" — and records
            # `start_date`, which is the only thing that lets a later `FromResults(path, date)` turn
            # a date into a record, a snapshot's own time axis being seconds from model zero.
            #
            # As a `Set` of `Symbol`, because `NetCDFWriter` re-keys the `NamedTuple` it is given
            # into a `Dict{String}`: neither the order nor the key type survives.
            ocean_writer = simulation.model.ocean.output_writers[snapshot.name]
            @test ocean_writer.filepath == results_path(snapshot, run_config)
            @test Set(Symbol.(keys(ocean_writer.outputs))) == Set(snapshot.variables)
            @test ocean_writer.global_attributes["start_date"] == string(run_config.start_date)

            # A variable the model does not have is an error naming it, not a silently dropped
            # column discovered a run later.
            @test_throws ArgumentError FjordSim.Simulations.snapshot_outputs(
                test_snapshot_writer(variables = (:T, :not_a_field)),
                ocean_model,
            )

            # The checkpointer goes on the *coupled* simulation: `prognostic_state` of the coupled model
            # is what a resumable state is, and `run!(…; pickup)` looks for it there. Exactly one, which
            # is what `checkpoint_path` requires.
            checkpointers =
                filter(writer -> writer isa Checkpointer, collect(values(simulation.output_writers)))
            @test length(checkpointers) == 1
            @test !any(
                writer -> writer isa Checkpointer,
                values(simulation.model.ocean.output_writers),
            )

            # Naming no `CheckpointWriter` attaches none at all. Asserted on the config rather than
            # by building a second simulation: dropping the writer changes `RunConfig`'s type
            # and would recompile the whole coupled model for one boolean.
            @test !FjordSim.Simulations.checkpoints(
                test_run_config(results_root = tmp, writers = (snapshot,)),
            )
            # ...and `attach_writers!` over that tuple leaves the coupled simulation's writers alone,
            # which is the behavioral half of the same claim, on the simulation already built.
            empty!(simulation.output_writers)
            FjordSim.Simulations.attach_writers!(
                simulation,
                test_run_config(results_root = tmp, writers = (snapshot,)),
                1,
            )
            @test !any(writer -> writer isa Checkpointer, values(simulation.output_writers))
            # Put the checkpointer back, since later assertions in this testset expect it.
            attach_writer!(simulation, checkpointer, run_config, 1)

            # Looping does not widen what the prepared files must span, so a two-loop run of the same
            # window still builds; the loop index reaches the output filename.
            looped_config = fjord(loops = 2)
            looped = build_simulation(looped_config)
            @test looped.stop_time == FjordSim.Simulations.run_duration(looped_config.run_config)
            @test looped.model.ocean.output_writers[snapshot.name].filepath ==
                  results_path(snapshot, looped_config.run_config, 1)

            # Restarting a loop over the real object graph: every clock goes back to zero, the ocean
            # state does not, the writer is replaced with the next loop's file, and the ocean
            # sub-simulation is marked uninitialized so its fresh writer gets a schedule and a t = 0
            # record. Exercised without a run!, since the loop's correctness lives here rather than in
            # the time stepping.
            looped.model.clock.time = 42.0
            looped.model.clock.iteration = 7
            looped.model.ocean.model.clock.time = 42.0
            looped.model.ocean.model.clock.iteration = 7
            set!(looped.model.ocean.model, T = 9.0)
            FjordSim.Simulations.restart_loop!(looped, looped_config.run_config, 2)

            @test looped.model.clock.time == 0
            @test looped.model.clock.iteration == 0
            @test looped.model.ocean.model.clock.time == 0
            @test looped.model.ocean.model.clock.iteration == 0
            @test !looped.model.ocean.initialized
            @test looped.model.ocean.output_writers[snapshot.name].filepath ==
                  results_path(snapshot, looped_config.run_config, 2)
            # The state carried over — that is the whole point of resetting only the clocks.
            @test maximum(interior(looped.model.ocean.model.tracers.T)) ≈ 9.0
            # stop_time is untouched, so the next repetition runs the same window.
            @test looped.stop_time == FjordSim.Simulations.run_duration(looped_config.run_config)

            # A loop count below one is rejected before anything is read or allocated.
            @test_throws ArgumentError build_simulation(fjord(loops = 0))

            # Building into a `results_root` that does not exist yet creates it. Nothing else would:
            # `NetCDFWriter` creates only the `dir` keyword it is not given, and a setup naming no
            # `CheckpointWriter` has nothing else that mkpaths. `build_simulation` does it, since
            # `coupled_model` only assembles a model.
            fresh_root = joinpath(tmp, "not_created_yet", "nested")
            @test !isdir(fresh_root)
            @test build_simulation(fjord(results_root = fresh_root)) isa Simulation
            @test isdir(fresh_root)

            # Last, because the run leaves a checkpoint in `tmp` that every later build there refuses
            # to start beside.
            #
            # Stepped for real, the one check that catches a `NaN` entering through the open
            # boundary or any other wiring rather than only asserting object types. The free surface
            # and the barotropic transport are the two fields only the open boundary drives, and the
            # two the split-explicit substepping fills every substep: a boundary that walled itself
            # off, or a `NaN` from the Flather condition's own arithmetic, shows up there.
            run!(simulation)
            for field in (
                ocean_model.velocities.u, ocean_model.velocities.v, ocean_model.tracers.T,
                ocean_model.tracers.S, free_surface.displacement, free_surface.barotropic_velocities.V,
            )
                @test all(isfinite, interior(field))
            end
        end
    end

    @testset "build simulation open all round, no forcing" begin
        # A coupled model on a domain open on all four sides, which is what an open-ocean region
        # needs. Only a real build shows it: the four
        # edges' conditions have to merge without colliding, `HydrostaticFreeSurfaceModel` has to
        # regularize a `u` carrying a normal condition on two sides and a tangential one on the other
        # two, and Oceananigans has to pair its Chapman condition onto all four.
        #
        # With no interior forcing at all, but a data-driven open boundary.
        mktempdir() do tmp
            Nx, Ny, Nz = 16, 16, 8
            edges = (:south, :north, :west, :east)
            bathymetry_config = test_bathymetry_config(data_root = tmp)
            (; grid_config) = immersed_test_grid(
                bathymetry_path(bathymetry_config);
                size = (Nx, Ny, Nz),
                halo = (7, 7, 7),
            )

            boundaries_config = test_boundaries_config(data_root = tmp, open_edges = edges)
            write_prepared_boundaries(
                boundary_data_path(boundaries_config);
                size = (Nx, Ny, Nz),
                edges,
                dates = [DateTime(2020, 1, 1, 12), DateTime(2020, 1, 2, 12)],
            )

            config = FjordConfig(;
                grid_config,
                bathymetry_config,
                boundary_data_config = boundaries_config,
                model_config = test_model_config(),
                boundary_condition_configs = test_boundary_conditions(),
                run_config = test_run_config(results_root = tmp),
            )
            @test isnothing(config.forcing_config)

            # No prepared forcing is looked for, so no prerequisite error fires and no forcing terms
            # are built — the model gets Oceananigans' own empty forcing.
            @test isnothing(FjordSim.Simulations.resolve_forcing_file(config.forcing_config))
            @test simulation_forcing(config.forcing_config, nothing, nothing, (:T, :S), nothing) ==
                  NamedTuple()

            simulation = build_simulation(config)
            @test simulation isa Simulation

            ocean_model = simulation.model.ocean.model
            free_surface = ocean_model.free_surface

            # Every side of both velocities is open, and each is the right kind: normal where the
            # component crosses the edge, tangential where it runs along it.
            for (component, normal_sides, tangential_sides) in (
                (:u, (:west, :east), (:south, :north)),
                (:v, (:south, :north), (:west, :east)),
            )
                conditions = getproperty(ocean_model.velocities, component).boundary_conditions
                for side in normal_sides
                    @test getproperty(conditions, side).classification isa
                          Oceananigans.BoundaryConditions.NormalFlow{
                        <:Oceananigans.BoundaryConditions.NormalRadiation,
                    }
                end
                for side in tangential_sides
                    @test getproperty(conditions, side).classification.scheme isa
                          Oceananigans.BoundaryConditions.NormalRadiation
                end
            end

            # Both barotropic transports carry the Flather condition on the two sides they are normal
            # to, and Oceananigans paired the Chapman condition onto all four sides of η by itself.
            for (barotropic, sides) in ((:U, (:west, :east)), (:V, (:south, :north)))
                conditions =
                    getproperty(free_surface.barotropic_velocities, barotropic).boundary_conditions
                for side in sides
                    @test getproperty(conditions, side).classification isa
                          Oceananigans.BoundaryConditions.NormalFlow{
                        <:Oceananigans.BoundaryConditions.GravityWaveRadiation,
                    }
                end
            end
            for side in edges
                @test getproperty(free_surface.displacement.boundary_conditions, side).classification.scheme isa
                      Oceananigans.BoundaryConditions.SurfaceWaveRadiation
            end

            # ...and every tracer is open on all four sides.
            for tracer in (:T, :S)
                conditions = getproperty(ocean_model.tracers, tracer).boundary_conditions
                for side in edges
                    @test getproperty(conditions, side).classification.scheme isa
                          Oceananigans.BoundaryConditions.NormalRadiation
                end
            end

            # Reading a state from a forcing file that does not exist is a stated error rather than a
            # failure inside `NCDataset(nothing)` after the grid has been built.
            @test_throws ErrorException FjordSim.Simulations.resolve_initial_conditions(
                FromForcing(), nothing, config, (:T, :S),
            )
        end
    end

    @testset "run! with rivers" begin
        # The rivers through the whole build: `add_rivers` against the simulation grid, then
        # `build_simulation` reading the river file, and a run that takes the river's water into the
        # free surface. With no forcing config at all, since rivers need nothing but the bathymetry;
        # `combine_forcing` pairing them with file forcing is covered in "river forcing terms".
        mktempdir() do tmp
            Nx, Ny, Nz = 16, 16, 8
            bottom_height = fill(-80.0, (Nx, Ny))
            bottom_height[1:2, :] .= 0.0      # a coast on the west, for the mouth to snap to
            bathymetry_config = test_bathymetry_config(data_root = tmp)
            (; grid_config, grid) = immersed_test_grid(
                bathymetry_path(bathymetry_config);
                size = (Nx, Ny, Nz),
                halo = (7, 7, 7),
                bottom_height,
            )
            longitudes = Array(Oceananigans.Grids.λnodes(grid, Center()))
            latitudes = Array(Oceananigans.Grids.φnodes(grid, Center()))

            run_config = test_run_config(results_root = tmp)
            coverage = coverage_window(run_config)
            records = length(FjordSim.Rivers.river_forcing_times(coverage))
            rivers = StubRivers(
                tmp, "rivers.nc",
                [FjordSim.Rivers.RiverLocation(1, "river", longitudes[2], latitudes[8])],
                fill(500.0, 1, records),
                Dict("T" => fill(4.0f0, 1, records), "S" => zeros(Float32, 1, records)),
            )
            boundaries_config = test_boundaries_config(data_root = tmp)
            write_prepared_boundaries(
                boundary_data_path(boundaries_config);
                size = (Nx, Ny, Nz),
                dates = [DateTime(2020, 1, 1, 12), DateTime(2020, 1, 2, 12)],
            )
            place_rivers(grid, rivers; coverage)

            config = FjordConfig(;
                grid_config,
                bathymetry_config,
                river_config = rivers,
                boundary_data_config = boundaries_config,
                model_config = test_model_config(),
                boundary_condition_configs = test_boundary_conditions(),
                run_config,
            )
            @test isnothing(config.forcing_config)
            simulation = build_simulation(config)
            ocean_model = simulation.model.ocean.model

            # Every forcing term is a river's: the free surface's inflow and each tracer's source.
            @test ocean_model.forcing.η isa FjordSim.Rivers.RiverInflow
            @test ocean_model.forcing.S isa FjordSim.Rivers.RiverTracerSource
            @test ocean_model.forcing.T isa FjordSim.Rivers.RiverTracerSource

            run!(simulation)
            @test all(isfinite, interior(ocean_model.tracers.T))
            @test all(isfinite, interior(ocean_model.tracers.S))
            @test all(isfinite, interior(ocean_model.free_surface.displacement))
        end
    end
end

@testset "Validation" begin
    # `metrics.jl` is all closed-form, so every test here is against an answer known in advance
    # rather than against a recorded output.

    @testset "harmonic_fit recovers a synthetic tide" begin
        # A year at 10 minutes built from four constituents at Viker's observed amplitudes and
        # phases (METreport 11/2017, Table 3), so a failure here reads in the units the report uses.
        reference = DateTime(2014, 4, 1)
        times = [reference + Minute(10n) for n = 0:(365 * 144)]
        truth = Dict(
            "M2" => (0.119, 105.0),
            "S2" => (0.029, 46.0),
            "N2" => (0.030, 60.0),
            "O1" => (0.022, 277.0),
        )
        constituents = [c for c in TIDAL_CONSTITUENTS if haskey(truth, c.name)]
        hours(time) = Millisecond(time - reference).value / 3_600_000

        signal = map(times) do time
            value = 0.05
            for constituent in constituents
                amplitude, phase = truth[constituent.name]
                value += amplitude *
                         cos(2π / constituent.period_hours * hours(time) - deg2rad(phase))
            end
            value
        end

        fit = harmonic_fit(times, signal; constituents, reference)
        @test fit.count == length(times)
        @test fit.mean ≈ 0.05 atol = 1e-6
        for (index, constituent) in enumerate(constituents)
            amplitude, phase = truth[constituent.name]
            @test fit.amplitude[index] ≈ amplitude atol = 1e-5
            @test fit.phase[index] ≈ phase atol = 1e-3
        end

        # An exact fit leaves nothing behind, and reconstruction is its inverse — which is what
        # makes the "residual" of METreport 11/2017 Fig. 8 meaningful.
        @test fit.residual_std < 1e-9
        @test maximum(abs, reconstruct(fit, times) .- signal) < 1e-9

        # A record shorter than the longest constituent cannot resolve it, and says so.
        short = times[1:1000]
        @test_logs (:warn,) (:warn,) match_mode = :any harmonic_fit(
            short,
            signal[1:1000];
            constituents = TIDAL_CONSTITUENTS,
            reference,
        )
        @test_throws ArgumentError harmonic_fit(times[1:5], signal[1:5]; constituents, reference)
    end

    @testset "skill_metrics" begin
        observed = [1.0, 2.0, 3.0, 4.0, 5.0]

        perfect = skill_metrics(observed, observed)
        @test perfect.count == 5
        @test perfect.rmse == 0
        @test perfect.bias == 0
        @test perfect.correlation ≈ 1
        @test perfect.willmott ≈ 1
        @test perfect.murphy ≈ 1
        @test perfect.std_ratio ≈ 1

        offset = skill_metrics(observed, observed .+ 2)
        @test offset.bias ≈ 2
        @test offset.rmse ≈ 2
        @test offset.centred_rmse ≈ 0 atol = 1e-12
        # The Taylor decomposition the diagram is drawn from.
        @test offset.rmse^2 ≈ offset.bias^2 + offset.centred_rmse^2

        # Predicting the observed mean is exactly zero skill on Murphy, by construction.
        @test skill_metrics(observed, fill(3.0, 5)).murphy ≈ 0 atol = 1e-12

        # Gaps cost their own samples and nothing else.
        @test skill_metrics([1.0, NaN, 3.0], [1.0, 5.0, 3.0]).count == 2
        @test skill_metrics([NaN, NaN], [NaN, NaN]).count == 0
        @test isnan(skill_metrics([NaN, NaN], [NaN, NaN]).rmse)
        @test_throws DimensionMismatch skill_metrics([1.0], [1.0, 2.0])
    end

    @testset "barotropic and baroclinic split" begin
        thicknesses = [10.0, 10.0, 10.0, 10.0]
        profile = [0.0, 0.2, 0.4, 0.6]

        @test depth_average(profile, thicknesses) ≈ 0.3
        # METreport 11/2017 eq. 2: the deviation has zero depth average by definition.
        @test sum(baroclinic_deviation(profile, thicknesses) .* thicknesses) ≈ 0 atol = 1e-12
        # A dry bottom cell contributes neither value nor thickness.
        @test depth_average([NaN, 0.2, 0.4, 0.6], thicknesses) ≈ 0.4
        @test isnan(depth_average(fill(NaN, 4), thicknesses))
        # Unequal thicknesses weight by what is there, which is what a stretched grid needs.
        @test depth_average([0.0, 1.0], [30.0, 10.0]) ≈ 0.25
    end

    @testset "tidal_ellipses" begin
        reference = DateTime(2014, 4, 1)
        times = [reference + Minute(10n) for n = 0:(60 * 144)]
        constituents = [c for c in TIDAL_CONSTITUENTS if c.name == "M2"]
        ω = 2π / constituents[1].period_hours
        hours(time) = Millisecond(time - reference).value / 3_600_000

        # A circular current of radius 0.5: both semi-axes are the radius.
        eastward = harmonic_fit(times, [0.5 * cos(ω * hours(t)) for t in times]; constituents, reference)
        northward = harmonic_fit(times, [0.5 * sin(ω * hours(t)) for t in times]; constituents, reference)
        circular = tidal_ellipses(eastward, northward)[1]
        @test circular.semi_major ≈ 0.5 atol = 1e-6
        @test abs(circular.semi_minor) ≈ 0.5 atol = 1e-6

        # A rectilinear east-west current: no minor axis, and the major axis along east.
        flat = tidal_ellipses(eastward, harmonic_fit(times, zeros(length(times)); constituents, reference))[1]
        @test flat.semi_major ≈ 0.5 atol = 1e-6
        @test flat.semi_minor ≈ 0 atol = 1e-6
        @test flat.inclination ≈ 0 atol = 1e-3

        @test_throws ArgumentError tidal_ellipses(
            eastward,
            harmonic_fit(times, zeros(length(times));
                         constituents = [TidalConstituent("S2", 12.0)], reference),
        )
    end

    @testset "running_mean" begin
        reference = DateTime(2014, 4, 1)
        times = [reference + Hour(n) for n = 0:(60 * 24)]
        tide = [0.5 * cos(2π / 12.4206 * n) for n = 0:(60 * 24)]
        trend = [0.001 * n for n = 0:(60 * 24)]

        # 49 hours is four M2 cycles, so the tide goes and the slow signal stays — which is what
        # METreport 11/2017 eq. 3 uses it for.
        smoothed = running_mean(times, tide .+ trend, Hour(49))
        covered = findall(isfinite, smoothed)
        @test !isempty(covered)
        @test maximum(abs, smoothed[covered] .- trend[covered]) < 0.01
        # The half-window at each end is not covered and says so rather than guessing.
        @test !isfinite(smoothed[1])
        @test !isfinite(smoothed[end])
    end

    @testset "quantiles and direction_statistics" begin
        @test quantiles([1.0, 2.0, 3.0, 4.0, 5.0], [0.0, 0.5, 1.0]) ≈ [1.0, 3.0, 5.0]
        @test quantiles([3.0, 1.0, 2.0], [0.5]) ≈ [2.0]
        @test all(isnan, quantiles(Float64[], [0.5]))
        @test all(isnan, quantiles([NaN, NaN], [0.5]))

        # Compass convention: degrees clockwise from north, towards which the flow goes.
        speed, direction = direction_statistics([0.0, 1.0, 0.0, -1.0], [1.0, 0.0, -1.0, 0.0])
        @test speed ≈ ones(4)
        @test direction ≈ [0.0, 90.0, 180.0, 270.0]

        gappy_speed, gappy_direction = direction_statistics([NaN, 1.0], [1.0, 0.0])
        @test isnan(gappy_speed[1]) && isnan(gappy_direction[1])
        @test gappy_speed[2] ≈ 1.0
    end

    @testset "monthly_statistics" begin
        times = vcat(
            [DateTime(2015, 1, 1) + Hour(n) for n = 0:23],
            [DateTime(2015, 2, 1) + Hour(n) for n = 0:9],
        )
        values = vcat(fill(5.0, 24), fill(1.0, 5), fill(3.0, 5))

        statistics = monthly_statistics(times, values)
        @test statistics[(2015, 1)].count == 24
        @test statistics[(2015, 1)].mean ≈ 5.0
        @test statistics[(2015, 1)].variance ≈ 0.0
        @test statistics[(2015, 2)].count == 10
        @test statistics[(2015, 2)].mean ≈ 2.0
        # Gaps are dropped, so the count is what was actually measured — which is the column
        # METreport 11/2017 Table 6 reports beside the mean for exactly this reason.
        @test monthly_statistics(times, vcat(fill(NaN, 24), values[25:end]))[(2015, 2)].count == 10
        @test !haskey(monthly_statistics(times, vcat(fill(NaN, 24), values[25:end])), (2015, 1))
    end

    @testset "Kartverket sea level adapter" begin
        station = Station(name = "Oscarsborg", longitude = 10.604861, latitude = 59.678073)
        config = KartverketSeaLevel(
            data_root = mktempdir(),
            stations = [station],
            start_date = DateTime(2015, 1, 1),
            stop_date = DateTime(2015, 2, 1),
        )

        @test observation_stations(config) == [station]
        @test startswith(observations_directory(config), config.data_root)

        # The response shape, parsed the way the adapter parses it.
        xml = """
        <tide><locationdata><data type="observation" unit="cm">
        <waterlevel value="95.6" time="2015-01-01T00:00:00+00:00" flag="obs"/>
        <waterlevel value="-3.2" time="2015-01-01T00:10:00+00:00" flag="obs"/>
        </data></locationdata></tide>
        """
        parsed = FjordSim.Observations.parse_kartverket(xml)
        @test length(parsed) == 2
        @test parsed[1] == (DateTime(2015, 1, 1), 95.6)
        @test parsed[2] == (DateTime(2015, 1, 1, 0, 10), -3.2)
        # An error page, or anything else without waterlevel elements, is an empty month rather
        # than an exception.
        @test isempty(FjordSim.Observations.parse_kartverket("<html>503</html>"))

        # Reading a cached month: centimetres become metres, and only `eta` is served.
        mkpath(observations_directory(config))
        write(FjordSim.Observations.kartverket_cache_path(config, station, 2015, 1), xml)
        window = (DateTime(2015, 1, 1), DateTime(2015, 2, 1))

        series = observation_series(config, station, "eta"; window)
        @test series isa ObservationSeries
        @test series.variable == "eta"
        @test series.units == "m"
        @test series.depths == [0.0]
        @test size(series.values) == (2, 1)
        @test series.values[1, 1] ≈ 0.956
        @test issorted(series.times)
        @test isnothing(observation_series(config, station, "T"; window))
        # A window the cache does not cover yields nothing rather than an empty series.
        @test isnothing(
            observation_series(config, station, "eta";
                               window = (DateTime(2016, 1, 1), DateTime(2016, 2, 1))),
        )

        @test FjordSim.Observations.months_in(DateTime(2014, 11, 5), DateTime(2015, 2, 3)) ==
              [(2014, 11), (2014, 12), (2015, 1), (2015, 2)]
    end

    @testset "CsvObservations" begin
        directory = mktempdir()
        stations = [
            Station(name = "Km1", longitude = 10.627372, latitude = 59.582064),
            Station(name = "TØ-1", longitude = 10.3550, latitude = 59.2030),
        ]
        config = CsvObservations(
            data_root = directory,
            variables = ["T", "S"],
            stations = stations,
            units = Dict("T" => "degC"),
            source = "test programme",
        )

        @test observation_stations(config) == stations
        path = FjordSim.Observations.csv_observation_path(config, stations[2], "T")
        # The station tag, not the raw name, so a filename stays ASCII and unambiguous.
        @test basename(path) == "TO_1_T.csv"

        window = (DateTime(2015, 1, 1), DateTime(2015, 12, 31))

        # Absent files and unclaimed variables are both a quiet `nothing`, because a sweep asks
        # every source for every pair and most are empty.
        @test isnothing(observation_series(config, stations[1], "T"; window))
        @test isnothing(observation_series(config, stations[1], "u"; window))

        # A profile: two casts, three depths each.
        mkpath(observations_directory(config))
        write(
            FjordSim.Observations.csv_observation_path(config, stations[1], "T"),
            """
            time,depth,value
            2015-06-01T12:00:00,0,15.0
            2015-06-01T12:00:00,10,11.0
            2015-06-01T12:00:00,50,7.0
            2015-08-01T12:00:00,0,19.0
            2015-08-01T12:00:00,10,14.0
            2015-08-01T12:00:00,50,7.5
            """,
        )

        series = observation_series(config, stations[1], "T"; window)
        @test series isa ObservationSeries
        @test series.station == "Km1"
        @test series.units == "degC"
        @test series.source == "test programme"
        @test series.times == [DateTime(2015, 6, 1, 12), DateTime(2015, 8, 1, 12)]
        @test series.depths == [0.0, 10.0, 50.0]
        @test series.values[1, :] ≈ [15.0, 11.0, 7.0]
        @test series.values[2, :] ≈ [19.0, 14.0, 7.5]

        # The window clips, and a window outside the record yields nothing at all.
        clipped = observation_series(
            config, stations[1], "T";
            window = (DateTime(2015, 7, 1), DateTime(2015, 12, 31)),
        )
        @test length(clipped.times) == 1
        @test isnothing(
            observation_series(config, stations[1], "T";
                               window = (DateTime(2016, 1, 1), DateTime(2016, 2, 1))),
        )

        # A point series: no depth column at all.
        write(
            FjordSim.Observations.csv_observation_path(config, stations[2], "T"),
            "time,value\n2015-06-01T12:00:00,15.0\n2015-06-01T13:00:00,15.5\n",
        )
        point = observation_series(config, stations[2], "T"; window)
        @test point.depths == [0.0]
        @test size(point.values) == (2, 1)
        @test point.values[:, 1] ≈ [15.0, 15.5]

        # A value that will not parse is a gap, not a dropped row: the sample was taken and the
        # instrument had nothing to say, and dropping it would shorten the record silently.
        write(
            FjordSim.Observations.csv_observation_path(config, stations[2], "S"),
            "time,value\n2015-06-01T12:00:00,33.0\n2015-06-01T13:00:00,\n2015-06-01T14:00:00,33.4\n",
        )
        gappy = observation_series(config, stations[2], "S"; window)
        @test length(gappy.times) == 3
        @test isnan(gappy.values[2, 1])

        # A header without the required columns is a stated error, not a silent empty read.
        bad = joinpath(observations_directory(config), "bad.csv")
        write(bad, "when,what\n2015-01-01,1.0\n")
        @test_throws ArgumentError FjordSim.Observations.read_observation_csv(bad, ',', nothing)

        # Alternative delimiters and time formats, which is what a Norwegian Excel export gives.
        semicolon = CsvObservations(
            data_root = directory, variables = ["T"], stations = stations[1:1],
            delimiter = ';', time_format = DateFormat("dd.mm.yyyy HH:MM"),
        )
        write(
            FjordSim.Observations.csv_observation_path(semicolon, stations[1], "T"),
            "time;value\n01.06.2015 12:00;15.0\n",
        )
        converted = observation_series(semicolon, stations[1], "T"; window)
        @test converted.times == [DateTime(2015, 6, 1, 12)]
        @test converted.values[1, 1] ≈ 15.0
    end

    @testset "a setup's own observation sources" begin
        mktempdir() do tmp
            station = Station(name = "Km1", longitude = 10.627372, latitude = 59.582064)
            source = CsvObservations(data_root = tmp, variables = ["T"], stations = [station])
            mkpath(dirname(FjordSim.Observations.csv_observation_path(source, station, "T")))
            write(
                FjordSim.Observations.csv_observation_path(source, station, "T"),
                "time,depth,value\n2020-01-01T12:00:00,1.0,5.0\n",
            )
            writer = StationWriter(
                name = :hydrography,
                output_file = "stations_hydrography.nc",
                variables = (:T,),
                stations = [station],
                interval = 3600.0,
                overwrite_existing = true,
                search_radius = 10,
            )
            bare = (; grid_config = test_grid_config(), bathymetry_config = test_bathymetry_config(data_root = tmp))
            @test FjordSim.Configs.observation_configs(FjordConfig(; bare...)) === ()

            # `validate_simulation` reads the setup's own sources: the cast is found, and with no
            # station output yet it is a blank row rather than an error.
            config = FjordConfig(;
                bare...,
                run_config = test_run_config(results_root = tmp, writers = (writer,)),
                observation_configs = (source,),
            )
            @test FjordSim.Configs.observation_configs(config) === (source,)
            @test_logs (:info, "  no model output for Km1 T") match_mode = :any validate_simulation(config)
        end
    end

    @testset "download_observations" begin
        recording = RecordingObservations(Any[])
        config = FjordConfig(;
            grid_config = test_grid_config(longitude = (10.0, 12.0), latitude = (59.0, 62.0)),
            bathymetry_config = test_bathymetry_config(),
            observation_configs = (FailingObservations(), recording),
        )
        # A source that fails is warned about, and the next one is still fetched, over the grid's box.
        @test_logs (:warn, r"Could not fetch FailingObservations") match_mode = :any download_observations(config)
        @test only(recording.boxes) == ((10.0, 12.0), (59.0, 62.0))
        # A source read from files downloaded some other way has nothing to fetch.
        files = CsvObservations(data_root = mktempdir(), variables = ["T"])
        @test isnothing(FjordSim.Observations.fetch_observations(nothing, files))
    end

    @testset "stations.csv" begin
        directory = mktempdir()
        path = joinpath(directory, "stations.csv")
        stations = [
            Station(name = "Ep1", longitude = 10.723783, latitude = 59.786301),
            Station(name = "Tisler-1", longitude = 10.975667, latitude = 58.992333),
        ]
        FjordSim.Observations.write_stations(path, stations, ["01.01-81452 Indre Oslofjord, Bunnefjorden", "a \"b\""])
        @test FjordSim.Observations.read_stations(path) == stations
        # An export's own layout is read by its header: a code column, a quoted name, extra columns.
        write(path, "station_code,station_name,longitude,latitude,project\nOF-4,\"Bastøy, VT2\",10.590569,59.35867,1\n")
        @test FjordSim.Observations.read_stations(path) ==
              [Station(name = "OF-4", longitude = 10.590569, latitude = 59.35867)]
        @test isempty(FjordSim.Observations.read_stations(joinpath(directory, "absent.csv")))
        # Without a station list, a CSV source reads its directory's.
        source = CsvObservations(data_root = directory, output_directory = "", variables = ["T"])
        @test observation_stations(source) == FjordSim.Observations.read_stations(path)
    end

    @testset "Vannmiljø" begin
        location(id, name, code, longitude, latitude) = Dict{String,Any}(
            "WaterLocationID" => id, "WaterLocationCode" => "01.01-$id", "Name" => name,
            "Betegnelse" => code, "CoordX_dg" => longitude, "CoordY_dg" => latitude,
        )
        registration(id, parameter, time, upper, lower, value; contractor = "NIVA",
                     method = "Marint vann: Målesonde in situ", operator = "=") = Dict{String,Any}(
            "WaterLocationID" => id, "ParameterID" => parameter, "SamplingTime" => time,
            "UpperDepth" => upper, "LowerDepth" => lower, "RegValue" => value,
            "Contractor" => contractor, "SamplingMethodName" => method, "ValueOperator" => operator,
        )
        locations = [
            location(1, "Indre Oslofjord, Bunnefjorden", "Ep 1", 10.72, 59.78),
            location(2, "Tisler", "1", 10.97, 58.99),
            location(3, "Krokstadfjorden", nothing, 10.73, 59.29),
            location(4, "Outside", "X-1", 5.0, 59.5),
            # A FerryBox point with the same code, nearer a station than the casts' location.
            location(5, "Oslo-Kiel 1", "Ep 1", 10.721, 59.781),
        ]
        registrations = [
            registration(1, "SALIN", "2025-02-11T14:00:00", 70.0, 71.0, 34.7),
            registration(1, "SALIN", "2025-02-11T14:00:00", 70.0, 71.0, 34.7),
            registration(1, "SALIN", "2025-02-11T14:00:00", 0.0, 1.0, 20.0),
            registration(1, "SALIN", "2025-02-11T15:00:00", 80.0, 81.0, 34.9),
            registration(1, "TEMP", "2025-02-11T14:00:00", 0.0, 1.0, 3.5),
            registration(1, "SALIN", "2025-02-11T14:00:00", 2.0, 3.0, 0.5; operator = "<"),
            registration(1, "SALIN", "2030-01-01T00:00:00", 0.0, 1.0, 30.0),
            registration(2, "TEMP", "2025-03-04T00:00:00", 5.0, 5.0, 2.7; contractor = "Havforskningsinstituttet"),
            registration(2, "TEMP", "2025-03-04T00:00:00", 10.0, 10.0, 2.8; contractor = "Havforskningsinstituttet"),
            registration(3, "TEMP", "2025-03-04T00:00:00", 1.0, 2.0, 4.0; contractor = nothing),
            registration(4, "TEMP", "2025-03-04T00:00:00", 1.0, 2.0, 4.0),
            registration(5, "SALIN", "2025-02-11T07:00:00", 4.0, 4.0, 25.0;
                         method = "FerryBox sensormålinger (Petersen et al. 2003)"),
        ]
        box = ((10.0, 12.0), (58.5, 60.0))
        window = (DateTime(2025, 1, 1), DateTime(2026, 1, 1))
        source(; kwargs...) = VannmiljoObservations(;
            data_root = mktempdir(), start_date = window[1], stop_date = window[2], kwargs...,
        )
        write_observations = FjordSim.Observations.write_vannmiljo_observations

        # Every location found, named by its code, else its name, and both for a bare number.
        found = source()
        write_observations(found, registrations, locations, box...)
        @test [s.name for s in observation_stations(found)] == ["Ep 1", "Krokstadfjorden", "Tisler-1"]
        # Each sampled interval's middle, each value once, no value below a detection limit, nothing
        # outside the period, and a cast registered across an hour one cast.
        salinity = observation_series(found, observation_stations(found)[1], "S"; window)
        @test salinity.times == [DateTime(2025, 2, 11, 14)]
        @test salinity.depths == [0.5, 70.5, 80.5]
        @test salinity.values[1, :] ≈ [20.0, 34.7, 34.9]
        @test salinity.units == "psu"
        @test observation_series(found, observation_stations(found)[3], "T"; window).depths == [5.0, 10.0]

        # A code two locations share is made unique.
        every = source(sampling_methods = String[])
        write_observations(every, registrations, locations, box...)
        @test [s.name for s in observation_stations(every)] ==
              ["Ep 1-1", "Ep 1-5", "Krokstadfjorden", "Tisler-1"]

        # With a station list, each station takes the nearest location holding data the source
        # keeps, within `match_distance`, under the station's own name and position: the casts'
        # location 110 m away rather than the FerryBox point 12 m away, and nothing for a station
        # whose only location nearby is another contractor's.
        stations = [
            Station(name = "Ep1", longitude = 10.7209, latitude = 59.7809),
            Station(name = "Tisler-1", longitude = 10.97, latitude = 58.99),
        ]
        niva = source(contractors = ["NIVA"], stations = stations)
        write_observations(niva, registrations, locations, box...)
        @test observation_series(niva, stations[1], "S"; window).values[1, :] ≈ [20.0, 34.7, 34.9]
        @test isnothing(observation_series(niva, stations[2], "T"; window))
        @test FjordSim.Observations.read_stations(joinpath(observations_directory(niva), "stations.csv")) ==
              stations[1:1]
        far = source(contractors = ["NIVA"], stations = stations, match_distance = 50.0)
        write_observations(far, registrations, locations, box...)
        @test isnothing(observation_series(far, stations[1], "S"; window))

        @test FjordSim.Observations.calendar_years(DateTime(2024, 10, 1), DateTime(2026, 3, 5)) == [
            (Date(2024, 10, 1), Date(2024, 12, 31)),
            (Date(2025, 1, 1), Date(2025, 12, 31)),
            (Date(2026, 1, 1), Date(2026, 3, 5)),
        ]
        @test_throws ArgumentError FjordSim.Observations.vannmiljo_parameter("u")
        withenv("VANNMILJO_API_KEY" => nothing) do
            @test_throws ErrorException FjordSim.Observations.vannmiljo_api_key()
        end
        # Vannmiljø places Ep1, at 10.723783°E 59.786301°N, at 260056 m E 6635355 m N in UTM 33.
        utm = FjordSim.Observations.utm33_box((10.72, 10.73), (59.78, 59.79))
        @test utm["xmin"] <= 260056 <= utm["xmax"] && utm["ymin"] <= 6635355 <= utm["ymax"]
        @test utm["xmax"] - utm["xmin"] < 1000 && utm["ymax"] - utm["ymin"] < 1500
    end

    @testset "profile interpolation" begin
        interpolate = FjordSim.Observations.interpolate_to_depths
        # Linear between samples...
        @test interpolate([0.0, 10.0], [4.0, 6.0], [0.0, 5.0, 10.0]) ≈ [4.0, 5.0, 6.0]
        # ...and never beyond them: a shallow cast cannot invent deep water.
        result = interpolate([0.0, 10.0], [4.0, 6.0], [-1.0, 20.0])
        @test all(isnan, result)
        # Unsorted input and missing samples are handled rather than assumed away.
        @test interpolate([10.0, 0.0], [6.0, 4.0], [5.0]) ≈ [5.0]
        @test all(isnan, interpolate([0.0, 10.0], [4.0, NaN], [5.0]))
    end

    @testset "snapshot files and records" begin
        directory = mktempdir()
        for file in (
            "snap_20260101T000000_part2.nc", "snap_20260101T000000_part10.nc",
            "snap_20260101T000000_part1.nc", "snap_20260102T000000_part1.nc",
            "snap_20260101T000000_loop02_part1.nc", "snap_surface_20260101T000000_part1.nc",
        )
            touch(joinpath(directory, file))
        end
        # Written order: run tag, then loop, then part, numerically.
        @test basename.(FjordSim.Validation.snapshot_files(directory, "snap")) == [
            "snap_20260101T000000_part1.nc", "snap_20260101T000000_part2.nc",
            "snap_20260101T000000_part10.nc", "snap_20260101T000000_loop02_part1.nc",
            "snap_20260102T000000_part1.nc",
        ]
        @test isempty(FjordSim.Validation.snapshot_files(joinpath(directory, "missing"), "snap"))

        # A resumed run's file holds the run's record of every time from its own first one on.
        start = DateTime(2020, 1, 1)
        paths = [joinpath(directory, "records_$n.nc") for n in 1:2]
        for (path, seconds) in zip(paths, ([0.0, 86400.0, 172800.0], [86400.0, 172800.0]))
            NCDataset(path, "c"; attrib = Dict("start_date" => string(start))) do ds
                defVar(ds, "time", seconds, ("time",))
            end
        end
        records = FjordSim.Validation.snapshot_records(paths)
        @test [record[1:2] for record in records] == [(1, 1), (2, 1), (2, 2)]
        @test last.(records) == [start, start + Day(1), start + Day(2)]
    end

    @testset "snapshot_column" begin
        water_depth = fill(20.0, 5, 5)
        water_depth[3, 3] = 10.0
        wet = trues(5, 5, 2)
        wet[3, 3, 1] = false
        wet[1, 1, :] .= false
        grid = (;
            longitudes = collect(10.1:0.2:10.9), latitudes = collect(59.1:0.2:59.9),
            longitude_bounds = (10.0, 11.0), latitude_bounds = (59.0, 60.0), water_depth, wet,
        )
        column = FjordSim.Validation.snapshot_column
        station = Station(name = "basin", longitude = 10.5, latitude = 59.5)
        # A cast deeper than the station's own column moves one cell to water that reaches it...
        i, j, offset = column(grid, station, 18.0, 3)
        @test offset ≈ 1
        @test water_depth[i, j] == 20
        # ...but not for a shortfall smaller than what a cell's distance costs,
        @test column(grid, station, 12.0, 3)[1:2] == (3, 3)
        # and a surface record takes the nearest wet column.
        @test column(grid, station, 0.0, 3)[1:2] == (3, 3)
        @test column(grid, Station(name = "corner", longitude = 10.1, latitude = 59.1), 0.0, 3)[3] ≈ 1
        @test isnothing(column(grid, Station(name = "corner", longitude = 10.1, latitude = 59.1), 0.0, 0))
        @test isnothing(column(grid, Station(name = "outside", longitude = 12.0, latitude = 59.5), 0.0, 3))
    end

    @testset "sample pairs" begin
        profile_at = FjordSim.Validation.profile_at
        # Linear between level centres, the top cell's value above its centre, nothing below the deepest.
        @test isequal(profile_at([1.0, 3.0], [10.0, 30.0], [0.5, 2.0, 4.0]), [10.0, 20.0, NaN])

        time = DateTime(2020, 1, 1, 12)
        observed = ObservationSeries("A", "T", [time, time + Day(5)], [0.5, 2.0, 9.0],
                                     [1.0 2.0 3.0; 4.0 5.0 6.0], "°C", "test")
        modelled = FjordSim.Validation.ModelSeries("A", "T", [time + Minute(30)], [1.0, 3.0],
                                                   [10.0 30.0], Dict{String,Any}())
        samples = FjordSim.Validation.sample_pairs(observed, modelled)
        # The second cast has no model record within the hour; 9 m is below the model's column.
        @test [(s.depth, s.observed, s.modelled) for s in samples] == [(0.5, 1.0, 10.0), (2.0, 2.0, 20.0)]
        @test length(FjordSim.Validation.sample_pairs(observed, modelled; tolerance = Day(6))) == 4
        # A one-level series, the free surface, is not a profile to pool.
        surface = FjordSim.Validation.ModelSeries("A", "eta", [time], [0.0], fill(0.1, 1, 1), Dict{String,Any}())
        @test isempty(FjordSim.Validation.sample_pairs(observed, surface))

        @test FjordSim.Validation.band_label(0.0, 5.0) == "0-5 m"
        @test FjordSim.Validation.band_label(50.0, Inf) == ">50 m"
    end

    @testset "validate_simulation scores and summarises the snapshots" begin
        directory = mktempdir()
        bottom_height = fill(-20.0, 4, 4)
        bottom_height[2, 2] = -10.0                        # the station's own column is too shallow
        (; grid) = immersed_test_grid(
            joinpath(directory, "bathymetry.nc"); size = (4, 4, 2), halo = (3, 3, 3), bottom_height,
        )
        writer = SnapshotWriter(
            name = :ocean, output_file = "snapshots_ocean.nc", variables = (:T, :S),
            interval = 1.0, split_times = Float64[], overwrite_existing = true,
        )
        run = test_run_config(results_root = directory, writers = (writer,))
        model = HydrostaticFreeSurfaceModel(grid; tracers = (:T, :S), buoyancy = nothing)
        set!(model, T = (λ, φ, z) -> λ + φ + z, S = 30.0)
        ocean = Simulation(model; Δt = 1.0, stop_iteration = 2, verbose = false)
        attach_writer!((; model = (; ocean)), writer, run, 1)
        run!(ocean)
        close(ocean.output_writers[:ocean])

        # A cast to 15 m at a station whose own column is 10 m deep.
        station = Station(name = "Basin", longitude = 10.375, latitude = 59.375)
        source = CsvObservations(data_root = directory, variables = ["T"], stations = [station])
        mkpath(observations_directory(source))
        cast_time = run.start_date + Second(2)
        write(
            FjordSim.Observations.csv_observation_path(source, station, "T"),
            "time,depth,value\n$(cast_time),5.0,60.0\n$(cast_time),15.0,50.0\n",
        )
        validation = ValidationConfig(
            spin_up = Day(0), depth_bands = [(0, 10), (10, Inf)], station_groups = ["Basins" => ["Basin"]],
            search_radius = 4, plausible_ranges = Dict("T" => (0.0, 60.0)), stratification = ("T", 5.0, 15.0),
        )
        config = FjordConfig(;
            grid_config = test_grid_config(), bathymetry_config = test_bathymetry_config(data_root = directory),
            run_config = run, observation_configs = (source,), validation_config = validation,
        )
        validate_simulation(config)
        output = joinpath(directory, "validation", "data")
        table(name) = [split(line, ",") for line in readlines(joinpath(output, name))[2:end]]

        # Placed one cell off its own column, where the water reaches the cast.
        placed = only(table("snapshot_columns.csv"))
        i, j = parse(Int, placed[5]), parse(Int, placed[6])
        @test (i, j) != (2, 2)
        @test parse(Float64, placed[9]) ≈ 20
        @test parse(Float64, placed[10]) ≈ 1

        # The model at the cast's own depths, from that column of the last record.
        λ, φ = λnodes(grid, Center())[i], φnodes(grid, Center())[j]
        samples = table("samples.csv")
        @test [parse(Float64, s[4]) for s in samples] == [5.0, 15.0]
        modelled = [parse(Float64, s[6]) for s in samples]
        @test modelled ≈ [λ + φ - 5, λ + φ - 15] atol = 1e-3
        bias = sum(modelled .- [60.0, 50.0]) / 2
        bands = Dict(row[1:3] => row for row in table("skill_bands.csv"))
        @test parse(Float64, bands[["all", "T", "all"]][7]) ≈ bias atol = 1e-3
        @test parse(Float64, bands[["Basins", "T", "all"]][7]) ≈ bias atol = 1e-3
        @test !haskey(bands, ["all", "T", "0-10 m"])    # one sample is no score
        @test parse.(Float64, only(table("stratification.csv"))[3:4]) ≈ [-10.0, -10.0] atol = 1e-3

        # One row per record and variable, over the wet cells only.
        extremes = table("domain_extremes.csv")
        @test length(extremes) == 2 * 3
        temperature = last(filter(row -> row[2] == "T", extremes))
        wet = trues(4, 4, 2)
        wet[2, 2, 1] = false
        T = interior(model.tracers.T)[wet]
        @test parse(Float64, temperature[4]) ≈ minimum(T) atol = 1e-3
        @test parse(Float64, temperature[8]) ≈ maximum(T) atol = 1e-3
        @test parse(Int, temperature[12]) == 0
        @test parse(Int, temperature[13]) == count(>(60), T)
    end
end

@testset "Station output" begin
    # The station writers and their reader, offline: everything here is pure function or a file
    # written and read back in a temporary directory.

    @testset "station_tag" begin
        tag(name) = FjordSim.Observations.station_tag(
            Station(name = name, longitude = 10.0, latitude = 59.0),
        )

        @test tag("Km1") == "Km1"
        @test tag("OF-1") == "OF_1"
        # The Norwegian letters are transliterated before anything is stripped, so two stations
        # that differ only by one stay distinguishable.
        @test tag("TØ-1") == "TO_1"
        @test tag("Ø-1") == "O_1"
        @test tag("TØ-1") != tag("Ø-1")
        @test tag("Åsgårdstrand") == "Asgardstrand"
        @test tag("Sjøstrand") == "Sjostrand"
        @test_throws ArgumentError tag("---")
    end

    @testset "writer construction and keys" begin
        stations = [
            Station(name = "Km1", longitude = 10.627372, latitude = 59.582064),
            Station(name = "TØ-1", longitude = 10.3550, latitude = 59.2030),
        ]
        writer = StationWriter(
            name = :moorings,
            output_file = "stations_moorings.nc",
            variables = (:u, :v),
            stations = stations,
            interval = 3600.0,
            overwrite_existing = true,
            search_radius = 10,
        )

        @test writer.variables == (:u, :v)
        # One `output_writers` key per station, so `validate_writers` still sees a collision.
        @test FjordSim.Simulations.writer_keys(writer) == (:moorings_Km1, :moorings_TO_1)
        @test FjordSim.Simulations.output_path_trait(writer) isa FjordSim.Simulations.NamesOutputFile
        @test !FjordSim.Simulations.checkpoints(writer)

        field_writer = FieldStationWriter(
            name = :tidegauge,
            output_file = "stations_tidegauge.jld2",
            variables = (:η,),
            stations = stations[1:1],
            interval = 600.0,
            overwrite_existing = true,
            search_radius = 10,
        )
        @test FjordSim.Simulations.writer_keys(field_writer) == (:tidegauge_Km1,)

        # Two stations whose names reduce to one tag would write to one file, so they are rejected
        # at construction rather than silently losing one.
        @test_throws ArgumentError StationWriter(
            name = :x, output_file = "x.nc", variables = (:T,),
            stations = [Station(name = "A-1", longitude = 1.0, latitude = 1.0),
                        Station(name = "A 1", longitude = 2.0, latitude = 2.0)],
            interval = 3600.0, overwrite_existing = true, search_radius = 10,
        )
        @test_throws ArgumentError StationWriter(
            name = :x, output_file = "x.nc", variables = (:T,), stations = Station[],
            interval = 3600.0, overwrite_existing = true, search_radius = 10,
        )
        @test_throws ArgumentError StationWriter(
            name = :x, output_file = "x.nc", variables = (), stations = stations,
            interval = 3600.0, overwrite_existing = true, search_radius = 10,
        )
        @test_throws ArgumentError StationWriter(
            name = :x, output_file = "x.nc", variables = (:T,), stations = stations,
            interval = 0.0, overwrite_existing = true, search_radius = 10,
        )
        @test_throws ArgumentError StationWriter(
            name = :x, output_file = "x.nc", variables = (:T,), stations = stations,
            interval = 3600.0, overwrite_existing = true, search_radius = -1,
        )
    end

    @testset "nearest_water_cell" begin
        nearest = FjordSim.Simulations.nearest_water_cell
        mask = [true false false; false true false; false false false]

        @test nearest(mask, 1, 1, 2) == (1, 1, 0.0)        # already wet: no search, no offset
        @test nearest(mask, 1, 2, 2)[1:2] == (1, 1)
        @test nearest(mask, 3, 3, 2)[1:2] == (2, 2)
        @test isnothing(nearest(mask, 3, 3, 0))            # no search allowed
        # A diagonal neighbour is at distance sqrt(2), which the `ring ± 1/2` band puts inside
        # ring 1 — the same convention `nearest_coastal_cell` searches by.
        @test nearest(mask, 3, 3, 1)[1:2] == (2, 2)
        @test nearest(mask, 3, 3, 1)[3] ≈ sqrt(2)
        @test isnothing(nearest(falses(3, 3), 2, 2, 3))    # no water anywhere
        # Out of bounds is not water, and is not an error either.
        @test isnothing(nearest(mask, 99, 99, 1))
    end

    @testset "station paths and discovery" begin
        directory = mktempdir()
        writer = StationWriter(
            name = :moorings,
            output_file = "stations_moorings.nc",
            variables = (:u, :v),
            stations = [Station(name = "Km1", longitude = 10.6, latitude = 59.6),
                        Station(name = "TØ-1", longitude = 10.4, latitude = 59.2)],
            interval = 3600.0,
            overwrite_existing = true,
            search_radius = 10,
        )
        simulation = test_run_config(results_root = directory, writers = (writer,))

        path = FjordSim.Simulations.station_output_path(
            writer, simulation, 1, first(writer.stations),
        )
        @test endswith(path, ".nc")
        @test startswith(path, directory)
        # The station tag goes after the run tag, which is what `station_files` reads back.
        @test occursin(FjordSim.Observations.station_tag(first(writer.stations)), basename(path))

        stem = first(splitext(writer.output_file))
        for tag in ("Km1", "TO_1")
            touch(joinpath(directory, "$(stem)_20260915T120000_$(tag).nc"))
        end
        touch(joinpath(directory, "$(stem)_20260915T120000_loop02_Km1.nc"))
        touch(joinpath(directory, "unrelated.nc"))

        touch(joinpath(directory, "$(stem)_20260914T120000_Km1.nc"))

        found = station_files(directory, stem)
        @test length(found) == 4
        @test Set(first.(found)) == Set(["Km1", "TO_1"])
        # Written order: run tag, then loop.
        @test basename.(last.(filter(pair -> first(pair) == "Km1", found))) == [
            "$(stem)_20260914T120000_Km1.nc", "$(stem)_20260915T120000_Km1.nc",
            "$(stem)_20260915T120000_loop02_Km1.nc",
        ]
        @test isempty(station_files(directory, "no_such_writer"))
        @test isempty(station_files(joinpath(directory, "missing"), stem))
    end

    @testset "model_series reads the free surface for eta" begin
        directory = mktempdir()
        gauge = Station(name = "Km1", longitude = 10.6, latitude = 59.6)
        writer = FieldStationWriter(
            name = :tidegauge,
            output_file = "stations_tidegauge.jld2",
            variables = (:η,),
            stations = [gauge],
            interval = 600.0,
            overwrite_existing = true,
            search_radius = 10,
        )
        simulation = test_run_config(results_root = directory, writers = (writer,))
        # Oceananigans' JLD2 layout: one record per iteration under `timeseries/<field>`, beside a
        # `serialized` group that is not one.
        path = joinpath(directory, "stations_tidegauge_20260915T120000_Km1.jld2")
        JLD2.jldopen(path, "w") do file
            file["timeseries/η/serialized/location"] = (Center, Center, Nothing)
            for (iteration, seconds, η) in ((0, 0.0, 0.1), (60, 600.0, -0.2))
                file["timeseries/t/$iteration"] = seconds
                file["timeseries/η/$iteration"] = fill(η, 1, 1, 1)
            end
        end

        # Observation sources name the free surface "eta"; the writer records the field `η`.
        series = FjordSim.Validation.model_series(simulation, writer, gauge, "eta")
        @test !isnothing(series)
        @test series.values[:, 1] ≈ [0.1, -0.2]
        @test series.times[2] - series.times[1] == Minute(10)
        @test isnothing(FjordSim.Validation.model_series(simulation, writer, gauge, "T"))

        # A resumed run writes under a later run tag from its checkpoint on, which replaces the
        # first launch's records from there.
        JLD2.jldopen(joinpath(directory, "stations_tidegauge_20260916T080000_Km1.jld2"), "w") do file
            file["timeseries/η/serialized/location"] = (Center, Center, Nothing)
            for (iteration, seconds, η) in ((60, 600.0, 0.5), (120, 1200.0, 0.3))
                file["timeseries/t/$iteration"] = seconds
                file["timeseries/η/$iteration"] = fill(η, 1, 1, 1)
            end
        end
        joined = FjordSim.Validation.model_series(simulation, writer, gauge, "eta")
        @test joined.values[:, 1] ≈ [0.1, 0.5, 0.3]
        @test joined.times[3] - joined.times[1] == Minute(20)
    end

    @testset "read_station_netcdf masks the immersed cells" begin
        # Oceananigans' layout for one column: the immersed cells below the seabed hold 0 and are
        # marked in the grid's mask for the variable's location.
        path = joinpath(mktempdir(), "stations_hydrography_20260915T120000_A.nc")
        NCDataset(path, "c") do ds
            ds.attrib["start_date"] = "2026-09-15T12:00:00"
            defDim(ds, "λ_caa", 1)
            defDim(ds, "φ_aca", 1)
            defDim(ds, "z_aac", 3)
            defDim(ds, "time", 2)
            defVar(ds, "time", [0.0, 3600.0], ("time",))
            defVar(ds, "z_aac", [-25.0, -15.0, -5.0], ("z_aac",))
            defVar(ds, "inactive_nodes_ccc", reshape(Float32[1, 0, 0], 1, 1, 3), ("λ_caa", "φ_aca", "z_aac"))
            S = zeros(Float32, 1, 1, 3, 2)
            S[1, 1, 2:3, :] .= 30
            defVar(ds, "S", S, ("λ_caa", "φ_aca", "z_aac", "time"))
        end

        series = FjordSim.Validation.read_station_netcdf(path, "S")
        @test series.depths == [5.0, 15.0, 25.0]
        @test all(series.values[:, 1:2] .== 30)
        @test all(isnan, series.values[:, 3])
    end

    @testset "station_cells" begin
        bottom_height = fill(-20.0, 4, 4)
        bottom_height[1, 1] = 1.0                          # one land column in the corner
        bottom_height[4, 4] = -15.0                        # a partial bottom cell, 10 m levels
        fixture = immersed_test_grid(
            joinpath(mktempdir(), "bathymetry.nc"); size = (4, 4, 2), bottom_height,
        )
        writer = StationWriter(
            name = :moorings,
            output_file = "stations_moorings.nc",
            variables = (:T,),
            stations = [Station(name = "land", longitude = 10.125, latitude = 59.125),
                        Station(name = "outside", longitude = 12.0, latitude = 59.5),
                        Station(name = "partial", longitude = 10.875, latitude = 59.875)],
            interval = 3600.0,
            overwrite_existing = true,
            search_radius = 10,
        )
        placed = @test_logs (:warn,) match_mode = :any FjordSim.Simulations.station_cells(
            writer, fixture.grid,
        )
        @test length(placed) == 2                          # the station outside the box is dropped
        land, partial = placed
        @test (land.i, land.j) != (1, 1)                   # snapped off the land column
        @test land.offset ≈ 1
        @test land.water_depth ≈ 20
        @test land.level_depth ≈ 20
        # Over a partial cell the water depth is `-h`, while the deepest wet level's bottom face is
        # still the full-cell one.
        @test (partial.i, partial.j) == (4, 4)
        @test partial.water_depth ≈ 15
        @test partial.level_depth ≈ 20
    end

    @testset "SectionWriter writes every station to one file" begin
        directory = mktempdir()
        bottom_height = fill(-20.0, 4, 4)
        bottom_height[1, 1] = 1.0                          # a land column a station snaps off
        (; grid) = immersed_test_grid(
            joinpath(directory, "bathymetry.nc"); size = (4, 4, 2), halo = (3, 3, 3), bottom_height,
        )
        writer = SectionWriter(
            name = :section,
            output_file = "section.nc",
            variables = (:T, :u),
            stations = [Station(name = "land", longitude = 10.125, latitude = 59.125),
                        Station(name = "middle", longitude = 10.625, latitude = 59.375),
                        Station(name = "outside", longitude = 12.0, latitude = 59.5)],
            interval = 1.0,
            overwrite_existing = true,
            search_radius = 10,
        )
        @test FjordSim.Simulations.writer_keys(writer) == (:section,)
        @test FjordSim.Simulations.output_path_trait(writer) isa FjordSim.Simulations.NamesOutputFile

        model = HydrostaticFreeSurfaceModel(grid; tracers = (:T, :S), buoyancy = nothing)
        set!(model, T = (λ, φ, z) -> λ + φ + z, u = (λ, φ, z) -> φ)
        ocean = Simulation(model; Δt = 1.0, stop_iteration = 2, verbose = false)
        config = test_run_config(results_root = directory, writers = (writer,))
        # `attach_writer!` reaches the ocean through the coupled simulation's `model.ocean`.
        @test_logs (:warn,) match_mode = :any attach_writer!((; model = (; ocean)), writer, config, 1)
        @test FjordSim.Simulations.prognostic_state(ocean.output_writers[:section]) isa
              NamedTuple{(:schedule,)}
        run!(ocean)

        u_centred = compute!(Field(FjordSim.Simulations.centred_horizontally(model.velocities.u)))
        NCDataset(FjordSim.Simulations.loop_output_path(writer, config, 1)) do ds
            @test ds.attrib["start_date"] == string(config.start_date)
            @test ds["station_name"][:] == ["land", "middle"]  # the one outside the box is dropped
            @test ds["time"][:] == [0.0, 1.0, 2.0]             # the initial record and one per step
            @test size(ds["T"]) == (2, 2, 3)
            for (n, (i, j)) in enumerate(zip(ds["i"][:], ds["j"][:]))
                @test ds["T"][n, :, end] ≈ interior(model.tracers.T, i, j, :)
                @test ds["u"][n, :, end] ≈ interior(u_centred, i, j, :)
            end
            @test (ds["i"][1], ds["j"][1]) != (1, 1)
        end
    end

    @testset "SurfaceSnapshotWriter writes the top level in parts" begin
        directory = mktempdir()
        (; grid) = immersed_test_grid(
            joinpath(directory, "bathymetry.nc"); size = (4, 4, 3), halo = (3, 3, 3),
        )
        writer = SurfaceSnapshotWriter(
            name = :surface,
            output_file = "surface.jld2",
            variables = (:η, :T, :u),
            depth = 0,
            interval = 1.0,
            split_times = [1.5],
            overwrite_existing = true,
        )
        @test writer.split_times == [1.5]
        @test FjordSim.Simulations.output_path_trait(writer) isa FjordSim.Simulations.NamesOutputFile
        @test_throws ArgumentError SurfaceSnapshotWriter(
            name = :surface, output_file = "s.jld2", variables = (), depth = 0,
            interval = 1.0, split_times = Float64[], overwrite_existing = true,
        )
        @test_throws ArgumentError SurfaceSnapshotWriter(
            name = :surface, output_file = "s.jld2", variables = (:T,), depth = -1,
            interval = 1.0, split_times = Float64[], overwrite_existing = true,
        )

        # The level whose faces enclose the depth; 0 is the top level.
        level_containing = FjordSim.Simulations.level_containing
        faces = Array(Oceananigans.Grids.znodes(grid, Face()))
        @test level_containing(grid, 0) == 3
        @test level_containing(grid, -(faces[2] + faces[3]) / 2) == 2
        @test_throws ArgumentError level_containing(grid, 1 - first(faces))

        model = HydrostaticFreeSurfaceModel(
            grid;
            tracers = (:T, :S),
            buoyancy = nothing,
            free_surface = SplitExplicitFreeSurface(grid, cfl = 0.7),
        )
        set!(model, T = (λ, φ, z) -> λ + φ + z, u = (λ, φ, z) -> z)
        ocean = Simulation(model; Δt = 1.0, stop_iteration = 3, verbose = false)
        config = test_run_config(results_root = directory, writers = (writer,))
        attach_writer!((; model = (; ocean)), writer, config, 1)
        run!(ocean)

        stem = first(splitext(FjordSim.Simulations.loop_output_path(writer, config, 1)))
        part_times(part) = jldopen("$(stem)_part$part.jld2") do file
            sort([file["timeseries/t/$i"] for i in keys(file["timeseries/t"])])
        end
        @test part_times(1) == [0.0, 1.0]
        @test part_times(2) == [2.0, 3.0]
        jldopen("$(stem)_part2.jld2") do file
            @test file["timeseries/T/3"] ≈ interior(model.tracers.T, :, :, 3:3)
            @test file["timeseries/u/3"] ≈ interior(model.velocities.u, :, :, 3:3)
            @test size(file["timeseries/η/3"]) == (4, 4, 1)
        end
    end

    @testset "station outputs are horizontally centred" begin
        bottom_height = fill(-20.0, 4, 4)
        bottom_height[2, :] .= 1.0                         # a land column west of i = 3
        (; grid) = immersed_test_grid(
            joinpath(mktempdir(), "bathymetry.nc"); size = (4, 4, 2), bottom_height,
        )
        centred = FjordSim.Simulations.centred_horizontally

        u = XFaceField(grid)
        v = YFaceField(grid)
        w = ZFaceField(grid)
        T = CenterField(grid)
        η = Field{Center, Center, Nothing}(grid)
        set!(u, (λ, φ, z) -> λ)
        set!(v, (λ, φ, z) -> φ)
        mask_immersed_field!(u)

        @test location(centred(u)) == (Center, Center, Center)
        @test location(centred(v)) == (Center, Center, Center)
        @test location(centred(w)) == (Center, Center, Face)
        @test centred(T) === T
        @test centred(η) === η

        # The column the writer slices out, as `NetCDFWriter` builds it from `indices`.
        column(field, i, j) = interior(compute!(Field(centred(field); indices = (i, j, :))), 1, 1, :)
        λu = λnodes(grid, Face())
        φv = φnodes(grid, Face())
        @test all(column(u, 4, 2) .≈ (λu[4] + λu[5]) / 2)
        @test all(column(v, 4, 2) .≈ (φv[2] + φv[3]) / 2)
        # Beside the coast the closed west face holds zero; the centre value keeps the open east
        # face's half.
        @test all(interior(u, 3, 2, :) .== 0)
        @test all(column(u, 3, 2) .≈ λu[4] / 2)
    end

    @testset "haversine_distance" begin
        distance = FjordSim.Observations.haversine_distance
        @test distance(10.0, 59.0, 10.0, 59.0) == 0
        # One degree of latitude is about 111 km anywhere.
        @test distance(10.0, 59.0, 10.0, 60.0) ≈ 111_195 rtol = 0.01
        # One degree of longitude at 59°N is that times cos(59°).
        @test distance(10.0, 59.0, 11.0, 59.0) ≈ 111_195 * cosd(59) rtol = 0.01
    end
end

@testset "Norkyst-v3 hindcast adapters" begin
    # Offline: the URL and filename arithmetic, the variable maps, and the split between the two
    # collections. Anything that would touch THREDDS is left to the integration check.

    @testset "forcing config" begin
        config = NorKystHindcastConfig(
            data_root = "/tmp/fjordsim-test",
            output_directory = "norkyst_v3",
            parameters = ["temperature", "salinity"],
            start_date = DateTime(2014, 1, 1), stop_date = DateTime(2016, 1, 1),
        )

        @test config isa FjordSim.Configs.AbstractForcingConfig
        # Shares the operational config's supertype, which is what lets the two share every read
        # hook rather than duplicating them.
        @test config isa FjordSim.Forcing.AbstractNorKystConfig
        @test NorKystConfig(data_root = "/x", output_directory = "y", parameters = String[],
                            start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1)) isa
              FjordSim.Forcing.AbstractNorKystConfig

        @test occursin("romshindcast/norkyst_v3/zdepth", config.catalog_url)
        @test occursin("romshindcast/norkyst_v3/zdepth", config.opendap_url)
        # A distinct filename from the operational collection, so the two can share a directory.
        @test forcing_monthly_filename(config, 2014, 4) == "Norkyst-v3_ZDEPTHS_201404.nc"
        @test forcing_monthly_filename(config, 2015, 12) == "Norkyst-v3_ZDEPTHS_201512.nc"
        # The same variable map as the operational collection — the two publish the same fields.
        @test forcing_variable_names(config) == forcing_variable_names(
            NorKystConfig(data_root = "/x", output_directory = "y", parameters = String[],
                          start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1)),
        )
        @test forcing_directory(config) == "/tmp/fjordsim-test/norkyst_v3"
    end

    @testset "boundary config" begin
        config = NorKystHindcastBoundaryDataConfig(
            data_root = "/tmp/fjordsim-test",
            output_directory = "norkyst_v3_hourly",
            open_edges = :south,
            parameters = ["temperature", "zeta", "ubar_eastward", "vbar_northward"],
            start_date = DateTime(2014, 1, 1), stop_date = DateTime(2015, 1, 1),
        )

        @test config isa FjordSim.Configs.AbstractBoundaryDataConfig
        @test config isa FjordSim.BoundaryData.AbstractNorKystBoundaryDataConfig
        @test NorKystBoundaryDataConfig(
            data_root = "/x", output_directory = "y", open_edges = :south, parameters = String[],
            start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
        ) isa FjordSim.BoundaryData.AbstractNorKystBoundaryDataConfig

        @test open_edges(config) == [:south]
        # Not exported, unlike its forcing counterpart; reached through the module.
        @test FjordSim.BoundaryData.boundary_monthly_filename(config, 2014, 9) ==
              "Norkyst-v3_boundary_201409.nc"
        @test occursin("zdepth", config.opendap_url)
        # The barotropic pair comes from the sibling collection, which is stated separately rather
        # than derived, so neither URL means something different from the other config's.
        @test occursin("sdepth", config.barotropic_opendap_url)
        @test occursin("sdepth", config.barotropic_catalog_url)

        # The mapping is what renames the already-derotated pair to what the read side expects,
        # so nothing downstream has to know which collection a variable came from.
        names = boundary_variable_names(config)
        @test names["ubar_eastward"] == "ubar"
        @test names["vbar_northward"] == "vbar"
        @test names["zeta"] == "eta"
        @test names["temperature"] == "T"

        @test_throws ArgumentError NorKystHindcastBoundaryDataConfig(
            data_root = "/x", output_directory = "y", open_edges = Symbol[],
            parameters = String[],
            start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
        )
    end

end

@testset "Operational Norkyst-v3 adapters" begin
    # Offline: the catalog parsing, URL and filename arithmetic, the configs, and the two array
    # helpers the downloads use. Anything that would touch THREDDS is left to the integration check.
    NorKyst = FjordSim.NorKyst
    depth_mean = FjordSim.Regridding.depth_mean
    nested_slab = FjordSim.Regridding.nested_slab

    @testset "catalog and URLs" begin
        catalog = """
            <catalogRef xlink:href="02/catalog.xml" xlink:title="02" ID="x/02" name="02"/>
            <catalogRef xlink:href="01/catalog.xml" xlink:title="01" ID="x/01" name="01"/>
            <catalogRef xlink:href="scripts/catalog.xml" xlink:title="scripts" name="scripts"/>
            """
        @test NorKyst.parse_v3_days(catalog) == [1, 2]
        @test NorKyst.norkyst_v3_url("https://h/d", "160", "m71", DateTime(2025, 3, 4, 5)) ==
              "https://h/d/2025/03/04/norkyst160_his_zdepth_20250304T00Z_m71_AN.nc"
    end

    @testset "boundary config" begin
        parameters = ["temperature", "u_eastward", "v_northward", "zeta", "ubar_eastward", "vbar_northward"]
        config = NorKystV3BoundaryDataConfig(
            data_root = "/x", output_directory = "y", open_edges = :south, member = "m71",
            parameters = parameters,
            start_date = DateTime(2025, 1, 1), stop_date = DateTime(2026, 1, 1),
        )
        @test config isa FjordSim.BoundaryData.AbstractNorKystBoundaryDataConfig
        @test open_edges(config) == [:south]
        @test FjordSim.BoundaryData.boundary_monthly_filename(config, 2025, 3) ==
              "Norkyst-v3-operational_m71_boundary_202503.nc"
        names = boundary_variable_names(config)
        @test names["ubar_eastward"] == "ubar"
        @test names["vbar_northward"] == "vbar"
        @test names["zeta"] == "eta"
        # A depth mean needs its z-level component downloaded beside it.
        @test_throws "u_eastward" NorKystV3BoundaryDataConfig(
            data_root = "/x", output_directory = "y", open_edges = :south, member = "m00",
            parameters = ["ubar_eastward"],
            start_date = DateTime(2025, 1, 1), stop_date = DateTime(2026, 1, 1),
        )
        @test_throws ArgumentError NorKystV3BoundaryDataConfig(
            data_root = "/x", output_directory = "y", open_edges = Symbol[], member = "m00",
            parameters = String[],
            start_date = DateTime(2020, 1, 1), stop_date = DateTime(2021, 1, 1),
        )
    end

    @testset "initial-state config" begin
        config = NorKystV3InitialStateConfig(
            data_root = "/x", output_directory = "y", nest_member = "m71", parent_member = "m00",
            parameters = ["temperature"], start_date = DateTime(2024, 10, 1),
        )
        @test config isa FjordSim.Configs.AbstractInitialStateConfig
        @test FjordSim.InitialState.initial_state_filename(config, DateTime(2024, 10, 1)) ==
              "Norkyst-v3-operational_m71_in_m00_20241001T00.nc"
        @test FjordSim.InitialState.initial_state_variable_names(config)["temperature"] == "T"
        @test_throws "download_initial_state" FjordSim.InitialState.initial_state_record(
            config, DateTime(2024, 10, 1),
        )
    end

    @testset "depth_mean" begin
        depths = [0.0, 10.0, 20.0, 50.0]
        values = fill(NaN32, 3, 1, 4, 1)
        # Linear between levels and constant below the deepest valid one, down to the bottom: the
        # 50 m level lies below the 30 m bottom and is ignored whatever it holds.
        values[1, 1, :, 1] = [1, 1, 3, 100]
        values[2, 1, :, 1] = [1, 1, 3, 100]      # a land column, h = 0
        bottom_depth = [30.0 0.0 30.0]'
        mean = depth_mean(values, depths, reshape(bottom_depth, 3, 1))
        @test size(mean) == (3, 1, 1)
        @test mean[1, 1, 1] ≈ (10 + 20 + 30) / 30
        @test isnan(mean[2, 1, 1])
        @test isnan(mean[3, 1, 1])                # no valid level
    end

    @testset "nested_slab" begin
        coarse_x = [0.0, 800.0, 1600.0]
        coarse_y = [0.0, 800.0, 1600.0]
        coarse = Float32[x + y for x in coarse_x, y in coarse_y, _ in 1:2]
        coarse[2, 1, :] .= NaN32
        fine_x = [800.0, 960.0, 1120.0]
        fine_y = [800.0, 960.0, 1120.0]
        fine = fill(-1.0f0, 3, 3, 2)
        fine[1, 1, 2] = NaN32
        x = collect(0.0:160.0:1600.0)
        y = collect(0.0:160.0:1600.0)

        slab = nested_slab(coarse, coarse_x, coarse_y, fine, fine_x, fine_y, x, y)
        @test size(slab) == (11, 11, 2)
        # Inside the nest's extent: the nest, its NaN included.
        @test all(slab[6:8, 6:8, 1] .== -1)
        @test isnan(slab[6, 6, 2])
        # Outside: the parent, bilinearly — exact for a linear field.
        @test slab[11, 11, 1] ≈ 3200
        @test slab[3, 11, 1] ≈ 320 + 1600
        # A NaN parent node poisons the nodes it weighs on, and only those.
        @test slab[1, 1, 1] ≈ 0
        @test isnan(slab[2, 1, 1])

        @test_throws ArgumentError nested_slab(
            coarse, coarse_x, coarse_y, fine, fine_x .+ 80, fine_y, x, y,
        )
    end
end

@testset "Example setups" begin
    # Every setup in `examples/` still loads: a missing import or a renamed keyword or type is what a
    # change to the package breaks first. Only loading is checked, never a value a setup states. Each
    # loads in a process of its own, as the CLI loads it, so no setup's definitions reach another or
    # this suite. A setup needing a package this environment lacks, which runs in an environment of
    # its own, is skipped, and so is a setup's `_hooks.jl` file, which only its setup includes.
    examples = joinpath(pkgdir(FjordSim), "examples")
    setups = [
        joinpath(root, file) for (root, _, files) in walkdir(examples) for file in files
        if endswith(file, ".jl") && !endswith(file, "_hooks.jl")
    ]
    @test !isempty(setups)
    for setup in setups
        script = "using FjordSim; fjord_config($(repr(setup)))"
        command = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $script`
        output = IOBuffer()
        process = run(pipeline(ignorestatus(command); stdout = output, stderr = output))
        log = String(take!(output))
        missing_package = match(r"Package (\w+) not found in current path", log)
        if !success(process) && !isnothing(missing_package)
            @info "Skipped $(relpath(setup, examples)): it needs $(missing_package[1])"
            @test_skip success(process)
        else
            success(process) || @error "$(relpath(setup, examples)) does not load" log
            @test success(process)
        end
    end
end
