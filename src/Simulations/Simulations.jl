module Simulations

export RunConfig,
    CoupledHydrostaticModel,
    SplitExplicitFreeSurfaceConfig,
    SlabSeaIce,
    TwoColorRadiationConfig,
    BoundarySponge,
    RiverMouthMixing,
    SnapshotWriter,
    FieldSnapshotWriter,
    SurfaceSnapshotWriter,
    SeaIceSnapshotWriter,
    StationWriter,
    FieldStationWriter,
    SectionWriter,
    CheckpointWriter,
    ProgressCallback,
    AdaptiveTimeStep,
    FromForcing,
    FromInitialState,
    FromResults,
    build_simulation,
    run_simulation

using Oceananigans
using Oceananigans: fields
using Oceananigans: prognostic_state, restore_prognostic_state!
using Oceananigans.Architectures: architecture, on_architecture
using Oceananigans.Utils: prettytime, launch!
using Oceananigans.TimeSteppers: Clock, update_state!
using Oceananigans.Grids: x_domain, y_domain, node, λnodes, φnodes, znodes, Center, Face
using Oceananigans.Fields: location
using Oceananigans.AbstractOperations: @at
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields
using Oceananigans.TurbulenceClosures: closure_required_tracers
using NumericalEarth
using NumericalEarth: TwoColorRadiation, ChlorophyllOptics, equivalent_chlorophyll
using ClimaSeaIce: ConductiveFlux
using Dates: DateTime, Millisecond, Second, format, now
using Printf: @sprintf
using NCDatasets
using KernelAbstractions: @kernel, @index, @Const

using ..Configs:
    Configs,
    AbstractRunConfig,
    AbstractInitialConditionsConfig,
    AbstractModelConfig,
    AbstractFreeSurfaceConfig,
    AbstractSeaIceConfig,
    AbstractRadiativeForcingConfig,
    AbstractClosureConfig,
    AbstractBiogeochemistryConfig,
    AbstractWriterConfig,
    AbstractCallbackConfig,
    AbstractTimeSteppingConfig,
    AbstractForcingConfig,
    AbstractInitialStateConfig,
    AbstractRiverConfig,
    AbstractFjordConfig,
    grid_config,
    bathymetry_config,
    forcing_config,
    initial_state_config,
    river_config,
    boundary_data_config,
    atmosphere_config,
    model_config,
    biogeochemistry_config,
    boundary_condition_configs,
    run_config,
    results_root,
    writers,
    callbacks,
    time_stepping,
    initial_conditions,
    start_date,
    stop_date,
    loops,
    pickup
using ..Utils: progress, cell_advection_timescale_coupled_model
using ..Observations: Station, station_tag, haversine_distance
using ..Grids: simulation_grid, open_edges
using ..Atmospheres: atmosphere_date_range, atmosphere_path, atmosphere_settings,
    prescribed_atmosphere, prescribed_radiation
using ..Regridding: interpolation_architecture, column_wet_levels
using ..Bathymetry: bathymetry_path, bathymetry_settings, resolve_bathymetry_file
using ..Provenance: dataset_settings, validate_prepared_files, write_setup_record
using ..Forcing: simulation_forcing, forcing_date_range, forcing_path
using ..InitialState: INITIAL_STATE_DATE_ATTRIBUTE, initial_state_path
using ..Rivers: river_forcing, river_date_range, read_river_columns, combine_forcing, river_forcing_path
using ..BoundaryData: boundary_data_path, boundary_date_range, boundary_series
using ..BoundaryConditions: model_boundary_conditions
using ..AdvectionSchemes: model_tracer_advection

include("model_components.jl")
include("closures.jl")
include("coupled_model.jl")
include("run_config.jl")
include("writers.jl")
include("snapshot_output.jl")
include("station_output.jl")
include("checkpoints.jl")
include("callbacks.jl")
include("initial_conditions.jl")
include("prepared_files.jl")
include("build_simulation.jl")
include("run_simulation.jl")

end  # module Simulations
