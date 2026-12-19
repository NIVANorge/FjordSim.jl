module FjordSim

export
    # the setup container and the helpers a setup builds its paths with
    FjordConfig,
    fjord_config,
    fjord_data_root,
    fjord_results_root,
    # makes a changed copy of a config, from Accessors
    @reset,
    # pipeline steps
    prepare_bathymetry,
    download_observations,
    download_forcing,
    prepare_forcing,
    download_initial_state,
    prepare_initial_state,
    add_rivers,
    download_boundary_data,
    prepare_boundary_data,
    download_atmosphere,
    prepare_atmosphere,
    build_simulation,
    run_simulation,
    validate_simulation,
    # built-in sources
    EvenGrid,
    DybdedataConfig,
    DepthCap,
    NVELakeBathymetryConfig,
    NorKystConfig,
    NorKystHindcastConfig,
    NorKystInitialStateConfig,
    NorKystV3InitialStateConfig,
    TopazInitialStateConfig,
    NVERiversConfig,
    NVERiver,
    NorKystBoundaryDataConfig,
    NorKystHindcastBoundaryDataConfig,
    NorKystV3BoundaryDataConfig,
    TopazBoundaryDataConfig,
    NORA3Config,
    # simulation
    RunConfig,
    CoupledHydrostaticModel,
    SplitExplicitFreeSurfaceConfig,
    SlabSeaIce,
    TwoColorRadiationConfig,
    BoundarySponge,
    RiverMouthMixing,
    RiverMouthAdvection,
    SurfaceLayerAdvection,
    DownslopeFlow,
    DownslopeFlowWithStateUpdate,
    SnapshotWriter,
    FieldSnapshotWriter,
    SurfaceSnapshotWriter,
    SeaIceSnapshotWriter,
    Station,
    StationWriter,
    FieldStationWriter,
    SectionWriter,
    CheckpointWriter,
    ProgressCallback,
    progress,
    AdaptiveTimeStep,
    FromForcing,
    FromInitialState,
    FromResults,
    # boundary conditions
    AirSeaFluxes,
    QuadraticBottomDrag,
    OpenLateralBoundaryFromData

using Accessors: @reset
using Oceananigans
using Oceananigans.BoundaryConditions
using Oceananigans.Units
using Oceananigans.Utils
using NumericalEarth
using NCDatasets
using Adapt

include("Configs.jl")
include("Utils.jl")
include("Provenance.jl")
# Grids comes before every pipeline: each builds its target grid with `domain_grid`, and most read
# the edge vocabulary.
include("Grids.jl")
# Plotting comes before the pipelines that call it: their setup-level drivers plot as their last
# step, and Plotting itself only needs Configs and Grids.
include("Plotting.jl")
include("Bathymetry/Bathymetry.jl")
include("Regridding.jl")
include("Atmospheres/Atmospheres.jl")
include("DataSources/NorKyst.jl")
include("DataSources/Topaz.jl")
# Observations comes before the pipelines that may read it — a setup's initial state can be corrected
# by casts — and before Simulations, whose station writers write at its `Station`s.
include("Observations/Observations.jl")
include("Forcing/Forcing.jl")
include("InitialState/InitialState.jl")
include("Rivers/Rivers.jl")
include("Boundaries/BoundaryConditions/BoundaryConditions.jl")
include("Boundaries/BoundaryData/BoundaryData.jl")
include("AdvectionSchemes.jl")
include("Simulations/Simulations.jl")
# Downslope extends `Simulations.attach_callback!`, so it comes after Simulations.
include("Downslope.jl")
include("Validation/Validation.jl")
# CLI names every driver, so it comes last.
include("CLI.jl")

using .Configs
using .Utils
using .Grids
using .Plotting
using .Bathymetry
using .Regridding
using .Atmospheres
using .Observations
using .Forcing
using .InitialState
using .Rivers
using .BoundaryConditions
using .BoundaryData
using .AdvectionSchemes
using .Simulations
using .Downslope
using .Validation
using .CLI

"""
    main(args)

Entry point for `julia --project -m FjordSim SUBCOMMAND --config SETUP`. Returns a process exit
code; see `FjordSim.CLI.USAGE` for the subcommands.

Deliberately *not* exported. Julia's startup runs `Main.main` after a script's body whenever that
binding resolves to an entry point, so exporting this would make every `using FjordSim` in a
script — `test/runtests.jl`, or a config file run directly rather than through `--config` — run the
CLI on the way out.
"""
function main(args)
    return CLI.main(args)
end

# Bare `@main`, applied after the definition: `@main function main(args) ... end` expands to a
# *call*, which would run the CLI while the package precompiles.
@main

end  # module
