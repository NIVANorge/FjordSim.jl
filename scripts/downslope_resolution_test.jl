# Does a z-level model like FjordSim's carry a dense inflow down a steep sill slope as a bottom
# current once its cells are small enough? An idealized 3D channel shaped like the Drøbak sill: a
# reservoir of salty water behind a 20 m crest, a slope down to a 100 m basin, rotation, and no
# tide, wind or data. The model is FjordSim's (hydrostatic, z-levels with partial bottom cells,
# CATKE, WENO, TEOS-10, Float32, quadratic bottom drag, grid-scaled biharmonic viscosity).
#
#     julia --project scripts/downslope_resolution_test.jl run CELL_SIZE OUTPUT_DIRECTORY
#     julia --project scripts/downslope_resolution_test.jl plot OUTPUT_ROOT
#
# `run` simulates `STOP_TIME` with square cells of CELL_SIZE metres and levels a tenth of that;
# `plot` compares every `dx*` run directory under OUTPUT_ROOT.
using FjordSim
using FjordSim.BoundaryConditions: quadratic_bottom_drag_boundary_conditions
using Oceananigans
using Oceananigans.Operators: Δx, Δy
using Oceananigans.TurbulenceClosures: HorizontalScalarBiharmonicDiffusivity
using Oceananigans.Units: hours, minutes
using SeawaterPolynomials.TEOS10: TEOS10EquationOfState
using CUDA
using CairoMakie
using Printf

const FT = Float32

const CHANNEL_LENGTH = 5000.0
const CHANNEL_WIDTH = 600.0
const RESERVOIR_DEPTH = 40.0
const CREST_DEPTH = 20.0
const BASIN_DEPTH = 100.0
const MINIMUM_DEPTH = 5.0
# The reservoir rises to the crest over 1500–2000 m and the crest runs to 2500 m.
const CREST_START = 2000.0
# The slope's steepest gradient, reached halfway down it, and where that is.
const MAXIMUM_SLOPE = 0.25
const SLOPE_CENTRE = 2900.0
# Where the slope has reached the basin floor: the basin is everything beyond.
const BASIN_START = 3500.0

# The water, in the model's precision since the source's relaxation evaluates it in every cell.
const INFLOW_SALINITY = FT(34.3)
# The salty water's top in the reservoir.
const INFLOW_TOP = FT(10)
const SURFACE_SALINITY = FT(31)
const BASIN_BOTTOM_SALINITY = FT(33)
const SALINITY_GRADIENT = (BASIN_BOTTOM_SALINITY - SURFACE_SALINITY) / FT(BASIN_DEPTH)
const TEMPERATURE = FT(8)
# The reservoir's far end is restored to the inflow water, so the inflow lasts the whole run.
const SOURCE_END = FT(1000)
const SOURCE_TIMESCALE = 30minutes

const LATITUDE = 59.67
const STOP_TIME = 6hours
const OUTPUT_INTERVAL = 30minutes

"""
    along_channel_depth(x)

The channel's depth on its axis: the reservoir, a cosine rise to the crest, the crest, and a tanh
descent to the basin whose gradient peaks at `MAXIMUM_SLOPE`.
"""
function along_channel_depth(x)
    rise = clamp((x - (CREST_START - 500)) / 500, 0, 1)
    upstream = RESERVOIR_DEPTH + (CREST_DEPTH - RESERVOIR_DEPTH) * (1 - cos(π * rise)) / 2
    half_drop = (BASIN_DEPTH - CREST_DEPTH) / 2
    width = half_drop / MAXIMUM_SLOPE
    descent = CREST_DEPTH + half_drop * (1 + tanh((x - SLOPE_CENTRE) / width))
    return x < CREST_START ? upstream : max(CREST_DEPTH, descent)
end

"""
    bottom_height(x, y)

The seabed: `along_channel_depth` across a U-shaped section, never shallower than `MINIMUM_DEPTH`.
"""
function bottom_height(x, y)
    across = 2y / CHANNEL_WIDTH - 1
    return -max(MINIMUM_DEPTH, along_channel_depth(x) * (1 - across^4))
end

@inline ambient_salinity(z) = SURFACE_SALINITY - SALINITY_GRADIENT * z
@inline source_salinity(x, y, z, t) = ifelse(z < -INFLOW_TOP, INFLOW_SALINITY, ambient_salinity(z))
@inline source_mask(x, y, z) = ifelse(x < SOURCE_END, 1, 0)
initial_salinity(x, y, z) = x < CREST_START - 250 ? source_salinity(x, y, z, 0) : ambient_salinity(z)

"""
    grid_scaled_viscosity(i, j, k, grid, ℓx, ℓy, ℓz, clock, fields, p)

`oslofjorden_refined.jl`'s biharmonic viscosity: `p.ν` on cells of `p.spacing` metres, scaled by
the fourth power of the cell's shorter side.
"""
@inline function grid_scaled_viscosity(i, j, k, grid, ℓx, ℓy, ℓz, clock, fields, p)
    Δ = min(Δx(i, j, k, grid, ℓx, ℓy, ℓz), Δy(i, j, k, grid, ℓx, ℓy, ℓz))
    return p.ν * (Δ / p.spacing)^4
end

function channel_grid(cell_size, architecture)
    level_thickness = cell_size / 10
    Nz = ceil(Int, (BASIN_DEPTH + 5) / level_thickness)
    underlying = RectilinearGrid(
        architecture, FT;
        size = (round(Int, CHANNEL_LENGTH / cell_size), round(Int, CHANNEL_WIDTH / cell_size), Nz),
        halo = (7, 7, 7),
        x = (0, CHANNEL_LENGTH),
        y = (0, CHANNEL_WIDTH),
        z = (-Nz * level_thickness, 0),
        topology = (Bounded, Bounded, Bounded),
    )
    return ImmersedBoundaryGrid(underlying, PartialCellBottom(bottom_height); active_cells_map = true)
end

function run_channel(cell_size, directory)
    architecture = CUDA.functional() ? GPU() : CPU()
    grid = channel_grid(cell_size, architecture)
    @info "Channel at $(cell_size) m / $(cell_size / 10) m" grid

    source = (
        S = Relaxation(rate = 1 / SOURCE_TIMESCALE, mask = source_mask, target = source_salinity),
        T = Relaxation(rate = 1 / SOURCE_TIMESCALE, mask = source_mask, target = TEMPERATURE),
    )
    drag = quadratic_bottom_drag_boundary_conditions(FT(0.003))
    model = HydrostaticFreeSurfaceModel(
        grid;
        buoyancy = SeawaterBuoyancy(FT, equation_of_state = TEOS10EquationOfState(FT)),
        closure = (
            CATKEVerticalDiffusivity(FT; minimum_tke = 7e-7),
            HorizontalScalarBiharmonicDiffusivity(
                FT;
                ν = grid_scaled_viscosity,
                discrete_form = true,
                parameters = (ν = FT(9.4e3), spacing = FT(160)),
                κ = 0,
            ),
        ),
        tracers = (:T, :S),
        tracer_advection = (T = WENO(FT), S = WENO(FT; bounds = (0, 40)), e = WENO(FT)),
        momentum_advection = WENOVectorInvariant(FT),
        coriolis = FPlane(FT; latitude = LATITUDE),
        free_surface = SplitExplicitFreeSurface(grid; cfl = 0.7),
        boundary_conditions = (u = FieldBoundaryConditions(; drag.u...), v = FieldBoundaryConditions(; drag.v...)),
        forcing = source,
    )
    set!(model; T = TEMPERATURE, S = initial_salinity)

    simulation = Simulation(model; Δt = cell_size / 40, stop_time = STOP_TIME)
    conjure_time_step_wizard!(simulation; cfl = 0.3, max_Δt = 60, max_change = 1.05)
    wall = Ref(time_ns())
    function progress(simulation)
        u, v, w = simulation.model.velocities
        @info @sprintf("t = %s, Δt = %.2f s, max|u| = %.2f, max|w| = %.3f m/s, max S = %.2f, wall %.1f s",
            prettytime(time(simulation)), simulation.Δt, maximum(abs, u), maximum(abs, w),
            maximum(simulation.model.tracers.S), (time_ns() - wall[]) / 1e9)
        wall[] = time_ns()
        return nothing
    end
    add_callback!(simulation, progress, TimeInterval(15minutes))

    tracers = model.tracers
    simulation.output_writers[:fields] = JLD2Writer(model, (; S = tracers.S, e = tracers.e);
        filename = "fields", dir = directory, schedule = TimeInterval(OUTPUT_INTERVAL),
        with_halos = false, overwrite_files = true)
    simulation.output_writers[:axis] = JLD2Writer(model, (; S = tracers.S, u = model.velocities.u, w = model.velocities.w);
        filename = "axis", dir = directory, schedule = TimeInterval(5minutes),
        indices = (:, grid.Ny ÷ 2 + 1, :), with_halos = false, overwrite_files = true)

    started = time_ns()
    run!(simulation)
    @info @sprintf("Done: %d iterations in %.1f min", iteration(simulation), (time_ns() - started) / 60e9)
    return nothing
end

# --- Comparison -----------------------------------------------------------------------------------

"""
    bottom_levels(x, y, z)

The index of each column's deepest wet cell (centre above the seabed), or 0 where there is none.
"""
bottom_levels(x, y, z) = [something(findfirst(zk -> zk > bottom_height(xi, yj), z), 0) for xi in x, yj in y]

function load_run(directory)
    S = FieldTimeSeries(joinpath(directory, "fields.jld2"), "S")
    x, y, z = nodes(S.grid, Center(), Center(), Center())
    x, y, z = collect(x), collect(y), collect(z)
    bottom = bottom_levels(x, y, z)
    Δ = x[2] - x[1]
    return (; S, x, y, z, bottom, cell_size = Δ, times = S.times)
end

function bottom_salinity(run, n)
    S = interior(run.S[n])
    return [run.bottom[i, j] == 0 ? NaN : Float64(S[i, j, run.bottom[i, j]]) for i in eachindex(run.x), j in eachindex(run.y)]
end

# Mean S of the water within `thickness` of the seabed in the basin.
function basin_bottom_salinity(run, n; thickness = 10)
    S = interior(run.S[n]); total = 0.0; count = 0
    for j in eachindex(run.y), i in eachindex(run.x)
        run.x[i] >= BASIN_START && run.bottom[i, j] > 0 || continue
        seabed = bottom_height(run.x[i], run.y[j])
        for k in run.bottom[i, j]:length(run.z)
            run.z[k] - seabed <= thickness || break
            total += S[i, j, k]; count += 1
        end
    end
    return total / count
end

# Volume of basin water saltier than `threshold`, in 10⁶ m³.
function basin_dense_volume(run, n; threshold = 33.5)
    S = interior(run.S[n]); cell = run.cell_size^2 * (run.z[2] - run.z[1])
    volume = 0.0
    for j in eachindex(run.y), i in eachindex(run.x)
        run.x[i] >= BASIN_START && run.bottom[i, j] > 0 || continue
        for k in run.bottom[i, j]:length(run.z)
            S[i, j, k] > threshold && (volume += cell)
        end
    end
    return volume / 1e6
end

function compare(root)
    names = sort(filter(name -> startswith(name, "dx") && isfile(joinpath(root, name, "fields.jld2")), readdir(root));
                 by = name -> -parse(Float64, name[3:end]))
    runs = [load_run(joinpath(root, name)) for name in names]
    labels = [@sprintf("%g m / %g m", run.cell_size, run.cell_size / 10) for run in runs]

    fig = Figure(size = (1500, 1100))
    shown = [2hours, 4hours, STOP_TIME]
    for (p, t) in enumerate(shown)
        ax = Axis(fig[1, p]; title = "bottom S on the axis, t = $(prettytime(t))", xlabel = "x (m)", ylabel = "S (g/kg)")
        for (run, label) in zip(runs, labels)
            n = argmin(abs.(run.times .- t)); j = length(run.y) ÷ 2 + 1
            lines!(ax, run.x, bottom_salinity(run, n)[:, j]; label)
        end
        vlines!(ax, [CREST_START + 500, BASIN_START]; color = :gray, linestyle = :dash)
        p == 1 && axislegend(ax; position = :lb)
    end
    ax = Axis(fig[2, 1:2]; title = "basin: mean S within 10 m of the seabed", xlabel = "hours", ylabel = "S (g/kg)")
    for (run, label) in zip(runs, labels)
        lines!(ax, run.times ./ 3600, [basin_bottom_salinity(run, n) for n in eachindex(run.times)]; label)
    end
    ax = Axis(fig[2, 3]; title = "basin water with S > 33.5 (10⁶ m³)", xlabel = "hours")
    for (run, label) in zip(runs, labels)
        lines!(ax, run.times ./ 3600, [basin_dense_volume(run, n) for n in eachindex(run.times)]; label)
    end
    save(joinpath(root, "downslope_resolution_test.png"), fig)

    fig = Figure(size = (1500, 300 * length(runs)))
    for (p, (run, label)) in enumerate(zip(runs, labels))
        ax = Axis(fig[p, 1]; title = "S on the axis at $(prettytime(STOP_TIME)), $label", xlabel = "x (m)", ylabel = "z (m)")
        j = length(run.y) ÷ 2 + 1
        S = Float64.(interior(run.S[length(run.times)])[:, j, :])
        for i in eachindex(run.x), k in eachindex(run.z)
            run.z[k] < bottom_height(run.x[i], run.y[j]) && (S[i, k] = NaN)
        end
        hm = heatmap!(ax, run.x, run.z, S; colorrange = (31, 34.3))
        xlims!(ax, 1500, CHANNEL_LENGTH)
        p == 1 && Colorbar(fig[:, 2], hm; label = "S (g/kg)")
    end
    save(joinpath(root, "downslope_resolution_sections.png"), fig)

    println("At $(prettytime(STOP_TIME)):")
    for (run, label) in zip(runs, labels)
        n = length(run.times); j = length(run.y) ÷ 2 + 1
        bS = bottom_salinity(run, n)[:, j]
        foot = findall(x -> BASIN_START - 200 <= x <= BASIN_START, run.x)
        @printf("  %-14s basin bottom 10 m: %.2f g/kg, basin water > 33.5: %.2f × 10⁶ m³, slope foot bottom S: %.2f\n",
                label, basin_bottom_salinity(run, n), basin_dense_volume(run, n), maximum(bS[foot]))
    end
    return nothing
end

if ARGS[1] == "run"
    run_channel(parse(Float64, ARGS[2]), ARGS[3])
elseif ARGS[1] == "plot"
    compare(ARGS[2])
end
