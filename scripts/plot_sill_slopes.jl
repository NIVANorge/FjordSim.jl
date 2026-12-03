# Plot where a `RefinedGrid` setup's bathymetry steps down more than one level between neighbouring
# cells inside its refinement boxes, after `prepare_bathymetry`:
#
#     julia --project scripts/plot_sill_slopes.jl CONFIG
#
# e.g. for the refined Oslofjord setup,
#
#     julia --project scripts/plot_sill_slopes.jl examples/oslofjorden/oslofjorden_refined.jl
#
# A z-level grid carries dense water down a slope as a bottom current only where each cell drops at
# most one level (Winton, Hallberg & Gnanadesikan 1998). Where a cell's bottom lies two or more levels
# above its neighbour's, water leaving its bottom level lands on lighter water in the neighbour and
# convects instead. One panel per refinement box: the depth, every cell's faces, and each such face
# coloured by the number of levels it drops. Faces whose shallower side lies above `MINIMUM_DEPTH`
# are left out, since the inflows cross the sills below it. Writes `<bathymetry>_slopes.png` beside
# the setup's `bathymetry.nc` and prints the counts per box.
using FjordSim
using FjordSim.Bathymetry: bathymetry_path
using CairoMakie
using NCDatasets
using Printf

const MINIMUM_DEPTH = 10.0
# How far a panel reaches beyond its box, as a fraction of the box.
const PANEL_MARGIN = 0.3
const DROP_CATEGORIES = ((2, 2, "2 levels", :orange), (3, 4, "3–4 levels", :red), (5, typemax(Int), "5+ levels", :darkred))

"""
    bottom_level(h, z_faces)

The index, counted from the bottom, of the cell holding the seabed at bottom height `h`.
"""
bottom_level(h, z_faces) = searchsortedlast(z_faces, h)

"""
    steep_faces(h, z_faces, is, js)

The faces between neighbouring wet cells within `is` × `js` whose bottoms are two or more levels
apart, with the shallower bottom deeper than `MINIMUM_DEPTH`: `(i, j, direction, levels)`, where
`direction` is `:x` for the face between `(i, j)` and `(i + 1, j)` and `:y` for `(i, j + 1)`.
"""
function steep_faces(h, z_faces, is, js)
    faces = Tuple{Int,Int,Symbol,Int}[]
    for i in is, j in js, (direction, di, dj) in ((:x, 1, 0), (:y, 0, 1))
        (i + di in is && j + dj in js) || continue
        a, b = h[i, j], h[i + di, j + dj]
        (a < 0 && b < 0 && max(a, b) < -MINIMUM_DEPTH) || continue
        levels = abs(bottom_level(a, z_faces) - bottom_level(b, z_faces))
        levels >= 2 && push!(faces, (i, j, direction, levels))
    end
    return faces
end

function face_segment(longitude, latitude, (i, j, direction, _))
    direction === :x && return (Point2f(longitude[i + 1], latitude[j]), Point2f(longitude[i + 1], latitude[j + 1]))
    return (Point2f(longitude[i], latitude[j + 1]), Point2f(longitude[i + 1], latitude[j + 1]))
end

function plot_box!(position, bathymetry, box, name)
    (; longitude, latitude, h, z_faces) = bathymetry
    widen(range) = (range[1] - PANEL_MARGIN * (range[2] - range[1]), range[2] + PANEL_MARGIN * (range[2] - range[1]))
    cells(faces, range) = max(searchsortedlast(faces, range[1]), 1):min(searchsortedfirst(faces, range[2]) - 1, length(faces) - 1)
    is, js = cells(longitude, widen(box.longitude)), cells(latitude, widen(box.latitude))
    λ, φ = longitude[first(is):(last(is) + 1)], latitude[first(js):(last(js) + 1)]
    depth = map(value -> value < 0 ? -value : NaN, h[is, js])

    inside = cells(longitude, box.longitude), cells(latitude, box.latitude)
    pairs = count(i + di in inside[1] && j + dj in inside[2] && max(h[i, j], h[i + di, j + dj]) < -MINIMUM_DEPTH
                  for i in inside[1], j in inside[2], (di, dj) in ((1, 0), (0, 1)))
    steep = steep_faces(h, z_faces, inside...)
    @printf("%-8s %5d faces below %.0f m, %4d drop 2+ levels (%.0f %%), the most %d\n", name, pairs,
            MINIMUM_DEPTH, length(steep), 100 * length(steep) / max(pairs, 1),
            maximum(last, steep; init = 0))

    aspect = (last(λ) - first(λ)) * cosd((first(φ) + last(φ)) / 2) / (last(φ) - first(φ))
    axis = Axis(position[1, 1]; xlabel = "Longitude", ylabel = "Latitude", aspect = AxisAspect(aspect),
                title = @sprintf("%s: %d of %d faces below %.0f m drop 2+ levels", name, length(steep),
                                 pairs, MINIMUM_DEPTH))
    map_plot = heatmap!(axis, λ, φ, depth; colormap = :deep, nan_color = :ivory)
    vlines!(axis, λ; color = (:black, 0.25), linewidth = 0.4)
    hlines!(axis, φ; color = (:black, 0.25), linewidth = 0.4)
    lines!(axis, [box.longitude[1], box.longitude[2], box.longitude[2], box.longitude[1], box.longitude[1]],
           [box.latitude[1], box.latitude[1], box.latitude[2], box.latitude[2], box.latitude[1]];
           color = :black, linewidth = 1.5, linestyle = :dash)
    for (lower, upper, label, color) in DROP_CATEGORIES
        segments = [face_segment(longitude, latitude, face) for face in steep if lower <= last(face) <= upper]
        isempty(segments) || linesegments!(axis, segments; color, linewidth = 3, label)
    end
    limits!(axis, first(λ), last(λ), first(φ), last(φ))
    axislegend(axis; position = :rb)
    Colorbar(position[1, 2], map_plot; label = "Depth (m)")
    return nothing
end

function main(config_file)
    config = fjord_config(config_file)
    grid = config.grid_config
    grid isa RefinedGrid || error("$config_file has no RefinedGrid, so no refinement boxes to plot.")
    path = bathymetry_path(config.bathymetry_config)
    bathymetry = NCDataset(path) do ds
        (longitude = ds["lon_faces"][:], latitude = ds["lat_faces"][:], h = Float64.(ds["h"][:, :]),
         z_faces = ds["z_faces"][:])
    end

    figure = Figure(size = (850 * length(grid.refinements), 1500))
    for (n, refinement) in enumerate(grid.refinements)
        name = @sprintf("%.3f°E %.3f°N", sum(refinement.longitude) / 2, sum(refinement.latitude) / 2)
        plot_box!(figure[1, n], bathymetry, refinement, name)
    end
    output = replace(path, r"\.nc$" => "_slopes.png")
    save(output, figure)
    println(output)
    return output
end

length(ARGS) == 1 || error("usage: julia --project scripts/plot_sill_slopes.jl CONFIG")
main(ARGS[1])
