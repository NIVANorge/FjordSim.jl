module ParentRun

# The output of another FjordSim run, read as the source of a nested one: its open boundaries from
# the parent's hourly `SectionWriter` file over a box of whole cells, its initial state from the
# parent's daily `SnapshotWriter` files. Both are extracted into one source layout — `(X, Y, depth,
# time)` on the parent's own longitudes, latitudes and level centres, `NaN` outside the water — which
# the regridding core reads as a `ProjectedSourceGrid` in longitude and latitude. Nothing here names
# a pipeline.

using Dates: DateTime, Millisecond
using NCDatasets

using ..Regridding: ProjectedSourceGrid

# The parent grid is regular in longitude and latitude, so its "projection" is the identity.
const LONGITUDE_LATITUDE_PROJ4 = "+proj=longlat +datum=WGS84 +no_defs"

# The global attribute a FjordSim writer stores its run's `start_date` under.
const START_DATE_ATTRIBUTE = "start_date"

const SOURCE_DEFLATE_LEVEL = 5

"""
    parent_source_grid(filepath)

The `ProjectedSourceGrid` of a source file `write_source_file` wrote: the parent's longitudes and
latitudes as the projected coordinates.
"""
parent_source_grid(filepath) = NCDataset(filepath) do ds
    ProjectedSourceGrid(Float64.(ds["X"][:]), Float64.(ds["Y"][:]), Float64.(ds["depth"][:]), LONGITUDE_LATITUDE_PROJ4)
end

"""
    write_source_file(filepath, longitude, latitude, depths, times, variables)

Write `variables`, `name => array`, as a source file: an `(X, Y, depth, time)` array is a profile
variable, an `(X, Y, time)` one a surface variable. `depths` are positive down, surface first. Written
under a temporary name and renamed when complete, so an interrupted extraction is redone rather than
read as finished.
"""
function write_source_file(filepath, longitude, latitude, depths, times, variables)
    mkpath(dirname(filepath))
    temporary = filepath * ".tmp"
    NCDataset(temporary, "c") do ds
        defDim(ds, "X", length(longitude))
        defDim(ds, "Y", length(latitude))
        defDim(ds, "depth", length(depths))
        defDim(ds, "time", length(times))
        defVar(ds, "X", Float64.(longitude), ("X",), attrib = ["units" => "degrees_east"])
        defVar(ds, "Y", Float64.(latitude), ("Y",), attrib = ["units" => "degrees_north"])
        defVar(ds, "depth", Float64.(depths), ("depth",), attrib = ["units" => "m", "positive" => "down"])
        defVar(ds, "time", collect(times), ("time",))
        for (name, values) in variables
            dimensions = ndims(values) == 4 ? ("X", "Y", "depth", "time") : ("X", "Y", "time")
            # One record per chunk, as the boundary reader pages one record at a time.
            chunks = (size(values)[1:end-1]..., 1)
            defVar(ds, name, Float32.(values), dimensions; deflatelevel = SOURCE_DEFLATE_LEVEL,
                chunksizes = collect(chunks), attrib = ["_FillValue" => NaN32])
        end
    end
    mv(temporary, filepath; force = true)
    return filepath
end

"""
    results_start_date(ds)

The `start_date` a FjordSim writer recorded in `ds`: its `time` is seconds from that instant.
"""
results_start_date(ds) = DateTime(ds.attrib[START_DATE_ATTRIBUTE])

"""
    regular_axis(index, value)

The coordinate of every index from `minimum(index)` to `maximum(index)` on a regular axis, from the
stations' own `(index, value)` pairs, so a box column holding no water station still gets one.
"""
function regular_axis(index, value)
    low, high = argmin(index), argmax(index)
    first_index, last_index = index[low], index[high]
    last_index == first_index && return [Float64(value[low])]
    spacing = (value[high] - value[low]) / (last_index - first_index)
    return [value[low] + (n - first_index) * spacing for n = first_index:last_index]
end

"""
    SectionBox

A `SectionWriter` file whose stations are the water cells of a box: the box's longitudes, latitudes
and level centres (positive down, surface first), each station's `(i, j)` in the box, its water
depth, and which of its levels are water.
"""
struct SectionBox
    longitude::Vector{Float64}
    latitude::Vector{Float64}
    depths::Vector{Float64}
    columns::Vector{CartesianIndex{2}}
    water_depth::Vector{Float64}
    wet::BitMatrix
end

"""
    section_box(ds)

The `SectionBox` of an open section file. Its levels are reversed to surface first; a level is water
where its centre is above the station's `model_level_depth`, the bottom face of its deepest wet level.
"""
function section_box(ds)
    i, j = Int.(ds["i"][:]), Int.(ds["j"][:])
    centres = Float64.(ds["z_aac"][:])
    level_depth = Float64.(ds["model_level_depth"][:])
    columns = [CartesianIndex(i[n] - minimum(i) + 1, j[n] - minimum(j) + 1) for n in eachindex(i)]
    wet = BitMatrix([-centres[end + 1 - k] < level_depth[n] for n in eachindex(i), k in eachindex(centres)])

    return SectionBox(
        regular_axis(i, Float64.(ds["model_longitude"][:])),
        regular_axis(j, Float64.(ds["model_latitude"][:])),
        -reverse(centres),
        columns,
        Float64.(ds["model_water_depth"][:]),
        wet,
    )
end

"""
    widen_box(box, sides, longitude, latitude)

`box` with columns of land added on each of `sides` (`:west`, `:east`, `:south`, `:north`) until its
cell centres reach past `longitude` and `latitude`, each a `(low, high)` tuple. A section has no
station on land, so a box whose edge columns are all land ends at its last water column.
"""
function widen_box(box::SectionBox, sides, longitude, latitude)
    west, east = cells_past(box.longitude, longitude, :west in sides, :east in sides)
    south, north = cells_past(box.latitude, latitude, :south in sides, :north in sides)
    return SectionBox(
        extend_axis(box.longitude, west, east),
        extend_axis(box.latitude, south, north),
        box.depths,
        [column + CartesianIndex(west, south) for column in box.columns],
        box.water_depth,
        box.wet,
    )
end

# The cells a regular `axis` needs below and above to reach strictly past `domain`, on the ends asked for.
function cells_past(axis, domain, low, high)
    spacing = axis[2] - axis[1]
    below = low ? max(0, floor(Int, (axis[1] - domain[1]) / spacing) + 1) : 0
    above = high ? max(0, floor(Int, (domain[2] - axis[end]) / spacing) + 1) : 0
    return below, above
end

function extend_axis(axis, below, above)
    spacing = axis[2] - axis[1]
    return [axis[1] .- (below:-1:1) .* spacing; axis; axis[end] .+ (1:above) .* spacing]
end

"""
    box_profiles(box, values)

Scatter a section variable, `(station, level, time)` with levels bottom first, into an `(X, Y,
depth, time)` array over `box`, surface first, `NaN` outside the water.
"""
function box_profiles(box::SectionBox, values)
    levels, records = size(values, 2), size(values, 3)
    output = fill(NaN32, length(box.longitude), length(box.latitude), levels, records)
    for (n, column) in enumerate(box.columns), k = 1:levels
        box.wet[n, k] || continue
        output[column, k, :] .= values[n, levels + 1 - k, :]
    end
    return output
end

"""
    box_surface(box, values)

Scatter a section variable with one value per column, `(station, time)`, into an `(X, Y, time)`
array over `box`, `NaN` outside the water.
"""
function box_surface(box::SectionBox, values)
    output = fill(NaN32, length(box.longitude), length(box.latitude), size(values, 2))
    for (n, column) in enumerate(box.columns)
        output[column, :] .= values[n, :]
    end
    return output
end

"""
    box_water_depth(box)

Each column's water depth over `box`, `NaN` where the box has no station.
"""
function box_water_depth(box::SectionBox)
    output = fill(NaN, length(box.longitude), length(box.latitude))
    for (n, column) in enumerate(box.columns)
        output[column] = box.water_depth[n]
    end
    return output
end

"""
    snapshot_record(filepaths, date)

`(filepath, index)` of the snapshot record nearest `date` among `filepaths`, which must lie within
half the writer's `interval` of it. A snapshot is written at the first step at or after its time, so
an adaptive time step puts it slightly late.
"""
function snapshot_record(filepaths, date)
    best = nothing
    for filepath in filepaths
        NCDataset(filepath) do ds
            start = results_start_date(ds)
            interval = Float64(ds.attrib["interval"])
            for (index, seconds) in enumerate(ds["time"][:])
                offset = abs(Millisecond(round(Int, 1000 * seconds)) + start - date)
                offset <= Millisecond(round(Int, 500 * interval)) || continue
                (isnothing(best) || offset < best[3]) && (best = (filepath, index, offset))
            end
        end
    end
    isnothing(best) && error("No snapshot record within half an interval of $date in $(join(filepaths, ", ")).")
    return best[1], best[2]
end

"""
    snapshot_box(ds, longitude, latitude)

The index ranges of a snapshot file's cell centres inside `longitude` and `latitude` (each a
`(low, high)` tuple), and those centres.
"""
function snapshot_box(ds, longitude, latitude)
    λ, φ = Float64.(ds["λ_caa"][:]), Float64.(ds["φ_aca"][:])
    is = findall(value -> longitude[1] <= value <= longitude[2], λ)
    js = findall(value -> latitude[1] <= value <= latitude[2], φ)
    (isempty(is) || isempty(js)) &&
        error("The snapshot grid has no cell centre in longitude $longitude, latitude $latitude.")
    return first(is):last(is), first(js):last(js), λ[first(is):last(is)], φ[first(js):last(js)]
end

"""
    snapshot_profiles(ds, name, is, js, index)

`name` at record `index` over `is` × `js`, as `(X, Y, depth)` surface first, `NaN` where the cell is
not water. A velocity on cell faces is averaged to the centres, as a `StationWriter` does, so a
closed face halves it rather than hiding it.
"""
function snapshot_profiles(ds, name, is, js, index)
    dry = ds["peripheral_nodes_ccc"][is, js, :] .!= 0
    values = if name == "u"
        raw = Float32.(ds[name][first(is):last(is)+1, js, :, index])
        (raw[1:end-1, :, :] .+ raw[2:end, :, :]) ./ 2
    elseif name == "v"
        raw = Float32.(ds[name][is, first(js):last(js)+1, :, index])
        (raw[:, 1:end-1, :] .+ raw[:, 2:end, :]) ./ 2
    else
        Float32.(ds[name][is, js, :, index])
    end
    values[dry] .= NaN32
    return reverse(values; dims = 3)
end

"""
    snapshot_depths(ds)

A snapshot file's level centres, positive down, surface first.
"""
snapshot_depths(ds) = -reverse(Float64.(ds["z_aac"][:]))

end # module
