"""
What a file was made from: the settings of a setup's components as `name => text` pairs, stored in
each prepared file so that a run can refuse one the setup no longer describes, and written beside
each run's results.
"""
module Provenance

using Dates: Dates
using NCDatasets: NCDataset

"""
The global attribute of a prepared file that holds its settings, one `name = value` per line.
"""
const SETTINGS_ATTRIBUTE = "fjordsim_settings"

# Fewer digits than a `Float64` holds, because the last ones of a computed setting, such as a
# stretched `z_faces`, can differ between the processor that prepared a file and the one that runs.
const SETTING_DIGITS = 10

# Beyond these a value is named by its type and size alone.
const MAX_SETTING_ELEMENTS = 1000
const MAX_SETTING_DEPTH = 12

# How many changed settings an error lists for each file.
const MAX_REPORTED_SETTINGS = 5

"""
The fields of the dataset configs that say where a file is, where its data come from or what
interpolates it, and the period, which `validate_time_coverage` checks against the file itself.
"""
const COMMON_UNRECORDED_FIELDS = (
    :data_root,
    :output_directory,
    :output_file,
    :plot_file,
    :architecture,
    :catalog_url,
    :opendap_url,
    :start_date,
    :stop_date,
)

"""
    unrecorded_fields(config)

The fields of `config` that do not change what a prepared file holds, as a tuple of `Symbol`s.
Changing one does not make the file outdated. Defaults to `COMMON_UNRECORDED_FIELDS`; a config with
more of them, such as a cache switch or a field a step fills in, returns those too.
"""
unrecorded_fields(config) = COMMON_UNRECORDED_FIELDS

"""
    secret_fields(config)

The fields of `config` that are never written anywhere, as a tuple of `Symbol`s. Defaults to
`(:api_key,)`.
"""
secret_fields(config) = (:api_key,)

"""
    settings(name, component; complete = false)

The settings of `component` as `name => text` pairs, a nested one named by its path
(`"grid.z_faces"`). A struct is its type's name followed by its fields.

By default these are the settings that decide what a prepared file holds: `unrecorded_fields` are
left out, and an absolute path is its last part alone, since the same data lie elsewhere on another
machine. With `complete = true` only `secret_fields` are left out.
"""
function settings(name, component; complete = false)
    found = Pair{String,String}[]
    add_settings!(found, String(name), component, complete, 0)
    return found
end

function add_settings!(found, name, value, complete, depth)
    text = setting_text(value, complete)
    if !isnothing(text)
        push!(found, name => text)
    elseif depth >= MAX_SETTING_DEPTH
        push!(found, name => string(nameof(typeof(value))))
    else
        add_nested_settings!(found, name, value, complete, depth + 1)
    end
    return found
end

"""
    setting_text(value, complete)

`value` as one line of text, or `nothing` for one made of named parts.
"""
setting_text(value, complete) = nothing
setting_text(
    value::Union{Nothing,Missing,Number,Symbol,Enum,Regex,VersionNumber,Dates.AbstractTime,Dates.DateFormat},
    complete,
) = string(value)
setting_text(value::AbstractFloat, complete) = string(round(value; sigdigits = SETTING_DIGITS))
setting_text(value::AbstractString, complete) =
    repr(!complete && isabspath(value) ? basename(rstrip(value, '/')) : String(value))
setting_text(value::Type, complete) = value isa Union ? string(value) : string(nameof(value))

function setting_text(value::Function, complete)
    name = string(nameof(value))
    return startswith(name, '#') ? "anonymous function" : name
end

function setting_text(values::Union{Tuple,AbstractArray}, complete)
    length(values) > MAX_SETTING_ELEMENTS && return "$(nameof(typeof(values))) of size $(size(values))"
    texts = [setting_text(value, complete) for value in values]
    any(isnothing, texts) && return nothing
    return "[" * join(texts, ", ") * "]"
end

"""
    add_nested_settings!(found, name, value, complete, depth)

Add a line for `value` itself, which changes when a part is added or removed, and the settings of
each of its parts.
"""
function add_nested_settings!(found, name, values::Union{Tuple,AbstractArray}, complete, depth)
    push!(found, name => "$(length(values)) elements")
    for (index, value) in enumerate(values)
        add_settings!(found, "$name[$index]", value, complete, depth)
    end
    return found
end

function add_nested_settings!(found, name, values::Union{NamedTuple,AbstractDict}, complete, depth)
    parts = sort!([string(key) => value for (key, value) in pairs(values)]; by = first)
    push!(found, name => "(" * join(first.(parts), ", ") * ")")
    for (key, value) in parts
        add_settings!(found, "$name.$key", value, complete, depth)
    end
    return found
end

function add_nested_settings!(found, name, value, complete, depth)
    push!(found, name => string(nameof(typeof(value))))
    omitted = complete ? secret_fields(value) : (secret_fields(value)..., unrecorded_fields(value)...)
    for field in fieldnames(typeof(value))
        field in omitted || !isdefined(value, field) ||
            add_settings!(found, "$name.$field", getfield(value, field), complete, depth)
    end
    return found
end

"""
    dataset_settings(upstream, config)

The settings a dataset's prepared file is made from: `upstream`, those of what the step reads
besides the dataset, and the dataset config's own.

A step that reads the processed bathymetry passes the settings stored in that file rather than the
setup's, so a file made from an outdated bathymetry is still recognised after the bathymetry is
prepared again.
"""
dataset_settings(upstream, config) = [upstream; settings("dataset", config)]

"""
    record_settings(filepath, settings)

Store `settings` in the prepared NetCDF file `filepath`. A prepare step does this last, so a file it
did not finish has none.
"""
function record_settings(filepath, settings)
    NCDataset(filepath, "a") do ds
        ds.attrib[SETTINGS_ATTRIBUTE] = join(("$name = $text" for (name, text) in settings), '\n')
    end
    return filepath
end

"""
    stored_settings(filepath)

The settings `record_settings` stored in `filepath`, empty for a file with none.
"""
function stored_settings(filepath)
    text = NCDataset(ds -> get(ds.attrib, SETTINGS_ATTRIBUTE, ""), filepath)
    return Pair{String,String}[Pair(split(line, " = "; limit = 2)...) for line in eachsplit(text, '\n'; keepempty = false)]
end

"""
    validate_prepared_files(files)

Refuse prepared files whose stored settings differ from the setup's. `files` are named tuples
`(; step, filepath, settings)`: the step that writes the file and the settings it should have, in
the order the steps run. A file that does not exist is skipped.

A setting only one side has cannot be compared: the file is older than the record or than the
setting. That is a warning.
"""
function validate_prepared_files(files)
    outdated, unchecked = String[], String[]
    steps = String[]

    for (; step, filepath, settings) in files
        isfile(filepath) || continue
        stored = Dict(stored_settings(filepath))
        changed = [(name, text) for (name, text) in settings if get(stored, name, text) != text]

        if !isempty(changed)
            push!(steps, step)
            push!(outdated, "  $filepath")
            for (name, text) in first(changed, MAX_REPORTED_SETTINGS)
                push!(outdated, "    $name: prepared with $(stored[name]), the setup has $text")
            end
            rest = length(changed) - MAX_REPORTED_SETTINGS
            rest > 0 && push!(outdated, "    and $rest more")
        elseif Set(first.(settings)) != keys(stored)
            push!(unchecked, "$filepath ($step)")
        end
    end

    isempty(unchecked) || @warn "These prepared files do not store every setting they were made " *
                                "with, so they cannot be checked against the setup. Re-running " *
                                "the step named beside each stores them: " * join(unchecked, ", ")
    isempty(outdated) || throw(
        ArgumentError(
            "These prepared files were made with other settings than the setup has:\n" *
            join(outdated, '\n') * "\nRe-run, in this order: $(join(steps, ", ")).",
        ),
    )

    return nothing
end

"""
    package_commit()

The git commit of the FjordSim source in use, saying so when the working tree has uncommitted
changes. A container image has no repository and states its commit in `FJORDSIM_COMMIT`. `"unknown"`
where neither is there.
"""
function package_commit()
    directory = pkgdir(@__MODULE__)
    git(arguments...) = readchomp(pipeline(ignorestatus(`git -C $directory $arguments`); stderr = devnull))

    # Only the package's own repository: one further up holds other files.
    if ispath(joinpath(directory, ".git")) && !isnothing(Sys.which("git"))
        commit = git("rev-parse", "HEAD")
        isempty(commit) || return commit * (isempty(git("status", "--porcelain")) ? "" : " with uncommitted changes")
    end

    commit = get(ENV, "FJORDSIM_COMMIT", "")
    return isempty(commit) ? "unknown" : commit
end

"""
    write_setup_record(filepath, config)

Write the setup `config` to the text file `filepath`: the FjordSim version and commit, the Julia
version, and the name and value of every field but the `secret_fields`.

A function is written by its name, so its body is in the commit and the setup file alone.
"""
function write_setup_record(filepath, config)
    open(filepath, "w") do io
        println(io, "FjordSim ", pkgversion(@__MODULE__), ", commit ", package_commit())
        println(io, "Julia ", VERSION, "\n")
        for (name, text) in settings("setup", config; complete = true)
            println(io, name, " = ", text)
        end
    end
    return filepath
end

end # module Provenance
