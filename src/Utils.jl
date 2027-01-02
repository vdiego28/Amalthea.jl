module Utils
import Dates
import FFTW
import Logging
import LibGit2
import FileWatching.Pidfile: mkpidlock
import HDF5
import Amalthea: settings
import Printf: @sprintf
import Scratch: get_scratch!, clear_scratchspaces!
import Amalthea

subzero = '\u2080'
subscript(digit::Char) = string(Char(codepoint(subzero)+parse(Int, digit)))
subscript(num::AbstractString) = prod(subscript(chi) for chi in num)
subscript(num::Int) = num >= 0 ? subscript(string(num)) : "₋"*subscript(string(abs(num)))

unsubscript(digit::Char) = string(codepoint(digit)-codepoint(subzero))
unsubscript(num::AbstractString) = prod(unsubscript(chi) for chi in num)

function git_commit()
    try
        repo = LibGit2.GitRepo(lunadir())
        commit = string(LibGit2.GitHash(LibGit2.head(repo)))
        LibGit2.isdirty(repo) && (commit *= " (dirty)")
        return commit
    catch
        "unavailable (Amalthea is not checkout out for development)"
    end
end

function git_branch()
    try
        repo = LibGit2.GitRepo(lunadir())
        n = string(LibGit2.name(LibGit2.head(repo)))
        branch = split(n, "/")[end]
        return branch
    catch
        "unavailable (Amalthea is not checkout out for development)"
    end
end

srcdir() = dirname(@__FILE__)

lunadir() = dirname(srcdir())

datadir() = joinpath(srcdir(), "data")

cachedir() = get_scratch!(Amalthea, "lunacache")

clear_cache() = clear_scratchspaces!(Amalthea)

function sourcecode(; commit=git_commit())
    src = dirname(@__FILE__)
    luna = dirname(src)
    out = IOBuffer()
    print(out, "#= Date: ", Dates.now(), "\ngit branch: ", git_branch(),
          "\ngit commit: ", commit, "\nhostname: ", gethostname(), "\n=#")
    for folder in (src, luna)
        for obj in readdir(folder)
            if isfile(joinpath(folder, obj))
                if split(obj, ".")[end] in ("md", "jl", "txt", "toml") # avoid binary files
                    print(out, "\n#========", obj, "========#\n\n")
                    write(out, read(joinpath(folder, obj)))
                end
            end
        end
    end
    return String(take!(out))
end

function FFTWthreads()
    if Threads.nthreads() == 1
        1
    else
        settings["fftw_threads"] == 0 ? 4*Threads.nthreads() : settings["fftw_threads"]
    end
end

function loadFFTwisdom()
    FFTW.set_num_threads(FFTWthreads())
    fpath = joinpath(cachedir(), "FFTWcache_$(FFTWthreads())threads")
    lockpath = joinpath(cachedir(), "FFTWlock")
    isdir(cachedir()) || mkpath(cachedir())
    if isfile(fpath)
        Logging.@info("Found FFTW wisdom at $fpath")
        mkpidlock(lockpath; stale_age=600) do
            FFTW.import_wisdom(fpath)
        end
    else
        Logging.@info("No FFTW wisdom found")
    end
end

function saveFFTwisdom()
    fpath = joinpath(cachedir(), "FFTWcache_$(FFTWthreads())threads")
    lockpath = joinpath(cachedir(), "FFTWlock")
    mkpidlock(lockpath; stale_age=600) do
        isfile(fpath) && rm(fpath)
        isdir(cachedir()) || mkpath(cachedir())
        FFTW.export_wisdom(fpath)
    end
    Logging.@info("FFTW wisdom saved to $fpath")
end

# Stage the new dataset before moving the old link. In particular, a type
# conversion failure must leave the original data available to a resumed run.
function _replace_h5_dataset(file, path, value)
    tmp = string(gensym(:dataset))
    backup = tmp * "_old"
    while haskey(file, tmp) || haskey(file, backup)
        tmp = string(gensym(:dataset))
        backup = tmp * "_old"
    end
    try
        file[tmp] = value
        HDF5.move_link(file, path, backup)
        try
            HDF5.move_link(file, tmp, path)
        catch
            HDF5.move_link(file, backup, path)
            rethrow()
        end
        HDF5.delete_object(file, backup)
    finally
        haskey(file, tmp) && HDF5.delete_object(file, tmp)
    end
end

# Validate the entire request before mutating the file. Treat a nested
# dictionary and a slash-separated path as the same HDF5 hierarchy.
function _write_h5_dict(file, fpath, d; force=false, warn_duplicate=false)
    groups = String[]
    leaves = Dict{String, Any}()
    function collect_paths(parent, key::AbstractString, value)
        parts = split(key, '/'; keepempty=false)
        isempty(parts) && throw(ArgumentError("Empty HDF5 key"))
        path = parent
        for (i, part) in enumerate(parts)
            part in (".", "..") && throw(ArgumentError("Invalid HDF5 key $key"))
            path = isempty(path) ? String(part) : "$path/$part"
            if i < length(parts) || value isa AbstractDict
                path in groups || push!(groups, path)
            end
        end
        if value isa AbstractDict
            for (child, item) in pairs(value)
                collect_paths(path, child, item)
            end
        else
            haskey(leaves, path) && throw(ArgumentError("Repeated dataset $path"))
            leaves[path] = value
        end
    end
    for (key, value) in pairs(d)
        collect_paths("", key, value)
    end
    for path in groups
        haskey(leaves, path) && throw(ArgumentError("$path is both a group and a dataset"))
        haskey(file, path) || continue
        obj = file[path]
        close(obj)
        obj isa HDF5.Group || throw(ArgumentError("Expected a group at $path in $fpath"))
    end
    for path in keys(leaves)
        haskey(file, path) || continue
        obj = file[path]
        close(obj)
        obj isa HDF5.Dataset || throw(ArgumentError("Cannot replace group $path in $fpath"))
        if !force
            msg = "Dataset $path exists in $fpath. Set force=true to overwrite."
            warn_duplicate || error(msg)
            Logging.@warn msg
            return nothing
        end
    end

    for path in groups
        haskey(file, path) || close(HDF5.create_group(file, path))
    end
    for (path, value) in leaves
        value isa BitArray && (value = Array(value))
        isnothing(value) && (value = Float64[])
        if haskey(file, path)
            _replace_h5_dataset(file, path, value)
        else
            file[path] = value
        end
    end
    return nothing
end

function save_dict_h5(fpath, d; force=false, rmold=false)
    HDF5.h5open(fpath, rmold ? "w" : "cw") do file
        _write_h5_dict(file, fpath, d; force)
    end
end

function save_dict_h5(fpath, t::NamedTuple; kwargs...)
    d = Dict{String, Any}()
    for (k, v) in pairs(t)
        d[string(k)] = v
    end
    save_dict_h5(fpath, d; kwargs...)
end

function load_dict_h5(fpath)
    isfile(fpath) || error("Error loading file $fpath: file does not exist")

    function h52dict(x::HDF5.Dataset)
        return read(x)
    end

    function h52dict(x::Union{HDF5.Group, HDF5.File})
        dd = Dict{String, Any}()
        for n in keys(x)
            dd[n] = h52dict(x[n])
        end
        return dd
    end

    d = HDF5.h5open(fpath) do file
        h52dict(file)
    end
end

function format_elapsed(ms::Dates.Millisecond)
    stot = Dates.value(ms)/1000 # total seconds
    seconds = stot % 60
    stot -= seconds
    mtot = stot ÷ 60
    minutes = mtot % 60
    mtot -= minutes
    hours = mtot ÷ 60
    out = @sprintf("%.3f seconds", seconds)
    minstr = abs(minutes) == 1 ? "minute" : "minutes"
    hrstr = abs(hours) == 1 ? "hour" : "hours"
    if abs(hours) > 0
        out = @sprintf("%d %s, ", minutes, minstr) * out
        out = @sprintf("%d %s, ", hours, hrstr) * out
    elseif abs(minutes) > 0
        out = @sprintf("%d %s, ", minutes, minstr) * out
    end
    out
end

end
