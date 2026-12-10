# The two places the OISST Explorer needs Zarr: opening the native store (`open_store`) and making one (`write_store`). Loaded when Zarr is: `using Zarr`.
# Everything else of the native reader (cells, series, regions) and the choice of days and the manifest text (`plan_days`, `manifest_text`) are in
# Climatology.OISSTExplorer.OISSTNative and do not need Zarr.
# Experimental (0.x). The body of `open_store` is unchanged from oisst_native_series.jl
module ClimatologyZarrExt

using Dates, Zarr
import Climatology
import Climatology.OISSTExplorer.OISSTNative: open_store, write_store, verify_store, Store, STORE_NAME, NLON, NLAT   # the stubs (their methods are below) and what the bodies read
import Climatology.OISSTExplorer.OISSTNative: MANIFEST_NAME, plan_days, manifest_text, check_store_dir, check_source_day

function open_store(dir::AbstractString)
    isdir(dir) || error("Native OISST Zarr folder not found: $dir")
    zpath = joinpath(dir, STORE_NAME)
    isdir(zpath) || error("Zarr store not found: $zpath")
    isfile(joinpath(zpath, "_SUCCESS")) || error("Zarr store has no _SUCCESS marker (may be incomplete): $zpath")
    mpath = joinpath(dir, "manifest.csv")
    isfile(mpath) || error("manifest.csv not found next to the store (time axis unknown): $mpath")

    lines = readlines(mpath)
    (!isempty(lines) && startswith(lines[1], "time_index,date,filename,is_preliminary")) ||
        error("Unexpected manifest header in $mpath")
    rows = [split(l, ',') for l in lines[2:end] if !isempty(strip(l))]
    all(length(r) == 4 for r in rows) || error("Malformed manifest row in $mpath")
    [parse(Int, r[1]) for r in rows] == 1:length(rows) || error("Manifest time_index is not 1..N in $mpath")
    dates = [Date(r[2]) for r in rows]
    (issorted(dates) && allunique(dates)) || error("Manifest dates are not strictly increasing in $mpath")
    prelim = [r[4] == "true" for r in rows]

    z = Zarr.zopen(zpath, "r")
    eltype(z) == Int16 || error("Expected raw Int16 store, found $(eltype(z))")
    size(z) == (NLON, NLAT, length(dates)) ||
        error("Store size $(size(z)) does not match (1440, 720, $(length(dates))) from the manifest")
    return Store(String(dir), z, dates, prelim, Dict{Tuple{Int,Int},Vector{Float32}}())
end

const TIME_CHUNK = 30       # the store's chunks are (30, 30, 30); the array is written in blocks of this many days (about 62 MB of raw Int16)

# One daily file -> (raw, fill, scale, offset), through Climatology.read_Dataset (the NCDatasets extension). The raw packed values, not the decoded ones.
function default_read_day(path)
    ds = Climatology.read_Dataset(path, "r")
    try
        v = ds["sst"].var
        size(v) == (NLON, NLAT, 1, 1) || throw(ArgumentError("expected sst of size ($NLON, $NLAT, 1, 1), found $(size(v))"))
        return (raw = Array(v[:, :, 1, 1]), fill = v.attrib["_FillValue"], scale = v.attrib["scale_factor"], offset = v.attrib["add_offset"])
    finally
        close(ds)
    end
end

function read_checked(read_day, file)
    try
        r = read_day(file)
        check_source_day(r)
        return r.raw
    catch e
        e isa ArgumentError && throw(ArgumentError("$(basename(file)): $(e.msg)"))
        rethrow()
    end
end

function need_reader(read_day)
    if read_day === default_read_day && !hasmethod(Climatology.read_Dataset, Tuple{String,String})
        error("reading the daily files needs NCDatasets: load it first (`using NCDatasets`), or pass `read_day`")
    end
    return nothing
end

function write_store(; data_path::AbstractString, store_dir::AbstractString, start::Date = Date(1982, 1, 1), stop::Union{Date,Nothing} = nothing,
                     verbose::Bool = true, verify::Bool = true, read_day = default_read_day)
    plan = plan_days(data_path; start, stop)
    nt = length(plan.dates)
    check_store_dir(store_dir, data_path)
    need_reader(read_day)
    first_day = read_checked(read_day, plan.files[1])      # a wrong kind of file stops the run before anything is created
    store_dir = abspath(store_dir)
    final = joinpath(store_dir, STORE_NAME); partial = final * ".partial"
    mkpath(store_dir)
    verbose && println("Writing $nt days, $(first(plan.dates)) to $(last(plan.dates)) ($(count(plan.preliminary)) preliminary, $(length(plan.gaps)) missing days) to $store_dir")
    attrs = Dict{String,Any}("scale_factor" => Float64(Climatology.OISSTExplorer.OISSTNative.SCALE), "add_offset" => 0.0,
                             "_FillValue" => Int(Climatology.OISSTExplorer.OISSTNative.RAW_FILL), "units" => "Celsius",
                             "comment" => "raw packed Int16 daily OISST v2.1 sst; the time axis is manifest.csv; written by Climatology.jl $(pkgversion(Climatology))")
    try
        z = Zarr.zcreate(Int16, NLON, NLAT, nt; path = partial, chunks = (TIME_CHUNK, TIME_CHUNK, TIME_CHUNK), zarr_format = 2,
                         compressor = Zarr.BloscCompressor(blocksize = 0, clevel = 5, cname = "lz4", shuffle = 1),
                         fill_value = nothing, dimension_separator = '.', attrs = attrs)
        for t0 in 1:TIME_CHUNK:nt
            t1 = min(t0 + TIME_CHUNK - 1, nt)
            block = Array{Int16}(undef, NLON, NLAT, t1 - t0 + 1)
            for t in t0:t1
                block[:, :, t - t0 + 1] = (t == 1 ? first_day : read_checked(read_day, plan.files[t]))
            end
            z[:, :, t0:t1] = block
            verbose && (t0 == 1 || t1 == nt || (t1 % 500) < TIME_CHUNK) && println("Wrote through $(plan.dates[t1]) ($t1 / $nt)")
        end
    catch
        @warn "The store is unfinished; it is left as it is (nothing is deleted) and open_store refuses it. Use a new folder to try again." partial
        rethrow()
    end
    write(joinpath(partial, "_SUCCESS"), "complete\n")
    mv(partial, final)
    mpath = joinpath(store_dir, MANIFEST_NAME)
    write(mpath * ".tmp", manifest_text(plan)); mv(mpath * ".tmp", mpath)       # last: a folder without a manifest is not a store
    bytes = sum(filesize(joinpath(r, f)) for (r, _, fs) in walkdir(final) for f in fs)
    compared = 0
    if verify
        v = verify_store(store_dir; data_path, read_day)
        if !v.ok
            mv(joinpath(final, "_SUCCESS"), joinpath(final, "_FAILED_CHECK"))      # open_store now refuses the store; nothing is deleted
            shown = join(first(v.problems, 5), "\n  ") * (length(v.problems) > 5 ? "\n  ... and $(length(v.problems) - 5) more" : "")
            error("the store written to $store_dir did not pass the check against the source files; its _SUCCESS marker was renamed to _FAILED_CHECK, so open_store refuses it (nothing was deleted):\n  " * shown)
        end
        compared = v.compared
        verbose && println("Checked against the source files: $compared days equal.")
    end
    return (store_path = final, manifest_path = mpath, ndays = nt, first = first(plan.dates), last = last(plan.dates),
            gaps = plan.gaps, preliminary = count(plan.preliminary), bytes = bytes, verified = verify, compared = compared)
end

const SOURCE_NAME = r"^oisst-avhrr-v02r01\.(\d{8})(_preliminary)?\.nc$"

# The file-name column of manifest.csv (open_store has already checked the format).
manifest_files(dir) = [String(split(l, ',')[3]) for l in readlines(joinpath(dir, MANIFEST_NAME))[2:end] if !isempty(strip(l))]

# `n` day positions of 1:nt, evenly spaced, always with the first and the last day.
sample_days(nt::Integer, n::Integer) = unique(round.(Int, range(1, nt; length = clamp(n, 2, max(nt, 2)))))

function verify_store(store_dir::AbstractString; data_path::Union{AbstractString,Nothing} = nothing, days::Integer = 20, all_days::Bool = false, read_day = default_read_day)
    problems = String[]
    result(s, compared) = (ok = isempty(problems), problems = problems, ndays = s === nothing ? 0 : length(s.dates), compared = compared, structure_only = data_path === nothing)
    s = try
        open_store(store_dir)
    catch e
        e isa InterruptException && rethrow()
        push!(problems, "open_store: " * (e isa ErrorException ? e.msg : sprint(showerror, e)))
        return result(nothing, 0)
    end
    nt = length(s.dates)
    chunks = try Tuple(s.array.metadata.chunks) catch; nothing end
    chunks == (30, 30, 30) || push!(problems, "chunks are $chunks, expected (30, 30, 30)")
    files = manifest_files(store_dir)
    for k in 1:nt
        m = match(SOURCE_NAME, files[k])
        if m === nothing
            push!(problems, "manifest row $k: $(files[k]) is not a daily OISST file name")
        else
            Date(m.captures[1], dateformat"yyyymmdd") == s.dates[k] || push!(problems, "manifest row $k: the date $(s.dates[k]) does not match the file name $(files[k])")
            (m.captures[2] !== nothing) == s.prelim[k] || push!(problems, "manifest row $k: the preliminary flag does not match the file name $(files[k])")
        end
    end
    data_path === nothing && return result(s, 0)
    isdir(data_path) || (push!(problems, "OISST data folder not found: $data_path"); return result(s, 0))
    need_reader(read_day)
    compared = 0
    for t in (all_days ? (1:nt) : sample_days(nt, days))
        src = joinpath(data_path, Dates.format(s.dates[t], "yyyymm"), files[t])
        isfile(src) || (push!(problems, "day $(s.dates[t]) (time index $t): the source file $(files[t]) is not in $data_path"); continue)
        try
            raw = read_checked(read_day, src)
            stored = Array(s.array[:, :, t])
            bad = findall(stored .!= raw)
            isempty(bad) ? (compared += 1) :
                push!(problems, "day $(s.dates[t]) (time index $t): $(length(bad)) of $(length(raw)) cells differ from $(files[t]); first at $(Tuple(first(bad)))")
        catch e
            e isa InterruptException && rethrow()
            push!(problems, "day $(s.dates[t]) (time index $t): " * (e isa ArgumentError ? e.msg : sprint(showerror, e)))
        end
    end
    return result(s, compared)
end

end
