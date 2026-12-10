# Native 0.25° OISST point series from the full-record Zarr store (read only).
#
# Data access and decoding only: no figure or widget logic lives here.
# Store layout (validated by dev/validate_native_zarr.jl against the source NetCDF files):
#   <dir>/manifest.csv          time_index,date,filename,is_preliminary   (defines the time axis)
#   <dir>/sst_30x30x30.zarr     raw Int16, Julia order (lon, lat, time) = (1440, 720, ntime), chunks (30,30,30)
#   <dir>/sst_30x30x30.zarr/_SUCCESS
# The time axis is NEVER derived from calendar arithmetic: it is the manifest's `date` column.
module OISSTNative

using Dates
import ...Climatology: SST_FILES   # three dots: OISSTNative -> OISSTExplorer -> Climatology (the package being loaded)

const NLON, NLAT = 1440, 720
const DEG = 0.25
const LON0, LAT0 = 0.125, -89.875     # centre of cell (1, 1), degrees east / north
# Decoding constants of the source files (raw attributes of `sst`: scale_factor=0.01, add_offset=0.0,
# _FillValue=-999, units degC); the store holds the raw packed Int16 values.
const RAW_FILL = Int16(-999)
const SCALE, OFFSET = 0.01, 0.0
const STORE_NAME = "sst_30x30x30.zarr"

struct Store
    dir::String
    array::Any
    dates::Vector{Date}
    prelim::Vector{Bool}
    cache::Dict{Tuple{Int,Int},Vector{Float32}}
end

struct Cell
    i::Int
    j::Int
    lon::Float64    # cell centre, °E in [0, 360)
    lat::Float64    # cell centre, °N
end

"""
    open_store(dir) -> Store

Open `dir/sst_30x30x30.zarr` read only and check it against `dir/manifest.csv`.
Throws an `ErrorException` with a readable message when anything does not match. Needs Zarr: load it first (`using Zarr`);
its method lives in the extension `ClimatologyZarrExt`. The rest of this module (cells, series, regions) does not need Zarr.
"""
function open_store end   # the method is in ClimatologyZarrExt (loaded with Zarr): the one place that needs Zarr

"""
    cell_at(lon, lat) -> Cell

Nearest native cell: longitude wrapped into [0, 360), latitude in [-90, 90] (else `ArgumentError`).
"""
function cell_at(lon::Real, lat::Real)
    (isfinite(lon) && isfinite(lat)) || throw(ArgumentError("longitude and latitude must be finite"))
    -90 <= lat <= 90 || throw(ArgumentError("latitude must be between -90 and 90 (got $lat)"))
    i = mod(round(Int, (mod(lon, 360) - LON0) / DEG), NLON) + 1
    j = clamp(round(Int, (lat - LAT0) / DEG) + 1, 1, NLAT)
    return Cell(i, j, LON0 + DEG * (i - 1), LAT0 + DEG * (j - 1))
end

decode(r::Int16) = r == RAW_FILL ? NaN32 : Float32(r * SCALE + OFFSET)

"""
    series(store, cell) -> Vector{Float32}

Full-record decoded SST (degC) of one native cell, one value per manifest date; `NaN` where the
raw value is the fill code. Results are cached per cell.
"""
function series(s::Store, c::Cell)
    get!(s.cache, (c.i, c.j)) do
        decode.(Array(s.array[c.i, c.j, :]))
    end
end

"""
    time_index(store, date) -> Union{Int,Nothing}

Position of `date` on the store's time axis (the manifest dates), or `nothing` if the day is not in the store.
"""
function time_index(s::Store, d::Date)
    k = searchsortedfirst(s.dates, d)
    return (k <= length(s.dates) && s.dates[k] == d) ? k : nothing
end

"""
    map_day(store, t) -> Matrix{Float32}

Decoded global SST (degC) of time index `t`, `(1440, 720)` = (lon, lat); `NaN` where the raw value is the fill
code. Not cached (a day is 4 MB as Float32); the caller keeps what it needs.
"""
function map_day(s::Store, t::Integer)
    1 <= t <= length(s.dates) || throw(ArgumentError("time index $t outside 1:$(length(s.dates))"))
    decode.(Array(s.array[:, :, t]))
end

# ---- Regional series (fixed mask) -------------------------------------------------------------------------

"""
    region_bbox(mask) -> (I, J)

Index ranges of the bounding box of the `true` cells of a `(1440, 720)` mask (lon, lat). Throws `ArgumentError` for a
mask of the wrong size or with no `true` cell.
"""
function region_bbox(mask::AbstractMatrix{Bool})
    size(mask) == (NLON, NLAT) || throw(ArgumentError("mask must be $(NLON)×$(NLAT), got $(size(mask))"))
    ii = findall(vec(any(mask; dims = 2))); jj = findall(vec(any(mask; dims = 1)))
    (isempty(ii) || isempty(jj)) && throw(ArgumentError("the mask has no cell"))
    return first(ii):last(ii), first(jj):last(jj)
end

"""
    region_mean(A, I, J, msub, w, nt; block = 360, progress = nothing) -> (sst, n_valid)

Daily mean of the raw Int16 array `A[I, J, 1:nt]` over the cells where `msub` (size `(length(I), length(J))`) is true,
weighted by `w[j]` (one weight per column of `J`; cos(latitude) in the explorer) and decoded to degC. Cells with the
fill code are left out of the sum and of the weights, per day. `n_valid[t]` counts the cells used on day `t`; `sst[t]` is
`NaN` when it is 0. The array is read in blocks of `block` days (one bounding-box read per block, so every chunk is
decoded once per block), and `progress(fraction)` is called after each block, followed by a `yield()`.
"""
function region_mean(A, I, J, msub, w, nt::Integer; block::Integer = 360, progress = nothing)
    size(msub) == (length(I), length(J)) || throw(DimensionMismatch("mask $(size(msub)) does not match $(length(I))×$(length(J))"))
    length(w) == length(J) || throw(DimensionMismatch("one weight per latitude column is needed"))
    cart = findall(msub); isempty(cart) && throw(ArgumentError("the mask has no cell"))
    lin = LinearIndices(msub)[cart]; wc = Float64[w[c[2]] for c in cart]
    npix = length(I) * length(J)
    sst = fill(NaN, nt); nv = zeros(Int, nt)
    for t0 in 1:block:nt
        tr = t0:min(t0 + block - 1, nt)
        flat = reshape(Array(A[I, J, tr]), npix, length(tr))
        @inbounds for (k, t) in enumerate(tr)
            num = 0.0; den = 0.0; n = 0
            for q in eachindex(lin)
                r = flat[lin[q], k]
                r == RAW_FILL && continue
                num += wc[q] * r; den += wc[q]; n += 1
            end
            nv[t] = n
            n > 0 && (sst[t] = (num / den) * SCALE + OFFSET)
        end
        progress === nothing || progress(last(tr) / nt)
        yield()
    end
    return sst, nv
end

"""
    region_series(store, mask; block = 360, progress = nothing)

Full-record area-weighted mean SST (degC) over a fixed mask of native cells: `mask` is `(1440, 720)` (lon, lat) and is
used as given for every day. Weights are cos(latitude) of the cell centre. Returns `(sst, n_valid, cells, lon, lat)`:
the series and valid-cell counts from `region_mean` (one value per manifest date), the number of mask cells, and the
`(min, max)` of the cell-centre longitudes and latitudes in the mask.
"""
function region_series(s::Store, mask::AbstractMatrix{Bool}; block::Integer = 360, progress = nothing)
    I, J = region_bbox(mask)
    msub = mask[I, J]
    w = [cosd(LAT0 + DEG * (j - 1)) for j in J]
    sst, nv = region_mean(s.array, I, J, msub, w, length(s.dates); block = block, progress = progress)
    cart = findall(msub)
    lons = [LON0 + DEG * (I[c[1]] - 1) for c in cart]; lats = [LAT0 + DEG * (J[c[2]] - 1) for c in cart]
    return (sst = sst, n_valid = nv, cells = length(cart), lon = extrema(lons), lat = extrema(lats))
end

# ---- Making a store: which days, and the manifest (no Zarr needed; the writer itself is in ClimatologyZarrExt) ------------------------

const MANIFEST_NAME = "manifest.csv"
const MANIFEST_HEADER = "time_index,date,filename,is_preliminary"

"""
    plan_days(data_path; start = Date(1982, 1, 1), stop = nothing) -> NamedTuple

The days a store built from the daily files in `data_path` (`YYYYMM/oisst-avhrr-v02r01.YYYYMMDD.nc`, read only: only the folder is listed)
would hold, one file per date, from `start` to `stop` (`nothing`: the last day found). A final file is preferred to a `_preliminary` one
for the same date (`SST_FILES.local_days`). Returns `(dates, files, preliminary, gaps)`: the sorted dates, the file actually used for each
(full paths), whether it is preliminary, and the dates missing between the first and the last day (a gap is allowed: the manifest is the time axis).
Throws `ArgumentError` when the folder does not exist, `start > stop`, or no day is found in the range.
"""
function plan_days(data_path::AbstractString; start::Date = Date(1982, 1, 1), stop::Union{Date,Nothing} = nothing)
    isdir(data_path) || throw(ArgumentError("OISST data folder not found: $data_path"))
    (stop === nothing || start <= stop) || throw(ArgumentError("start ($start) is after stop ($stop)"))
    d = SST_FILES.local_days(data_path)
    keep = [t >= start && (stop === nothing || t <= stop) for t in d.dates]
    any(keep) || throw(ArgumentError("no daily OISST files from $start to $(stop === nothing ? "the last day" : stop) in $data_path"))
    dates = d.dates[keep]
    gaps = collect(setdiff(first(dates):Day(1):last(dates), dates))
    return (dates = dates, files = d.actual[keep], preliminary = d.preliminary[keep], gaps = gaps)
end

"""
    manifest_text(plan) -> String

The text of `manifest.csv` for `plan` (a result of [`plan_days`](@ref)): the header `$MANIFEST_HEADER`, then one row per day with the index on the
time axis (1 to N), the date, the file name only (no folder) and `true` for a preliminary file. The same format that `open_store` reads.
"""
function manifest_text(plan)
    n = length(plan.dates)
    (length(plan.files) == n && length(plan.preliminary) == n) || throw(ArgumentError("plan fields have different lengths"))
    (issorted(plan.dates) && allunique(plan.dates)) || throw(ArgumentError("plan dates are not strictly increasing"))
    io = IOBuffer()
    println(io, MANIFEST_HEADER)
    for k in 1:n
        println(io, k, ",", plan.dates[k], ",", basename(plan.files[k]), ",", plan.preliminary[k])
    end
    return String(take!(io))
end

"""
    write_store(; data_path, store_dir, start = Date(1982, 1, 1), stop = nothing, verbose = true, verify = true, read_day = <NCDatasets reader>) -> NamedTuple

Build a native store (what [`open_store`](@ref) reads) from the daily OISST files in `data_path` (read only): `store_dir/$STORE_NAME` (raw `Int16`,
`(1440, 720, ntime)`, chunks `(30, 30, 30)`, Zarr v2, blosc lz4) and `store_dir/$MANIFEST_NAME`, for the days that [`plan_days`](@ref) finds from `start` to `stop`.
Needs Zarr (`using Zarr`) and, to read the files, NCDatasets (`using NCDatasets`); the method lives in the extension `ClimatologyZarrExt`.

`store_dir` must not exist or must be empty, and must not be `data_path` or inside it (also through links); see [`check_store_dir`](@ref). Nothing is ever deleted or
overwritten. The array is written to `$STORE_NAME.partial`, 30 days at a time, and each file is checked first ([`check_source_day`](@ref)). Only after the last day are
`_SUCCESS` written, the folder renamed and `$MANIFEST_NAME` written, in that order, so a run that stops leaves a folder that `open_store` refuses.

`read_day(path)` returns `(raw, fill, scale, offset)` for one daily file: `raw` the `(1440, 720)` raw `Int16` array and the three attributes of `sst`. The default reads the
files through `Climatology.read_Dataset` (NCDatasets); a test can pass a fake. With `verify = true` the finished store is checked with [`verify_store`](@ref) (20 days against the
source files); if it does not pass, `_SUCCESS` is renamed to `_FAILED_CHECK` (so `open_store` refuses the store; nothing is deleted) and an error lists the problems. Returns `(store_path, manifest_path, ndays, first, last, gaps, preliminary, bytes, verified, compared)`.
"""
function write_store end   # the method is in ClimatologyZarrExt (loaded with Zarr)

"""
    verify_store(store_dir; data_path = nothing, days = 20, all_days = false, read_day = <NCDatasets reader>) -> NamedTuple

Read-only check of a native store (what [`write_store`](@ref) makes; also of an older one). Returns `(ok, problems, ndays, compared, structure_only)`; `problems` is a list of
sentences, empty when `ok`. Needs Zarr (`using Zarr`); the method lives in the extension `ClimatologyZarrExt`. Nothing is written.

Always checked: what `open_store` checks (the `_SUCCESS` marker, the manifest, `Int16`, the size), the chunks `(30, 30, 30)`, and that each manifest row's file name has the
same date and preliminary flag. With `data_path` (the folder of the daily files) it also compares the stored raw `Int16` map of `days` days, evenly spaced and including the first and
the last, with the raw array of the same day's source file, cell by cell (`all_days = true`: every day, which reads every file); `compared` counts the days that were equal. Needs NCDatasets
for that, unless `read_day` is given (see [`write_store`](@ref)). `write_store` calls it after writing (`verify = true`).
"""
function verify_store end   # the method is in ClimatologyZarrExt (loaded with Zarr)

"""
    check_store_dir(store_dir, data_path)

Throws `ArgumentError` unless `store_dir` can receive a new store: it must not exist or be an empty folder, and neither it nor its nearest existing parent may
resolve (links followed) to `data_path` or a place inside it. A folder that holds an unfinished `$STORE_NAME.partial` of an earlier run is refused with a message that says so.
Reads the file system, writes nothing.
"""
function check_store_dir(store_dir::AbstractString, data_path::AbstractString)
    sd = abspath(store_dir)
    real = _resolve(sd)
    dp = realpath(data_path)
    (real == dp || startswith(real, joinpath(dp, ""))) &&
        throw(ArgumentError("the store folder $sd is the OISST data folder or inside it; choose another folder (the data folder is read only)"))
    if ispath(sd)
        isdir(sd) || throw(ArgumentError("the store folder $sd exists and is not a folder"))
        if !isempty(readdir(sd))
            isdir(joinpath(sd, STORE_NAME * ".partial")) &&
                throw(ArgumentError("the store folder $sd holds an unfinished store ($STORE_NAME.partial) of an earlier run; nothing was deleted, choose a new folder"))
            throw(ArgumentError("the store folder $sd is not empty; choose a new or empty folder (an existing store is never overwritten)"))
        end
    end
    return nothing
end

# The path with links followed as far as it exists (a folder that is still to be created is resolved from its nearest existing parent).
function _resolve(p::AbstractString)
    rest = String[]
    while !ispath(p)
        islink(p) && throw(ArgumentError("$p is a link that leads nowhere"))
        parent = dirname(p)
        parent == p && break
        pushfirst!(rest, basename(p)); p = parent
    end
    return joinpath(realpath(p), rest...)
end

"""
    check_source_day(r)

Throws `ArgumentError` unless `r = (raw, fill, scale, offset)`, as read from one daily file, matches what the reader decodes: `raw` a `(1440, 720)` `Int16` array,
`fill == $RAW_FILL`, `scale` equal to $SCALE (to 1e-6: the files store it as a `Float32`) and `offset == $OFFSET`.
"""
function check_source_day(r)
    eltype(r.raw) == Int16 || throw(ArgumentError("expected raw Int16 sst, found $(eltype(r.raw))"))
    size(r.raw) == (NLON, NLAT) || throw(ArgumentError("expected sst of size ($NLON, $NLAT), found $(size(r.raw))"))
    r.fill == RAW_FILL || throw(ArgumentError("expected _FillValue $RAW_FILL, found $(r.fill)"))
    isapprox(r.scale, SCALE; atol = 1e-6) || throw(ArgumentError("expected scale_factor $SCALE, found $(r.scale)"))
    r.offset == OFFSET || throw(ArgumentError("expected add_offset $OFFSET, found $(r.offset)"))
    return nothing
end

end # module
