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

end # module
