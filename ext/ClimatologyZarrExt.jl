# The one place the OISST Explorer needs Zarr: opening the native store. Loaded when Zarr is: `using Zarr`.
# Everything else of the native reader (cells, series, regions) is in Climatology.OISSTExplorer.OISSTNative and does not need Zarr.
# Experimental (0.x). The body of `open_store` is unchanged from oisst_native_series.jl (examples/apps/OISST_explorer_wgl/ before the move).
module ClimatologyZarrExt

using Dates, Zarr
import Climatology.OISSTExplorer.OISSTNative: open_store, Store, STORE_NAME, NLON, NLAT   # open_store: the stub; the rest: what its body reads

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

end
