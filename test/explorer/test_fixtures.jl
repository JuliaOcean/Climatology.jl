# Shared fakes for the OISST Explorer tests (no data, no downloads, nothing written outside temporary files).
# Included, not run: after `include("oisst_adapter.jl"); using .OISSTAdapter`, a test file does `include(joinpath(@__DIR__, "test_fixtures.jl"))`.
#   Part 1 (a 4 x 3 grid, `days`, `mk`, `FakeNative`, `FakeStore`): test_oisst_adapter.jl
#   Part 2 (`AppFixtures`, the real 1440 x 720 grid): test_explorer_app.jl (nothing in it runs until `app_kwargs` is called)
using Dates

# a fake native module: 3 days on the time axis, each map filled with 10, 11, 12
module FakeNative
    using Dates
    const DAYS = [Date(2020, 1, 31), Date(2020, 2, 1), Date(2020, 2, 2)]
    time_index(store, d::Date) = store.fail === :index ? error("index boom") : findfirst(==(d), store.dates)
    map_day(store, t) = store.fail === :map ? error("map boom") : fill(Float32(9 + t), 4, 3)
end
mutable struct FakeStore; fail::Symbol; dates::Vector{Date}; end
FakeStore(f::Symbol) = FakeStore(f, FakeNative.DAYS)
days = (dates = [Date(2020, 1, 31), Date(2020, 2, 1), Date(2020, 2, 2), Date(2020, 2, 3)], files = ["f1.nc", "f2.nc", "f3.nc", "f4.nc"])   # day 4 is not in the store

# the monthly climatology file written for the test (a tiny NetCDF), so clim_month reads a real file
using NCDatasets
clim_file = tempname() * ".nc"
NCDataset(clim_file, "c") do ds
    defDim(ds, "lon", 4); defDim(ds, "lat", 3); defDim(ds, "time", 12)
    v = defVar(ds, "sst", Float32, ("lon", "lat", "time"))
    for m in 1:12; v[:, :, m] = fill(Float32(m), 4, 3); end
end

mk(store) = OISSTAdapterData(; days = days, native = (mod = FakeNative, store = store, dir = "", aligned = true, error = ""), file_climatology = clim_file)

# ---- Part 2: the real grid (1440 x 720), for the figure function (test_explorer_app.jl) ----------------------------------------------------
# `app_kwargs()` gives the keyword arguments of `build_explorer` (all but `jld2`) with fake data: 9 file days (2020-01-28 to 2020-02-05), a fake Zarr store
# that ends on 2020-02-02 (3 days earlier than the files) or no store at all, a fake native module, a fake 10 degree box series and fake daily files.
# Values are easy to predict: the Zarr map of time index t is 9 + t, the monthly climatology of month m is m, the map of file k is k.
module AppFixtures

using Dates, NCDatasets
using ..OISSTAdapter

export app_kwargs, DAYS, zarr_reads, file_reads, fail_zarr!, fail_files!, fail_series!, calc_none!, nan_series!, hold_region!, release_region!, fail_region!, region_calls, reset_reads!

const DAYS = collect(Date(2020, 1, 28):Day(1):Date(2020, 2, 5))

module FakeNativeApp
    using Dates
    struct Cell; i::Int; j::Int; lon::Float64; lat::Float64; end
    time_index(store, d::Date) = findfirst(==(d), store.dates)
    const READS = Ref(0); const FAIL = Ref(false); const SERIES_FAIL = Ref(false); const SERIES_NAN = Ref(false)                                   # how many day maps were read, and whether a read should fail
    map_day(store, t) = (READS[] += 1; FAIL[] && error("map boom"); fill(Float32(9 + t), 1440, 720))
    cell_at(lon, lat) = lat > 85 ? error("latitude out of range") : Cell(1, 1, floor(lon * 4) / 4 + 0.125, floor(lat * 4) / 4 + 0.125)
    series(store, c) = SERIES_FAIL[] ? error("series boom") : c.lat < 0 ? fill(NaN32, length(store.dates)) : (y = Float32[10 + 0.1k for k in 1:length(store.dates)]; SERIES_NAN[] && (y[2] = NaN32); y)   # south of the equator is "land"; the second day can be missing
    region_bbox(mask) = (ii = findall(vec(any(mask; dims = 2))); jj = findall(vec(any(mask; dims = 1))); (first(ii):last(ii), first(jj):last(jj)))
    # the polygon series: SST 21 ... 26 on the six store days over the cells of the mask; the read can be held (a gate), made to fail, and is counted
    const GATE = Ref{Any}(nothing); const REGION_FAIL = Ref(false); const REGION_CALLS = Ref(0)
    function region_series(store, mask; progress = nothing)
        REGION_CALLS[] += 1
        g = GATE[]; g === nothing || wait(g)                                          # held until `release_region!`
        REGION_FAIL[] && error("region boom")
        nt = length(store.dates); I, J = region_bbox(mask)
        progress === nothing || progress(0.5)
        progress === nothing || progress(1.0)
        return (sst = Float64[20 + k for k in 1:nt], n_valid = fill(count(mask), nt), cells = count(mask),
                lon = (0.125 + 0.25 * (first(I) - 1), 0.125 + 0.25 * (last(I) - 1)), lat = (-89.875 + 0.25 * (first(J) - 1), -89.875 + 0.25 * (last(J) - 1)))
    end
end
struct StoreApp; dates::Vector{Date}; end

# the monthly climatology file (month m is the constant m), written once per process; constant fields compress to almost nothing
const CLIM = Ref("")
function climatology_file()
    isfile(CLIM[]) && return CLIM[]
    f = tempname() * ".nc"
    NCDataset(f, "c") do ds
        defDim(ds, "lon", 1440); defDim(ds, "lat", 720); defDim(ds, "time", 12)
        v = defVar(ds, "sst", Float32, ("lon", "lat", "time"); deflatelevel = 5)
        for m in 1:12; v[:, :, m] = fill(Float32(m), 1440, 720); end
    end
    atexit(() -> rm(f; force = true))
    return CLIM[] = f
end

# a series of n values for the fake calc: the input itself for a native series, 20 + k for a box (the calc is given the box key, not values).
# The climatology is the mean of the series, so the anomaly is negative for the first half of the record and positive for the second, and the threshold is 0.1:
# the days with an anomaly of at least 0.1 are "hot". With `calc_none!(true)` the calc returns nothing (as the real one can): no anomaly.
const CALC_NONE = Ref(false)
calc_none!(b::Bool) = (CALC_NONE[] = b)
function fake_calc(y, list; gdf = nothing)
    CALC_NONE[] && return nothing
    sst = y isa AbstractVector ? Float64.(y) : Float64[20 + k for k in 1:6]
    (sst = sst, clim = fill(sum(sst) / length(sst), length(sst)), high = fill(0.1, length(sst)))
end
fake_box(lon, lat, gdf) = lat < -60 ? nothing : (cell = (i = 1, j = 1), lon = 155.0, lat = 25.0, metadata = (dlon = 10.0,), time = DAYS[1:6], sst = Float64[20 + k for k in 1:6])
file_number(f) = parse(Int, match(r"\d+", f).match)
const FILE_READS = Ref(0); const FILE_FAIL = Ref(false)
zarr_reads() = FakeNativeApp.READS[]; file_reads() = FILE_READS[]            # reads since `reset_reads!`
fail_zarr!(b::Bool) = (FakeNativeApp.FAIL[] = b); fail_files!(b::Bool) = (FILE_FAIL[] = b)    # make every later read of that source throw
fail_series!(b::Bool) = (FakeNativeApp.SERIES_FAIL[] = b)                                      # make every later native series read throw
nan_series!(b::Bool) = (FakeNativeApp.SERIES_NAN[] = b)                                        # make the second day of every later native series missing (NaN)
hold_region!() = (FakeNativeApp.GATE[] = Base.Event())                                         # the next polygon series reads block until `release_region!`
release_region!() = (g = FakeNativeApp.GATE[]; FakeNativeApp.GATE[] = nothing; g === nothing || notify(g); nothing)
fail_region!(b::Bool) = (FakeNativeApp.REGION_FAIL[] = b)                                       # make every later polygon series read throw
region_calls() = FakeNativeApp.REGION_CALLS[]
reset_reads!() = (FakeNativeApp.READS[] = 0; FILE_READS[] = 0; FakeNativeApp.FAIL[] = false; FILE_FAIL[] = false; FakeNativeApp.SERIES_FAIL[] = false; FakeNativeApp.SERIES_NAN[] = false; CALC_NONE[] = false; release_region!(); FakeNativeApp.REGION_FAIL[] = false; FakeNativeApp.REGION_CALLS[] = 0)
function fake_map_data(; variable, file, file_climatology)
    FILE_READS[] += 1; FILE_FAIL[] && error("file boom")
    (field = fill(Float32(file_number(file)), 1440, 720), colorrange = (-4.0, 4.0), colormap = :curl, title = "file $(file)")
end

"""
    app_kwargs(; store = true, mode = :local, out = mktempdir(), env = Dict("OISST_PATH" => "/fake/data")) -> NamedTuple

The arguments of `build_explorer` except `jld2`. `dates` and `step` give the record another time axis (a monthly one, for the words tests): `dates` needs at least 6 entries (the fake store has the first 6). `store = false`: no Zarr store (the map comes from the files, the series is the box mean); `mode` is `:local` or `:demo`
(what `oisst_source.jl` would report). The output folder is `out/exports`, which is not created.
"""
function app_kwargs(; store = true, mode = :local, out = mktempdir(), env = Dict("OISST_PATH" => "/fake/data"), dates = DAYS, step = Day(1))
    days = (dates = dates, files = ["f$(k).nc" for k in 1:length(dates)], preliminary = falses(length(dates)))
    native = (mod = FakeNativeApp, store = store ? StoreApp(dates[1:6]) : nothing, dir = "", aligned = true,
              error = store ? "" : "no readable Zarr store folder")
    data = OISSTAdapterData(; days = days, native = native, file_climatology = climatology_file(), list = nothing, gdf = nothing,
                            calc = fake_calc, box_series = fake_box, map_data = fake_map_data, step = step)
    return (; days, adapter = (mod = OISSTAdapter, data = data), native, source = (mode = mode, zarr_dir = store ? "/fake/zarr" : nothing, message = ""),
            input_path = "/fake/data", output_request = (dir = joinpath(out, "exports"), chosen_by = "test"), protected_dirs = String["/fake/data"],
            version = "test", env = env)
end

end # module
