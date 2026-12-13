# Unit tests of oisst_adapter.jl with a fake Zarr module and fake files (no data, no downloads, no Makie):
#   julia --startup-file=no --project=<env with Climatology> test/explorer/test_oisst_adapter.jl
# The file branch is tested against the real SST_FILES.map_data only in test_explorer_native.jl; here it is replaced
# by a stub so the strict zarr / file decisions (no silent fallback from one to the other) can be checked on their own.
using Test, Dates
using Climatology.OISSTExplorer.OISSTAdapter   # the package module (moved to src/OISSTExplorer/)
import Climatology
const TA = Climatology.TimeAxes

# the fakes (a fake native module, a fake store, the day lists and the tiny climatology file) are shared: see test_fixtures.jl
include(joinpath(@__DIR__, "test_fixtures.jl"))

@testset "map_sources" begin
    @test map_sources(mk(FakeStore(:none))) == [:zarr, :files]
    @test map_sources(mk(nothing)) == [:files]
end

@testset "time_axis: built once from the file dates, declared daily, gaps allowed (S3a)" begin
    a = mk(FakeStore(:none)); ax = time_axis(a)
    @test ax isa TA.TimeAxis{Date} && ax.stamps == days.dates && length(ax) == length(a.days.dates) == 4
    @test TA.axis_step(ax) == Day(1) && TA.regularity(ax) == :regular && isempty(TA.gaps(ax)) && TA.unit_words(ax) == TA.unit_words(Day(1))
    @test ax.provenance === :raw_plus_descriptor && occursin("file names", ax.source) && occursin("oisst-avhrr-v02r01", ax.source)   # not :decoded: nothing was decoded
    @test time_axis(a).stamps === time_axis(a).stamps                           # built once: the same vector every call, nothing validated or sorted per call
    # the Zarr axis is another axis and stays alone: the store holds 3 days, the files 4
    @test a.native.store.dates == FakeNative.DAYS && length(ax) != length(a.native.store.dates) && ax.stamps !== a.native.store.dates
    # a record with a missing day: the axis keeps its daily step, the missing day is a gap, and the words still work (OISST has holes)
    g = OISSTAdapterData(; days = (dates = [Date(2020, 1, 31), Date(2020, 2, 1), Date(2020, 2, 3), Date(2020, 2, 4)], files = ["a", "b", "c", "d"]),
        native = (mod = FakeNative, store = nothing), file_climatology = clim_file)
    gx = time_axis(g)
    @test TA.axis_step(gx) == Day(1) && TA.regularity(gx) == :regular_with_gaps && TA.gaps(gx) == [Date(2020, 2, 2)] && TA.unit_words(gx).adjective == "daily"
    # the preliminary flags stay with the OISST days, not in the axis
    p = OISSTAdapterData(; days = (dates = days.dates, files = days.files, preliminary = [false, false, false, true]), native = (mod = FakeNative, store = nothing), file_climatology = clim_file)
    @test p.days.preliminary == [false, false, false, true] && !hasfield(typeof(time_axis(p)), :preliminary)
    # one day is a valid record; bad dates are refused with the axis's own message
    one = OISSTAdapterData(; days = (dates = [Date(2020, 1, 1)], files = ["a"]), native = (mod = FakeNative, store = nothing), file_climatology = clim_file)
    @test length(time_axis(one)) == 1 && TA.axis_step(time_axis(one)) == Day(1)
    bad(d) = OISSTAdapterData(; days = (dates = d, files = fill("a", length(d))), native = (mod = FakeNative, store = nothing), file_climatology = clim_file)
    @test_throws ArgumentError bad(Date[])
    e = try bad([Date(2020, 1, 2), Date(2020, 1, 1)]); nothing catch err; err end; @test e isa ArgumentError && occursin("not sorted", e.msg)
    e = try bad([Date(2020, 1, 1), Date(2020, 1, 1)]); nothing catch err; err end; @test e isa ArgumentError && occursin("duplicate", e.msg)
end

@testset "climatology" begin
    a = mk(FakeStore(:none))
    @test clim_month(a, 2) == fill(2.0f0, 4, 3); @test haskey(a.clim, 2)
    a.clim[2] = fill(-5.0f0, 4, 3); @test clim_month(a, 2) == fill(-5.0f0, 4, 3)          # read once per month, then cached
end

# The monthly climatology is a value at the middle of each month; between the middles it is interpolated in time, so it has no step at the end of a month.
# In the test file month m holds the constant m, so the interpolated value of a day is the (fractional) month number it sits at.
@testset "clim_weights and clim_field: the climatology interpolated in time" begin
    @test clim_weights(Date(2021, 1, 16)) == (1, 2, 0.0)                                          # the middle of a 31-day month (15.5 / 31 = 0.5): that month's own value
    m1, m2, w = clim_weights(Date(2021, 4, 15)); @test (m1, m2) == (3, 4) && isapprox(w, 14.5 / 30 + 0.5; atol = 1e-12)                       # 15 April is half a day before the middle of April: nearly all April
    m1, m2, w = clim_weights(Date(2021, 4, 16)); @test (m1, m2) == (4, 5) && isapprox(w, 15.5 / 30 - 0.5; atol = 1e-12)                       # 16 April is just after it: April, with a little May
    @test clim_weights(Date(2021, 4, 1))[1:2] == (3, 4) && clim_weights(Date(2021, 4, 30))[1:2] == (4, 5)                          # the first half of a month leans on the month before
    @test clim_weights(Date(2021, 1, 3))[1:2] == (12, 1) && clim_weights(Date(2021, 12, 28))[1:2] == (12, 1)                      # December and January wrap
    for d in (Date(2021, 1, 1), Date(2020, 2, 29), Date(2021, 7, 31), Date(2021, 12, 31))
        @test 0 <= clim_weights(d)[3] < 1
    end
    a = mk(FakeStore(:none))
    v(d) = clim_field(a, d)[1]
    @test v(Date(2021, 1, 16)) == 1.0f0 && isapprox(v(Date(2021, 2, 14)), 2.0f0; atol = 0.02) && v(Date(2021, 7, 16)) == 7.0f0           # at the middle of a month: that month's field
    @test isapprox(v(Date(2021, 4, 30)), 4.4833; atol = 1e-3) && isapprox(v(Date(2021, 5, 1)), 4.5161; atol = 1e-3)               # across the end of April (4 -> 5): 4.48, then 4.52, no jump
    # no step anywhere between the middles of January and December: one day moves the value by less than a 28-day month's share (1/28)
    for d in Date(2021, 1, 16):Day(1):Date(2021, 12, 14)
        @test 0 < v(d + Day(1)) - v(d) < 0.04
    end
    @test all(x -> 1 < x < 12, clim_field(a, Date(2020, 12, 31)))                                                                  # December 31 is between December (12) and January (1)
    @test clim_field(a, Date(2020, 1, 16)) !== a.clim[1] && clim_field(a, Date(2020, 1, 16)) == a.clim[1]                          # a copy of the month's own field
    nanf = copy(a.clim[3]); nanf[1] = NaN32; a.clim[3] = nanf
    @test isnan(clim_field(a, Date(2020, 3, 25))[1]) && !isnan(clim_field(a, Date(2020, 3, 25))[2])                                 # missing in one month: missing
end

@testset "map_field from the Zarr store" begin
    a = mk(FakeStore(:none))
    r = map_field(a, 2, "sst", :zarr)                                  # 2020-02-01 is time index 2 -> 11
    @test r.used === :zarr && !hasproperty(r, :note); @test r.field == fill(11.0f0, 4, 3)
    @test r.colorrange == (-1.0, 31.0) && r.colormap === :thermal && r.title == "Sea-surface temperature, 2020-02-01"
    r = map_field(a, 2, "anom_recompute", :zarr)                       # 11 minus the climatology of 2020-02-01, interpolated between the middles of January (1) and February (2)
    @test r.used === :zarr; @test r.field ≈ fill(11.0f0 - Float32(1 + 0.5 / 29 + 0.5), 4, 3)
    @test r.colorrange == (-4.0, 4.0) && r.colormap === :curl && r.title == "Monthly-climatology anomaly, 2020-02-01"
    r = map_field(a, 1, "anom_recompute", :zarr); @test r.field ≈ fill(10.0f0 - Float32(1 + 30.5 / 31 - 0.5), 4, 3)   # 2020-01-31: close to February's value, no step into February
end

# coverage of the store and the start day
@testset "zarr_coverage, newer_file_days, start_index" begin
    a = mk(FakeStore(:none))                                           # store: 01-31 .. 02-02; files: 01-31 .. 02-03
    @test zarr_coverage(a) == (Date(2020, 1, 31), Date(2020, 2, 2)); @test newer_file_days(a) == 1; @test start_index(a) == 3
    long = mk(FakeStore(:none, vcat(FakeNative.DAYS, [Date(2020, 2, 3), Date(2020, 2, 10)])))   # the store reaches past the newest file
    @test zarr_coverage(long)[2] == Date(2020, 2, 10); @test newer_file_days(long) == 0; @test start_index(long) == 4
    early = mk(FakeStore(:none, [Date(2019, 12, 30), Date(2019, 12, 31)]))                       # the store ends before every file
    @test newer_file_days(early) == 4; @test start_index(early) == 1
    none = mk(nothing)                                                 # no store: nothing to cover, start on the newest file
    @test zarr_coverage(none) === nothing; @test newer_file_days(none) == 0; @test start_index(none) == 4
end

# A day after the end of the store is not refused under Zarr: the notebook moves the slider to the last Zarr day (zarr_clamp)
@testset "zarr_clamp" begin
    a = mk(FakeStore(:none))                                           # store: 01-31 .. 02-02; files: 01-31 .. 02-03
    c = zarr_clamp(a, 4, "sst", :zarr)
    @test c.index == 3 && c.message == "Zarr store ends 2020-02-02; showing 2020-02-02 instead of 2020-02-03. Choose NetCDF files for later dates."
    @test a.days.dates[c.index] == last(a.native.store.dates)           # the day to show is on the Zarr axis
    @test zarr_clamp(a, 3, "sst", :zarr) === nothing && zarr_clamp(a, 1, "sst", :zarr) === nothing         # inside the span: nothing to do
    @test zarr_clamp(a, 4, "sst", :files) === nothing                                                # NetCDF: every file day is served
    @test zarr_clamp(mk(nothing), 4, "sst", :zarr) === nothing                                       # no store
    @test zarr_clamp(mk(FakeStore(:none, vcat(FakeNative.DAYS, [Date(2020, 2, 3), Date(2020, 2, 10)]))), 4, "sst", :zarr) === nothing   # the store reaches past the newest file
    @test zarr_clamp(mk(FakeStore(:none, [Date(2019, 12, 30), Date(2019, 12, 31)])), 4, "sst", :zarr) === nothing   # no file day lies on the axis: refused by map_check instead
    # the last Zarr date is not a file day: the last file day on the axis is used, and the message names it
    gap = OISSTAdapterData(; days = (dates = [Date(2020, 1, 31), Date(2020, 2, 1), Date(2020, 2, 3), Date(2020, 2, 4)], files = ["a", "b", "c", "d"]),
        native = (mod = FakeNative, store = FakeStore(:none, [Date(2020, 1, 31), Date(2020, 2, 1), Date(2020, 2, 2)]), dir = "", aligned = true, error = ""),
        file_climatology = clim_file)
    c = zarr_clamp(gap, 3, "sst", :zarr); @test c.index == 2 && occursin("showing 2020-02-01 instead of 2020-02-03", c.message)
    # clamping and refusing agree: the day it moves to is served by the Zarr source
    @test map_check(a, zarr_clamp(a, 4, "sst", :zarr).index, "sst", :zarr).ok
    # the provided anomaly is not in Zarr on any day: nothing moves (map_check refuses it), whatever the day
    @test zarr_clamp(a, 4, "anom", :zarr) === nothing && map_check(a, 4, "anom", :zarr).reason === :anom_not_in_zarr
    @test zarr_clamp(a, 4, "anom_recompute", :zarr).index == 3                                  # the recomputed anomaly is: it clamps like SST
    # reading nothing: it works for a store whose reads would fail
    @test zarr_clamp(mk(FakeStore(:map)), 4, "sst", :zarr).index == 3
end

# Strict sources: Zarr means Zarr only, NetCDF means NetCDF only. A request the source cannot serve is refused (map_check) and map_field
# throws for it; a real read error is an error too. The NetCDF branch calls `map_data`; the adapter takes it as a keyword, so a stub is passed in.
@testset "strict sources: no silent fallback" begin
    calls = Tuple[]
    function fake_map_data(; variable, file, file_climatology)
        push!(calls, (variable, file, file_climatology))
        file == "bad.nc" && error("no such file")
        (field = reshape(Any[1.0, missing, 3.0, fill(0.0, 9)...], 4, 3), colorrange = (0.0, 1.0), colormap = :viridis, title = "file map $variable")   # a (lon, lat) matrix like the real one; the first three values are read below by linear index
    end
    mk(store) = OISSTAdapterData(; days = days, native = (mod = FakeNative, store = store, dir = "", aligned = true, error = ""),
        file_climatology = clim_file, map_data = fake_map_data)
    a = mk(FakeStore(:none))
    # source :files never touches the store, and says it read the files
    r = map_field(a, 2, "sst", :files)
    @test r.used === :files && !hasproperty(r, :note); @test r.field[1] == 1.0f0 && isnan(r.field[2]) && r.field[3] == 3.0f0   # missing -> NaN32
    @test r.title == "file map sst"; @test calls[end] == ("sst", "f2.nc", "")                                       # climatology only for the recomputed anomaly
    r = map_field(a, 2, "anom_recompute", :files)                                                                    # the file's SST minus the same interpolated climatology as under Zarr
    @test calls[end] == ("sst", "f2.nc", "") && r.used === :files && r.title == "Monthly-climatology anomaly, 2020-02-01" && r.colorrange == (-4.0, 4.0) && r.colormap === :curl
    @test r.field[1] ≈ 1.0f0 - Float32(1 + 0.5 / 29 + 0.5) && isnan(r.field[2]) && r.field[3] ≈ 3.0f0 - Float32(1 + 0.5 / 29 + 0.5)
    r = map_field(a, 4, "sst", :files); @test r.used === :files && calls[end][2] == "f4.nc"                          # a day after the Zarr end: files serve it
    r = map_field(a, 2, "anom", :files); @test calls[end][1] == "anom"                                              # the provided anomaly: files only
    # what is allowed under Zarr
    for (i, v) in ((2, "sst"), (2, "anom_recompute"), (3, "sst"))
        c = map_check(a, i, v, :zarr); @test c.ok && c.reason === :ok && c.message == ""
    end
    @test map_check(a, 2, "anom", :files).ok && map_check(a, 4, "sst", :files).ok
    n = length(calls)
    # the provided anomaly under Zarr: refused, with the message of the guidelines; nothing is read, the file is not used instead
    c = map_check(a, 2, "anom", :zarr)
    @test !c.ok && c.reason === :anom_not_in_zarr
    @test c.message == "The provided anomaly is only in the NetCDF files; choose NetCDF files or another field."
    e = try map_field(a, 2, "anom", :zarr); nothing catch err; err end
    @test e isa ErrorException && e.msg == c.message; @test length(calls) == n
    # a day after the end of the store: refused, naming the last Zarr date and the day asked for; no fallback to the file
    c = map_check(a, 4, "sst", :zarr)
    @test !c.ok && c.reason === :not_on_axis
    @test c.message == "Zarr store ends 2020-02-02; no map for 2020-02-03. Choose NetCDF files or an earlier date."
    e = try map_field(a, 4, "sst", :zarr); nothing catch err; err end
    @test e isa ErrorException && e.msg == c.message; @test length(calls) == n
    @test !map_check(a, 4, "anom_recompute", :zarr).ok                                                              # the same for the recomputed anomaly (and so for contours)
    # a day inside the span but not on the axis (a store that starts later, or a gap) has its own wording
    late = mk(FakeStore(:none, [Date(2020, 2, 1), Date(2020, 2, 2)]))
    c = map_check(late, 1, "sst", :zarr)
    @test !c.ok && c.reason === :not_on_axis && c.message == "Zarr store has no map for 2020-01-31 (it covers 2020-02-01 to 2020-02-02). Choose NetCDF files or another date."
    # no store at all: Zarr cannot be chosen, and map_field refuses instead of reading the files
    c = map_check(mk(nothing), 2, "sst", :zarr); @test !c.ok && c.reason === :no_store && occursin("No Zarr store is open", c.message)
    @test_throws ErrorException map_field(mk(nothing), 2, "sst", :zarr); @test length(calls) == n
    @test map_field(mk(nothing), 2, "sst", :files).used === :files
    # an unknown source is a programming error
    @test_throws ArgumentError map_check(a, 2, "sst", :nope)
    @test_throws ArgumentError map_field(a, 2, "sst", :nope)
    # map_check reads nothing: it passes for a store whose map read would fail
    @test map_check(mk(FakeStore(:map)), 2, "sst", :zarr).ok
    # a real Zarr read error is an error, never a read of the file; the message of the store is kept
    n = length(calls)
    for kind in (:index, :map)
        e = try map_field(mk(FakeStore(kind)), 2, "sst", :zarr); nothing catch err; err end
        @test e isa ErrorException && occursin("$kind boom", e.msg); @test length(calls) == n
    end
    # a file that cannot be read throws (the notebook reports it on the status line)
    bad = OISSTAdapterData(; days = (dates = days.dates, files = ["bad.nc", "bad.nc", "bad.nc", "bad.nc"]), native = (mod = FakeNative, store = nothing),
        file_climatology = clim_file, map_data = fake_map_data)
    @test_throws ErrorException map_field(bad, 1, "sst", :files)
end

# ---- point_series: fake native module, fake file list, fake calc and fake coarse table --------------------------------
module FakeNative2
    using Dates
    struct Cell; lon::Float64; lat::Float64; end
    cell_at(lon, lat) = lat > 80 ? error("latitude out of range") : Cell(floor(lon * 4) / 4 + 0.125, floor(lat * 4) / 4 + 0.125)
    function series(store, c)
        store.fail && error("read boom")
        c.lat < 0 ? fill(NaN32, length(store.dates)) : Float32.(10 .+ (1:length(store.dates)))        # south: "land"
    end
    function region_bbox(mask)
        ii = findall(vec(any(mask; dims = 2))); jj = findall(vec(any(mask; dims = 1))); (first(ii):last(ii), first(jj):last(jj))
    end
    function region_series(store, mask; progress = nothing)
        store.fail && error("region boom")
        progress === nothing || progress(1.0)
        nt = length(store.dates); n = count(mask)
        nv = store.varying ? [n, n, n - 1, n, n] : fill(n, nt)
        store.allmissing && return (sst = fill(NaN, nt), n_valid = zeros(Int, nt), cells = n, lon = (1.0, 2.0), lat = (3.0, 4.0))
        (sst = Float64.(20 .+ (1:nt)), n_valid = nv, cells = n, lon = (200.125, 201.125), lat = (20.125, 21.125))
    end
end
struct Store2; dates::Vector{Date}; fail::Bool; varying::Bool; allmissing::Bool; end
Store2(d, f) = Store2(d, f, false, false)
dts = collect(Date(1982, 12, 30):Day(1):Date(1983, 1, 3))                       # 5 days, crossing a year end
fake_list = (year = year.(dts), month = month.(dts), day = day.(dts))
calc_calls = Ref(0)
function fake_calc(input, list; gdf = nothing)
    calc_calls[] += 1
    sst = input isa AbstractVector ? Float64.(input) : Float64.(gdf[input].sst)
    (sst = sst, clim = sst .- 1.0, anom = fill(1.0, length(sst)), high = fill(0.5, length(sst)))   # anomaly 1, threshold 0.5
end
struct Key; end
fake_gdf = (sst = Float64[20, 21, 22, 23, 24],)
fake_box(lon, lat, gdf) = lat < -60 ? nothing :
    (time = dts, sst = Float64[20, 21, 22, 23, 24], cell = Key(), lon = 205.0, lat = 25.0, requested = (lon = lon, lat = lat),
     metadata = (dlon = 10.0, units = "degC"))
# `calc` with a Key reads the group; make the fake gdf indexable
Base.getindex(::typeof(fake_gdf), ::Key) = fake_gdf
mk2(; store = Store2(dts, false), aligned = true, calc = fake_calc, box = fake_box) = OISSTAdapterData(; days = days,
    native = (mod = FakeNative2, store = store, dir = "", aligned = aligned, error = ""), file_climatology = clim_file,
    list = fake_list, gdf = fake_gdf, calc = calc, box_series = box)

@testset "point_series_sources" begin
    @test point_series_sources(mk2()) == [:native, :box]
    @test point_series_sources(mk2(store = nothing)) == [:box]
end

@testset "point_series native" begin
    a = mk2(); r = point_series(a, 205.1, 25.2, :native)
    @test r.ok && isempty(r.message) && isempty(r.title)
    @test r.xy == (205.125, 25.125); @test isempty(r.box)                               # marker at the cell centre
    @test r.series.sst == Float64.(11:15); @test length(r.series.tx) == 5
    @test r.series.tx[1] ≈ 1982 + (364 - 1) / 365; @test r.series.tx[3] ≈ 1983 + 0 / 365      # decimal years across a year end (S2b: the actual year length, 365 days in 1982)
    @test r.series.an == fill(1.0, 5); @test r.series.high == fill(0.5, 5)
    @test r.place == "Native 0.25° cell at centre (205.125°E, 25.125°N)"
    @test r.head == "Requested (205.1°E, 25.2°N); series is the native OISST 0.25° cell centre (205.125°E, 25.125°N), 1982-12-30 to 1983-01-03: "
    @test all(x -> x isa Vector{Float64}, (r.series.tx, r.series.sst, r.series.an, r.series.high))
    # land: no series, a title and a message, the marker still moves to the cell
    r = point_series(a, 10.0, -20.0, :native)
    @test !r.ok; @test r.xy == (10.125, -19.875); @test isempty(r.series.sst) && isempty(r.series.tx)
    @test r.title == "No native data at this cell (land or ice-masked)"; @test occursin("has no valid SST at any date", r.message)
    @test occursin("Requested (10.0°E, -20.0°N)", r.message)
    # a failing store read
    r = point_series(mk2(store = Store2(dts, true)), 205.1, 25.2, :native)
    @test !r.ok && r.xy == (205.125, 25.125); @test r.title == "Native 0.25° series could not be read"
    @test occursin("could not read the Zarr store: read boom", r.message)
    # a location the cell lookup rejects: no location at all, only a message
    r = point_series(a, 10.0, 85.0, :native)
    @test !r.ok && r.xy === nothing; @test startswith(r.message, "Native 0.25° series: ") && occursin("latitude out of range", r.message)
    # store not aligned with the file list: the series is shown, anomaly and extremes are not computed
    n0 = calc_calls[]
    r = point_series(mk2(aligned = false), 205.1, 25.2, :native)
    @test r.ok && calc_calls[] == n0; @test isempty(r.series.an) && isempty(r.series.high); @test r.series.sst == Float64.(11:15)
    @test endswith(r.head, "(anomaly and marine extremes could not be computed for this cell) ")
    # calc returning nothing (the real function can): same
    r = point_series(mk2(calc = (x, l; gdf = nothing) -> nothing), 205.1, 25.2, :native)
    @test r.ok && isempty(r.series.an) && endswith(r.head, "for this cell) ")
end

@testset "point_series box" begin
    a = mk2(); r = point_series(a, 205.1, 25.2, :box)
    @test r.ok && isempty(r.message)
    @test r.xy == (205.1, 25.2)                                                        # marker at the requested point
    @test length(r.box) == 5 && r.box[1] == r.box[end]; @test r.box[1] == (200.0, 20.0) && r.box[3] == (210.0, 30.0)   # closed 10° box
    @test r.series.sst == Float64[20, 21, 22, 23, 24]; @test r.series.an == fill(1.0, 5); @test r.series.high == fill(0.5, 5)
    @test r.place == "10.0°×10.0° box mean, centre (205.0°E, 25.0°N)"
    @test r.head == "Requested (205.1°E, 25.2°N); series is the 10°×10° box mean for the cell centred at (205.0°E, 25.0°N): "
    # no ocean cell: a title and a message, no box, the marker moves to the request
    r = point_series(a, 10.0, -70.0, :box)
    @test !r.ok && r.xy == (10.0, -70.0) && isempty(r.box) && isempty(r.series.sst)
    @test r.title == "No series for this location"; @test r.message == "No ocean cell in the 10° table at (10.0°E, -70.0°N). No box selected."
    # a calc result of a different length: the anomaly is dropped, the SST kept
    r = point_series(mk2(calc = (x, l; gdf = nothing) -> (sst = [1.0, 2.0], clim = [0.0, 0.0], high = [0.0, 0.0])), 205.1, 25.2, :box)
    @test r.ok && r.series.sst == Float64[20, 21, 22, 23, 24] && isempty(r.series.an) && isempty(r.series.high)
    # :native without a store falls back to the box
    r = point_series(mk2(store = nothing), 205.1, 25.2, :native); @test r.ok && length(r.box) == 5
end

# ---- region_series: a fixed mask of native cells ---------------------------------------------------------------------------
function rmask(; cells = (10:12, 100:101))
    m = falses(1440, 720); m[cells[1], cells[2]] .= true; m
end

@testset "region_series_check" begin
    a = mk2(); m = rmask()
    c = region_series_check(a, m); @test c.ok && isempty(c.message); @test c.cells == 6 && c.bbox_cells == 6
    m2 = copy(m); m2[11, 100] = false; c = region_series_check(a, m2); @test c.ok && c.cells == 5 && c.bbox_cells == 6   # bbox counts holes
    c = region_series_check(a, falses(1440, 720)); @test !c.ok && occursin("no 0.25° cell centre", c.message) && c.cells == 0
    c = region_series_check(mk2(store = nothing), m); @test !c.ok && occursin("needs the native Zarr store", c.message)
    big = falses(1440, 720); big[1:600, 1:500] .= true                                    # 300,000 cells > the limit
    c = region_series_check(a, big); @test !c.ok && c.bbox_cells == 300_000 && occursin("limit $REGION_MAX_CELLS", c.message)
    sparse = falses(1440, 720); sparse[1, 1] = true; sparse[600, 500] = true              # two cells, a huge bounding box
    c = region_series_check(a, sparse); @test !c.ok && c.cells == 2 && c.bbox_cells == 300_000
end

@testset "region_series" begin
    a = mk2(); m = rmask(); n0 = calc_calls[]
    r = region_series(a, m)
    @test r.ok && isempty(r.message) && isempty(r.title)
    @test r.xy === nothing; @test isempty(r.box)                                           # the selected point does not move
    @test r.series.sst == Float64.(21:25); @test length(r.series.tx) == 5
    @test r.series.tx[1] ≈ 1982 + (364 - 1) / 365
    @test r.series.an == fill(1.0, 5) && r.series.high == fill(0.5, 5); @test calc_calls[] == n0 + 1
    @test all(x -> x isa Vector{Float64}, (r.series.tx, r.series.sst, r.series.an, r.series.high))
    @test r.region.cells == 6 && r.region.n_valid == fill(6, 5) && r.region.anomaly
    @test r.place == "Polygon mean, 6 native cells (200.125–201.125°E, 20.125–21.125°N)"
    @test occursin("cos(latitude)-weighted mean of the 6 native 0.25° cells", r.head) && occursin("6 valid cells", r.head)
    @test occursin("when the series was made", r.head); @test endswith(r.head, "1982-12-30 to 1983-01-03: ")
    # a changing number of valid cells: SST only, and the status line says so
    r = region_series(mk2(store = Store2(dts, false, true, false)), m)
    @test r.ok && r.series.sst == Float64.(21:25) && isempty(r.series.an) && isempty(r.series.high)
    @test !r.region.anomaly && occursin("changes from 5 to 6 over the record", r.head) && occursin("5 to 6 valid cells", r.head)
    # store not aligned with the file list: SST only, the usual note
    n1 = calc_calls[]; r = region_series(mk2(aligned = false), m)
    @test r.ok && isempty(r.series.an) && calc_calls[] == n1; @test occursin("could not be computed for this polygon", r.head)
    # calc returning nothing
    r = region_series(mk2(calc = (x, l; gdf = nothing) -> nothing), m); @test r.ok && isempty(r.series.an)
    # every cell missing on every day
    r = region_series(mk2(store = Store2(dts, false, false, true)), m)
    @test !r.ok && r.title == "No native data inside the polygon" && occursin("missing (land or ice) on every day", r.message)
    @test isempty(r.series.sst) && r.xy === nothing
    # a failing read is a result
    r = region_series(mk2(store = Store2(dts, true)), m)
    @test !r.ok && r.title == "Polygon series could not be read" && occursin("could not read the Zarr store: region boom", r.message)
    # the checks come first: nothing is read
    r = region_series(a, falses(1440, 720)); @test !r.ok && r.title == "Polygon series not computed" && occursin("no 0.25° cell centre", r.message)
    @test !region_series(mk2(store = nothing), m).ok
    # progress is passed through
    got = Ref(0.0); region_series(a, m; progress = f -> (got[] = f)); @test got[] == 1.0
    # the result has the same fields as point_series, so the notebook applies it in one way
    @test issubset(keys(point_series(a, 205.1, 25.2, :native)), keys(r))
end

@testset "snapshot_meta" begin
    m = snapshot_meta(mk(FakeStore(:none)), :native, :zarr, :polygon)
    @test m.series_kind == "polygon" && m.series_source == "native" && m.map_source == "zarr" && m.native_store_open
    @test m.record_first_day == "2020-01-31" && m.record_last_day == "2020-02-03"; @test occursin("OISST", m.data_source) && m.units_sst == "degC"
    @test !snapshot_meta(mk(nothing), :box, :files, :box).native_store_open
    @test all(v -> v isa Union{String,Bool}, values(m))
end
