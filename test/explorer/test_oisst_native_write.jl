# Tests of `OISSTNative.write_store` and `verify_store` (ext/ClimatologyZarrExt.jl) on small synthetic daily files. No data, no network; everything is written under temporary folders.
#   julia --startup-file=no --project=<env with Climatology, Zarr, NCDatasets> test/explorer/test_oisst_native_write.jl
# The source: 32 daily NetCDF files on the real 1440 x 720 grid (packed Int16, a fill block in one corner, as OISST), 2020-01-01 to 2020-02-02 with 2020-01-20 missing, so the
# store has one full 30-day chunk and a short one. 2020-01-10 exists as a final and as a (different) preliminary file; the last day only as a preliminary file.
# What is checked: the values (every day equal to its source, fill included), the reader on the result, the manifest, the array metadata, `verify_store` on good and altered
# stores, every refusal (each leaves no finished store), a failure half-way, a fake `read_day`, the messages when Zarr or NCDatasets is not loaded (a fresh process), and
# that the source folder is not touched. Run it with Zarr 0.10 and 0.11 (the store has to be the same).
using Test, Dates, NCDatasets, Zarr
import Climatology.OISSTExplorer: OISSTNative

const NLON, NLAT = OISSTNative.NLON, OISSTNative.NLAT
const FILLV = OISSTNative.RAW_FILL

# ---- the source files ---------------------------------------------------------------------------------------------------------------------
fname(d; prelim = false) = "oisst-avhrr-v02r01.$(Dates.format(d, "yyyymmdd"))$(prelim ? "_preliminary" : "").nc"
fpath(root, d; prelim = false) = joinpath(root, Dates.format(d, "yyyymm"), fname(d; prelim))

# the raw field of "day k": smooth, a fill block in the corner (land), and k shifts the values so that days differ
function raw_field(k)
    raw = Int16.(round.(1500 .+ 800 .* sin.(range(0, 6; length = NLON)) .* cos.(range(0, 3; length = NLAT))' .+ k))
    raw[1:200, 1:50] .= FILLV
    return raw
end

function write_day(path, raw; T = Int16, fillv = FILLV, scale = 0.01f0, offset = 0.0f0)
    mkpath(dirname(path))
    NCDataset(path, "c") do ds
        nx, ny = size(raw)
        defDim(ds, "lon", nx); defDim(ds, "lat", ny); defDim(ds, "zlev", 1); defDim(ds, "time", 1)
        v = defVar(ds, "sst", T, ("lon", "lat", "zlev", "time");
                   attrib = Pair{String,Any}["_FillValue" => T(fillv), "scale_factor" => scale, "add_offset" => offset, "units" => "Celsius"],
                   deflatelevel = 4, shuffle = true)
        v.var[:, :, 1, 1] = raw
    end
    return path
end

# a reader of the test's own (raw Int16 and the three attributes), and wrappers that change what it returns for one day
function my_read_day(path)
    NCDataset(path) do ds
        v = ds["sst"].var
        (raw = Array(v[:, :, 1, 1]), fill = v.attrib["_FillValue"], scale = v.attrib["scale_factor"], offset = v.attrib["add_offset"])
    end
end
altered(read_day, tag, g) = path -> (r = read_day(path); occursin(tag, basename(path)) ? g(r) : r)

function fake_read(p)         # no file is opened: the "day" in the file name decides the values
    day = Date(match(r"\.(\d{8})", basename(p))[1], dateformat"yyyymmdd")
    (raw = fill(Int16(10 * Dates.day(day)), NLON, NLAT), fill = Int16(-999), scale = 0.01f0, offset = 0.0f0)
end

caught(f) = try f(); nothing catch err; err end
msg(e) = e === nothing ? "" : sprint(showerror, e)
snapshot(root) = Dict(relpath(joinpath(r, x), root) => (isdir(joinpath(r, x)) ? :dir : (filesize(joinpath(r, x)), mtime(joinpath(r, x)))) for (r, ds, fs) in walkdir(root) for x in vcat(ds, fs))

# ---- build the source once ----------------------------------------------------------------------------------------------------------------
root = mktempdir(); data = joinpath(root, "data")
kof(d) = Dates.value(d - Date(2020, 1, 1)) + 1
dates = filter(!=(Date(2020, 1, 20)), collect(Date(2020, 1, 1):Day(1):Date(2020, 2, 2)))       # 32 days, one missing
@assert length(dates) == 32
expected = Dict(d => raw_field(kof(d)) for d in dates)
for d in dates
    write_day(fpath(data, d; prelim = d == last(dates)), expected[d])
end
write_day(fpath(data, Date(2020, 1, 10); prelim = true), raw_field(kof(Date(2020, 1, 10)) + 100))   # the final file must win
data_before = snapshot(data)

sd = joinpath(root, "out", "store")
store = joinpath(sd, OISSTNative.STORE_NAME)
res = OISSTNative.write_store(; data_path = data, store_dir = sd, verbose = false)

@testset "write_store: result and what is on disk" begin
    @test res.ndays == 32 && res.first == Date(2020, 1, 1) && res.last == Date(2020, 2, 2)
    @test res.gaps == [Date(2020, 1, 20)] && res.preliminary == 1                                   # the final file of 01-10 is used, only the last day is preliminary
    @test res.verified && res.compared == 20
    @test res.store_path == store && res.manifest_path == joinpath(sd, "manifest.csv") && isfile(res.manifest_path)
    @test sort(readdir(sd)) == ["manifest.csv", "sst_30x30x30.zarr"]                                 # no .partial, no .tmp
    @test sort(filter(f -> startswith(f, ".") || startswith(f, "_"), readdir(store))) == [".zarray", ".zattrs", "_SUCCESS"]
    @test count(f -> !startswith(f, ".") && !startswith(f, "_"), readdir(store)) == 48 * 24 * 2      # (1440/30) x (720/30) chunks, two time chunks: each written once
    @test res.bytes == sum(filesize(joinpath(r, f)) for (r, _, fs) in walkdir(store) for f in fs) && res.bytes > 0
end

@testset "round trip: every day equals its source, fill included" begin
    s = OISSTNative.open_store(sd)
    @test size(s.array) == (NLON, NLAT, 32) && eltype(s.array) == Int16
    @test s.dates == dates && s.prelim == [d == last(dates) for d in dates]
    @test all(Array(s.array[:, :, t]) == expected[dates[t]] for t in 1:32)
    @test count(==(FILLV), Array(s.array[:, :, 5])) == 200 * 50
    @test Array(s.array[:, :, 10]) == raw_field(kof(Date(2020, 1, 10)))                              # the final file, not the preliminary one
end

@testset "the reader on the written store" begin
    s = OISSTNative.open_store(sd)
    for (i, j) in ((700, 400), (5, 5))                                                               # an ocean cell and a fill cell
        c = OISSTNative.cell_at(0.125 + 0.25 * (i - 1), -89.875 + 0.25 * (j - 1)); @test (c.i, c.j) == (i, j)
        @test isequal(OISSTNative.series(s, c), Float32[OISSTNative.decode(expected[d][i, j]) for d in dates])
    end
    @test all(isnan, OISSTNative.series(s, OISSTNative.cell_at(0.125 + 0.25 * 4, -89.875 + 0.25 * 4)))
    @test isequal(OISSTNative.map_day(s, 31), OISSTNative.decode.(expected[dates[31]]))
    @test OISSTNative.time_index(s, Date(2020, 1, 20)) === nothing && OISSTNative.time_index(s, Date(2020, 1, 21)) == 20
end

@testset "manifest.csv" begin
    lines = readlines(joinpath(sd, "manifest.csv"))
    @test lines[1] == "time_index,date,filename,is_preliminary" && length(lines) == 33
    @test lines[2] == "1,2020-01-01,oisst-avhrr-v02r01.20200101.nc,false"
    @test lines[11] == "10,2020-01-10,oisst-avhrr-v02r01.20200110.nc,false"                         # final preferred
    @test lines[21] == "20,2020-01-21,oisst-avhrr-v02r01.20200121.nc,false"                         # the missing day has no row, the index goes on
    @test lines[33] == "32,2020-02-02,oisst-avhrr-v02r01.20200202_preliminary.nc,true"
    txt = read(joinpath(sd, "manifest.csv"), String)
    @test !occursin("/", txt) && !occursin(root, txt)                                                  # file names only
end

@testset "array metadata and attributes" begin
    za = read(joinpath(store, ".zarray"), String)
    @test occursin(r"\"chunks\"\s*:\s*\[\s*30\s*,\s*30\s*,\s*30\s*\]", za)
    @test occursin(r"\"shape\"\s*:\s*\[\s*32\s*,\s*720\s*,\s*1440\s*\]", za)                         # stored in row order
    @test occursin(r"\"dtype\"\s*:\s*\"<i2\"", za) && occursin(r"\"zarr_format\"\s*:\s*2", za) && occursin(r"\"fill_value\"\s*:\s*null", za)
    @test occursin(r"\"cname\"\s*:\s*\"lz4\"", za) && occursin(r"\"clevel\"\s*:\s*5", za) && occursin(r"\"shuffle\"\s*:\s*1", za)
    @test occursin(r"\"dimension_separator\"\s*:\s*\"\.\"", za)
    zt = read(joinpath(store, ".zattrs"), String)
    @test occursin(r"\"scale_factor\"\s*:\s*0\.01\b", zt) && occursin(r"\"_FillValue\"\s*:\s*-999\b", zt) && occursin(r"\"add_offset\"\s*:\s*0\.0\b", zt) && occursin("Celsius", zt)
    @test !occursin("/", zt) && !occursin(root, zt) && !occursin(homedir(), zt)                       # no path, no user name
end

@testset "verify_store" begin
    v = OISSTNative.verify_store(sd; data_path = data)
    @test v.ok && isempty(v.problems) && v.ndays == 32 && v.compared == 20 && !v.structure_only
    va = OISSTNative.verify_store(sd; data_path = data, all_days = true); @test va.ok && va.compared == 32
    vs = OISSTNative.verify_store(sd); @test vs.ok && vs.structure_only && vs.compared == 0

    bad = joinpath(root, "bad"); cp(sd, bad)                                                          # two altered places: day 17 (one cell) and the last day (11 cells)
    z = Zarr.zopen(joinpath(bad, OISSTNative.STORE_NAME), "w"); z[10, 10, 17] = Int16(1); z[500:510, 300, 32] = fill(Int16(7), 11)
    vb = OISSTNative.verify_store(bad; data_path = data, all_days = true)
    @test !vb.ok && length(vb.problems) == 2
    @test any(p -> occursin("2020-01-17", p) && occursin("1 of 1036800 cells differ", p) && occursin("(10, 10)", p), vb.problems)
    @test any(p -> occursin("2020-02-02", p) && occursin("11 of 1036800 cells differ", p), vb.problems)
    v2 = OISSTNative.verify_store(bad; data_path = data, days = 2)                                    # the first and the last day: the last one is altered
    @test !v2.ok && length(v2.problems) == 1 && occursin("2020-02-02", only(v2.problems))
    @test OISSTNative.verify_store(bad).ok                                                            # structure only: the values are not looked at

    badman = joinpath(root, "badman"); cp(sd, badman); mp = joinpath(badman, "manifest.csv")           # a row whose date or flag disagrees with its file name
    txt = read(mp, String)
    txt = replace(txt, "5,2020-01-05,oisst-avhrr-v02r01.20200105.nc,false" => "5,2020-01-05,oisst-avhrr-v02r01.20200106.nc,false")
    txt = replace(txt, "32,2020-02-02,oisst-avhrr-v02r01.20200202_preliminary.nc,true" => "32,2020-02-02,oisst-avhrr-v02r01.20200202_preliminary.nc,false")
    write(mp, txt)
    vm = OISSTNative.verify_store(badman)
    @test !vm.ok && length(vm.problems) == 2 && any(p -> occursin("row 5", p) && occursin("date", p), vm.problems) && any(p -> occursin("row 32", p) && occursin("preliminary", p), vm.problems)

    nos = joinpath(root, "nosuccess"); cp(sd, nos); rm(joinpath(nos, OISSTNative.STORE_NAME, "_SUCCESS"))
    vn = OISSTNative.verify_store(nos); @test !vn.ok && occursin("_SUCCESS", only(vn.problems)) && vn.ndays == 0
    vf = OISSTNative.verify_store(joinpath(root, "nope")); @test !vf.ok && vf.ndays == 0 && !isempty(vf.problems)

    other = mktempdir()                                                                               # a folder without the source files
    vo = OISSTNative.verify_store(sd; data_path = other); @test !vo.ok && length(vo.problems) == 20 && all(p -> occursin("is not in", p), vo.problems)
    @test !OISSTNative.verify_store(sd; data_path = joinpath(root, "nodata")).ok

    vc = OISSTNative.verify_store(sd; data_path = data, all_days = true,                              # the source changed after the store was written
                                  read_day = altered(my_read_day, "20200110", r -> merge(r, (raw = r.raw .+ Int16(1),))))
    @test !vc.ok && length(vc.problems) == 1 && occursin("2020-01-10", only(vc.problems)) && occursin("1036800 of 1036800", only(vc.problems))

    vx = OISSTNative.verify_store(sd; data_path = data, read_day = p -> error("boom"))                  # a reader that fails: reported, not thrown
    @test !vx.ok && length(vx.problems) == 20 && all(p -> occursin("boom", p), vx.problems)
end

@testset "a store that fails its own check is refused by open_store" begin
    n = Ref(0)
    flip(path) = (r = my_read_day(path); n[] += 1; n[] > 32 ? merge(r, (raw = r.raw .+ Int16(1),)) : r)     # the 32 reads of the writing pass are right, the check's reads are not
    sdf = joinpath(root, "failed_check")
    e = caught(() -> OISSTNative.write_store(; data_path = data, store_dir = sdf, verbose = false, read_day = flip))
    @test e isa ErrorException && occursin("did not pass the check", msg(e)) && occursin("_FAILED_CHECK", msg(e)) && occursin("cells differ", msg(e))
    @test isfile(joinpath(sdf, OISSTNative.STORE_NAME, "_FAILED_CHECK")) && !isfile(joinpath(sdf, OISSTNative.STORE_NAME, "_SUCCESS"))
    @test isfile(joinpath(sdf, "manifest.csv"))                                                       # nothing was deleted
    @test_throws ErrorException OISSTNative.open_store(sdf)
    @test !OISSTNative.write_store(; data_path = data, store_dir = joinpath(root, "no_check"), verbose = false, verify = false).verified
end

@testset "refusals of the store folder: nothing is created or changed" begin
    ne = joinpath(root, "notempty"); mkpath(ne); touch(joinpath(ne, "x")); before = snapshot(ne)
    for (what, dir) in (("not empty", ne), ("an existing store", sd), ("the data folder", data), ("inside the data folder", joinpath(data, "new")),
                        ("a month folder of the data", joinpath(data, "202001")))
        e = caught(() -> OISSTNative.write_store(; data_path = data, store_dir = dir, verbose = false))
        @test e isa ArgumentError
    end
    @test snapshot(ne) == before && !ispath(joinpath(data, "new"))
    @test occursin("not empty", msg(caught(() -> OISSTNative.write_store(; data_path = data, store_dir = ne, verbose = false))))
    @test occursin("data folder", msg(caught(() -> OISSTNative.write_store(; data_path = data, store_dir = joinpath(data, "new"), verbose = false))))

    afile = joinpath(root, "afile"); touch(afile)                                                     # a file where the folder should be
    @test occursin("not a folder", msg(caught(() -> OISSTNative.write_store(; data_path = data, store_dir = afile, verbose = false))))

    if !Sys.iswindows()                                                                               # links into the data folder
        symlink(data, joinpath(root, "link")); symlink(joinpath(data, "202001"), joinpath(root, "link2"))
        for dir in (joinpath(root, "link", "new"), joinpath(root, "link2"), joinpath(root, "link2", "new"))
            e = caught(() -> OISSTNative.write_store(; data_path = data, store_dir = dir, verbose = false))
            @test e isa ArgumentError && occursin("data folder", msg(e))
        end
        @test !ispath(joinpath(data, "new")) && !ispath(joinpath(data, "202001", "new"))
    end
    @test_throws ArgumentError OISSTNative.write_store(; data_path = joinpath(root, "nodata"), store_dir = joinpath(root, "x1"), verbose = false)
    @test_throws ArgumentError OISSTNative.write_store(; data_path = data, store_dir = joinpath(root, "x2"), start = Date(2021, 1, 1), verbose = false)
    @test !ispath(joinpath(root, "x1")) && !ispath(joinpath(root, "x2"))
end

@testset "refusals of a source file: the first day stops the run before anything is created" begin
    for (tag, g, word) in (("dtype", r -> merge(r, (raw = Float32.(r.raw),)), "Int16"), ("size", r -> merge(r, (raw = r.raw[1:10, 1:10],)), "size"),
                           ("fill", r -> merge(r, (fill = Int16(-9999),)), "_FillValue"), ("scale", r -> merge(r, (scale = 0.02f0,)), "scale_factor"),
                           ("offset", r -> merge(r, (offset = 1.0f0,)), "add_offset"))
        sdx = joinpath(root, "first_" * tag)
        e = @test_logs caught(() -> OISSTNative.write_store(; data_path = data, store_dir = sdx, verbose = false, read_day = altered(my_read_day, "20200101", g)))
        @test e isa ArgumentError && occursin("oisst-avhrr-v02r01.20200101.nc", msg(e)) && occursin(word, msg(e))
        @test !ispath(sdx)
    end
    # the same checks on real files, through the default reader
    for (name, mk, word) in (("float", p -> write_day(p, Float32.(raw_field(1)); T = Float32), "Int16"), ("tiny", p -> write_day(p, raw_field(1)[1:10, 1:10]), "size"),
                             ("fill", p -> write_day(p, raw_field(1); fillv = Int16(-9999)), "_FillValue"), ("scale", p -> write_day(p, raw_field(1); scale = 0.02f0), "scale_factor"),
                             ("offset", p -> write_day(p, raw_field(1); offset = 1.0f0), "add_offset"))
        dd = joinpath(root, "badsrc_" * name); mk(fpath(dd, Date(2020, 3, 1))); sdx = joinpath(root, "badsrc_out_" * name)
        e = @test_logs caught(() -> OISSTNative.write_store(; data_path = dd, store_dir = sdx, verbose = false))
        @test e isa ArgumentError && occursin("oisst-avhrr-v02r01.20200301.nc", msg(e)) && occursin(word, msg(e))
        @test !ispath(sdx)
    end
end

@testset "a failure half-way leaves an unfinished folder that nothing accepts" begin
    for (tag, g, word) in (("dtype", r -> merge(r, (raw = Float32.(r.raw),)), "Int16"), ("fill", r -> merge(r, (fill = Int16(-9999),)), "_FillValue"))
        sdx = joinpath(root, "late_" * tag); partial = joinpath(sdx, OISSTNative.STORE_NAME * ".partial")
        # day 31 (2020-02-01) is the first of the second time chunk: the first block of 30 days has been written when it fails
        e = @test_logs (:warn, r"unfinished") match_mode = :any caught(() -> OISSTNative.write_store(; data_path = data, store_dir = sdx, verbose = false,
                                                                                                      read_day = altered(my_read_day, "20200201", g)))
        @test e isa ArgumentError && occursin("oisst-avhrr-v02r01.20200201.nc", msg(e)) && occursin(word, msg(e))
        @test isdir(partial) && !isfile(joinpath(partial, "_SUCCESS"))
        @test !ispath(joinpath(sdx, OISSTNative.STORE_NAME)) && !ispath(joinpath(sdx, "manifest.csv"))   # no finished store, no manifest
        @test_throws ErrorException OISSTNative.open_store(sdx)
        before = snapshot(sdx)
        e2 = caught(() -> OISSTNative.write_store(; data_path = data, store_dir = sdx, verbose = false))   # a new run in the same folder is refused, nothing is deleted
        @test e2 isa ArgumentError && occursin("unfinished", msg(e2)) && snapshot(sdx) == before
    end
end

@testset "start, stop and an existing empty folder" begin
    sds = joinpath(root, "small"); mkpath(sds)                                                       # an empty folder is accepted
    r = OISSTNative.write_store(; data_path = data, store_dir = sds, start = Date(2020, 1, 5), stop = Date(2020, 1, 12), verbose = false)
    @test r.ndays == 8 && r.first == Date(2020, 1, 5) && r.last == Date(2020, 1, 12) && isempty(r.gaps) && r.preliminary == 0 && r.compared == 8
    s = OISSTNative.open_store(sds)
    @test size(s.array) == (NLON, NLAT, 8) && s.dates == collect(Date(2020, 1, 5):Day(1):Date(2020, 1, 12))
    @test all(Array(s.array[:, :, t]) == expected[s.dates[t]] for t in 1:8)
end

@testset "read_day: no NetCDF reader needed" begin
    src = mktempdir(); out = mktempdir()
    for d in (Date(2020, 5, 3), Date(2020, 5, 4), Date(2020, 5, 6)); p = fpath(src, d); mkpath(dirname(p)); touch(p); end    # empty files: never opened
    r = OISSTNative.write_store(; data_path = src, store_dir = joinpath(out, "s"), verbose = false, read_day = fake_read)
    @test r.ndays == 3 && r.gaps == [Date(2020, 5, 5)] && r.verified && r.compared == 3
    s = OISSTNative.open_store(joinpath(out, "s"))
    @test s.dates == [Date(2020, 5, 3), Date(2020, 5, 4), Date(2020, 5, 6)]
    @test Array(s.array[:, :, 1]) == fill(Int16(30), NLON, NLAT) && Array(s.array[:, :, 3]) == fill(Int16(60), NLON, NLAT)
end

@testset "messages when Zarr or NCDatasets is not loaded (a fresh process)" begin
    src = mktempdir(); touch(begin p = fpath(src, Date(2020, 5, 3)); mkpath(dirname(p)); p end)
    out = joinpath(mktempdir(), "s")
    script = joinpath(mktempdir(), "child.jl")
    write(script, """
        using Climatology
        const N = Climatology.OISSTExplorer.OISSTNative
        data, sd = ARGS
        try; N.write_store(; data_path = data, store_dir = sd); catch e; println("A: ", sprint(showerror, e)); end
        try; N.verify_store(sd); catch e; println("A2: ", sprint(showerror, e)); end
        using Zarr
        try; N.write_store(; data_path = data, store_dir = sd); catch e; println("B: ", sprint(showerror, e)); end
        println("C: ", ispath(sd))
        """)
    lp = get(ENV, "JULIA_LOAD_PATH", nothing); env = copy(ENV)
    lp === nothing || occursin("@stdlib", lp) || (env["JULIA_LOAD_PATH"] = lp * (Sys.iswindows() ? ";" : ":") * "@stdlib")
    o = readchomp(setenv(`$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $script $src $out`, env))
    @test occursin(r"A: .*write_store.*needs Zarr"s, o) && occursin(r"A2: .*verify_store.*needs Zarr"s, o)    # the hint after the MethodError
    @test occursin(r"B: .*needs NCDatasets"s, o)                                                               # Zarr loaded, the reader is not
    @test occursin("C: false", o)                                                                              # nothing was created
end

@testset "the source folder is unchanged" begin
    @test snapshot(data) == data_before        # same files, sizes and modification times after all of the above
end
