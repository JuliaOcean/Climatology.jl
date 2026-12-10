# Tests of `OISSTNative.plan_days` and `manifest_text` (src/OISSTExplorer/oisst_native_series.jl): which days a native store would hold, and its manifest.csv.
#   julia --startup-file=no --project=<env with Climatology> test/explorer/test_oisst_native_plan.jl
# Only file names are read, so the "daily files" here are empty files in a temporary folder: no NetCDF, no Zarr, no data, nothing outside the temporary folder.
using Test, Dates
import Climatology.OISSTExplorer: OISSTNative

fname(d; prelim = false) = "oisst-avhrr-v02r01.$(Dates.format(d, "yyyymmdd"))$(prelim ? "_preliminary" : "").nc"
function touch_day(root, d; prelim = false)
    dir = joinpath(root, Dates.format(d, "yyyymm")); mkpath(dir)
    p = joinpath(dir, fname(d; prelim)); touch(p); return p
end
listing(root) = sort([relpath(joinpath(r, f), root) for (r, ds, fs) in walkdir(root) for f in vcat(fs, ds)])
sizes(root) = Dict(relpath(joinpath(r, f), root) => (filesize(joinpath(r, f)), mtime(joinpath(r, f))) for (r, _, fs) in walkdir(root) for f in fs)

@testset "plan_days" begin
    mktempdir() do root
        # 2020-01-30 .. 2020-02-03 with 2020-02-01 missing; 2020-02-02 and 2020-02-03 exist as final and preliminary; 2020-02-04 only preliminary
        for d in (Date(2020, 1, 30), Date(2020, 1, 31), Date(2020, 2, 2), Date(2020, 2, 3)); touch_day(root, d); end
        touch_day(root, Date(2020, 2, 2); prelim = true); touch_day(root, Date(2020, 2, 3); prelim = true); touch_day(root, Date(2020, 2, 4); prelim = true)
        mkpath(joinpath(root, "notes")); touch(joinpath(root, "notes", fname(Date(2020, 3, 1))))         # not a YYYYMM folder: ignored
        touch(joinpath(root, "oisst_whole_file_list.csv"))                                                # not a daily file: ignored
        touch(joinpath(root, "202002", "oisst-avhrr-v02r01.20200205.txt"))                                # wrong extension: ignored
        before = sizes(root); lbefore = listing(root)

        p = OISSTNative.plan_days(root; start = Date(2020, 1, 1))
        @test p.dates == [Date(2020, 1, 30), Date(2020, 1, 31), Date(2020, 2, 2), Date(2020, 2, 3), Date(2020, 2, 4)]
        @test p.gaps == [Date(2020, 2, 1)]
        @test p.preliminary == [false, false, false, false, true]                       # final preferred to preliminary; a lone preliminary file is used and flagged
        @test basename.(p.files) == fname.(p.dates[1:4]) ∪ [fname(Date(2020, 2, 4); prelim = true)]
        @test all(isfile, p.files) && all(startswith(root), p.files)                    # the file actually used, as a full path

        # the date range
        q = OISSTNative.plan_days(root; start = Date(2020, 1, 31), stop = Date(2020, 2, 3))
        @test q.dates == [Date(2020, 1, 31), Date(2020, 2, 2), Date(2020, 2, 3)] && q.gaps == [Date(2020, 2, 1)]
        r = OISSTNative.plan_days(root; start = Date(2020, 2, 2), stop = Date(2020, 2, 2)); @test r.dates == [Date(2020, 2, 2)] && isempty(r.gaps) && r.preliminary == [false]
        @test isempty(OISSTNative.plan_days(root; start = Date(2020, 2, 2), stop = Date(2020, 2, 3)).gaps)
        @test OISSTNative.plan_days(root; start = Date(2020, 2, 4)).preliminary == [true]

        # refusals
        @test_throws ArgumentError OISSTNative.plan_days(joinpath(root, "nope"))
        @test_throws ArgumentError OISSTNative.plan_days(root; start = Date(2021, 1, 1))                              # nothing from that day on
        @test_throws ArgumentError OISSTNative.plan_days(root; start = Date(2020, 3, 1), stop = Date(2020, 2, 1))    # start after stop
        @test_throws ArgumentError OISSTNative.plan_days(root; start = Date(1990, 1, 1), stop = Date(1990, 12, 31))   # nothing in the range
        err = try OISSTNative.plan_days(joinpath(root, "nope")); nothing catch e; e end
        @test occursin("nope", sprint(showerror, err))                                                                 # the message names the folder

        # read only: nothing created, renamed or touched
        @test listing(root) == lbefore && sizes(root) == before
    end
    mktempdir() do empty_root
        @test_throws ArgumentError OISSTNative.plan_days(empty_root)                                                  # a folder with no daily file
        @test isempty(readdir(empty_root))
    end
end

@testset "manifest_text" begin
    mktempdir() do root
        for d in (Date(2020, 1, 31), Date(2020, 2, 2)); touch_day(root, d); end
        touch_day(root, Date(2020, 2, 4); prelim = true)
        p = OISSTNative.plan_days(root; start = Date(2020, 1, 1))
        txt = OISSTNative.manifest_text(p)
        @test txt == """
            time_index,date,filename,is_preliminary
            1,2020-01-31,oisst-avhrr-v02r01.20200131.nc,false
            2,2020-02-02,oisst-avhrr-v02r01.20200202.nc,false
            3,2020-02-04,oisst-avhrr-v02r01.20200204_preliminary.nc,true
            """
        @test startswith(txt, OISSTNative.MANIFEST_HEADER * "\n") && endswith(txt, "\n")
        @test !occursin(root, txt) && !occursin("/", txt)                                                              # file names only: no folder, no user name

        # what `open_store` accepts: header as is, four fields per row, indices 1..N, dates strictly increasing, flag "true"/"false"
        lines = split(chomp(txt), '\n'); rows = [split(l, ',') for l in lines[2:end]]
        @test all(length(r) == 4 for r in rows) && [parse(Int, r[1]) for r in rows] == 1:length(rows)
        @test [Date(r[2]) for r in rows] == p.dates && [r[4] == "true" for r in rows] == p.preliminary
        @test issorted([Date(r[2]) for r in rows]) && allunique([Date(r[2]) for r in rows])

        # a bad plan is refused, not written
        @test_throws ArgumentError OISSTNative.manifest_text((dates = p.dates, files = p.files[1:2], preliminary = p.preliminary))
        @test_throws ArgumentError OISSTNative.manifest_text((dates = reverse(p.dates), files = p.files, preliminary = p.preliminary))
        @test_throws ArgumentError OISSTNative.manifest_text((dates = fill(p.dates[1], 3), files = p.files, preliminary = p.preliminary))
    end
end
