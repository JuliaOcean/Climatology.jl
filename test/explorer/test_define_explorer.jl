# Tests of `define_explorer` and `explorer_stats` (src/OISSTExplorer/entry_points.jl) under CairoMakie, on small synthetic files (no data, no downloads, no browser):
#   julia --startup-file=no --project=<env with Climatology, CairoMakie, NCDatasets> test/explorer/test_define_explorer.jl
# Unlike test_explorer_app.jl these use the real Climatology readers (SST_FILES, SST_coarse_grain, SST_timeseries.calc), not fakes: three daily files
# (2012-12-29 to 31, the real 1440 x 720 grid), a file list and a 10 degree table that cover 1992-2012 (the baseline of the daily climatology is 1992-2011),
# and a monthly climatology file. The native Zarr store is not built here (no Zarr needed): a folder that is not a store checks the fallback.
using Test, Dates, CairoMakie, NCDatasets
CairoMakie.activate!()
import Climatology
import Climatology.OISSTExplorer: define_explorer, explorer_stats

const CSV = Climatology.SST_FILES.CSV
const DataFrame = Climatology.SST_FILES.DataFrame

function make_data(root)
    data = joinpath(root, "data"); stats = joinpath(root, "stats"); mkpath(stats)
    days = [Date(2012, 12, 29), Date(2012, 12, 30), Date(2012, 12, 31)]
    lon = collect(range(0.125, 359.875; length = 1440)); lat = collect(range(-89.875, 89.875; length = 720))
    fname(d) = joinpath(data, Dates.format(d, "yyyymm"), "oisst-avhrr-v02r01.$(Dates.format(d, "yyyymmdd")).nc")
    for (k, d) in enumerate(days)
        mkpath(dirname(fname(d)))
        NCDataset(fname(d), "c") do ds
            defDim(ds, "lon", 1440); defDim(ds, "lat", 720); defDim(ds, "zlev", 1); defDim(ds, "time", 1)
            defVar(ds, "lon", Float32, ("lon",))[:] = lon; defVar(ds, "lat", Float32, ("lat",))[:] = lat
            for nm in ("sst", "anom")
                v = defVar(ds, nm, Float32, ("lon", "lat", "zlev", "time"); deflatelevel = 5); v[:, :, 1, 1] = fill(Float32(k), 1440, 720)
            end
        end
    end
    alldays = collect(Date(1992, 1, 1):Day(1):Date(2012, 12, 31))
    CSV.write(joinpath(data, "oisst_whole_file_list.csv"), DataFrame(fil = fname.(alldays), url = "x", todo = false))
    NCDataset(joinpath(stats, "OISST_mean_monthly_1992_2011.nc"), "c") do ds
        defDim(ds, "lon", 1440); defDim(ds, "lat", 720); defDim(ds, "time", 12)
        v = defVar(ds, "sst", Float32, ("lon", "lat", "time"); deflatelevel = 5)
        for m in 1:12; v[:, :, m] = fill(Float32(m), 1440, 720); end
    end
    tt = [parse(Int, Dates.format(d, "yyyymmdd")) for d in alldays]
    val(d) = Float32(20 + 3 * sin(2pi * dayofyear(d) / 366) + 0.0001 * Dates.value(d - alldays[1]))
    tab = DataFrame(i = vcat(fill(21, length(tt)), fill(36, length(tt))), j = 12, t = vcat(tt, tt), sst = vcat(val.(alldays), val.(alldays) .+ 1))
    CSV.write(joinpath(stats, "lowres_oisst_sst_10.0.csv"), tab)
    return (; data, stats, days)
end

tree(dir) = sort!([relpath(joinpath(r, f), dir) => (filesize(joinpath(r, f)), mtime(joinpath(r, f))) for (r, _, fs) in walkdir(dir) for f in fs])

@testset "define_explorer" begin
    root = mktempdir()
    d = make_data(root)
    before = (tree(d.data), tree(d.stats))
    out = joinpath(root, "out")

    @testset "without a store: files for the map, the 10 degree box table for the series" begin
        r = define_explorer(; data_path = d.data, stats_path = d.stats, output_dir = out)
        @test r.figure isa CairoMakie.Makie.Figure
        @test r.days.dates == d.days
        @test r.source.mode === :local && r.source.input_path == d.data
        @test r.n_cells == 2
        @test r.native.store === nothing && !r.native.aligned
        @test occursin("No native Zarr folder configured", r.native.error)
        h = r.app_handles
        @test h.series_kind[] !== nothing
        @test h.map_used[] === :files                                   # the only map source without a store
        @test h.map_shown[].date == last(d.days)                        # starts on the newest file day

        @testset "explorer_stats says what the figure was made from" begin
            txt = explorer_stats(r)
            @test txt isa String
            @test occursin("days: 3, from 2012-12-29 to 2012-12-31", txt)
            @test occursin("box cells in the averages table: 2", txt)
            @test occursin("--- Details ---", txt) && occursin("--- Activity (newest first) ---", txt)
            @test occursin("Native Zarr store: not available", txt)
            @test occursin("10° box mean", txt)
            @test occursin("Data source: local OISST files (read only)", txt)           # Details
            @test occursin("Native series unavailable: No native Zarr folder configured", replace(txt, r"\s*\n\s+" => " "))   # Activity (wrapped lines joined)
        end
    end

    @testset "a folder that is not a store: the figure is still built, the reason is given, nothing is written there" begin
        notstore = mkpath(joinpath(root, "not_a_store"))
        r = define_explorer(; data_path = d.data, stats_path = d.stats, output_dir = out, zarr_path = notstore)
        @test r.native.store === nothing
        @test !isempty(r.native.error)                                  # Zarr is not loaded here, or the folder is not a store: either way a reason
        @test r.source.zarr_dir == notstore
        txt = replace(explorer_stats(r), r"\s*\n\s+" => " ")            # Activity lines are wrapped: join them
        @test occursin("Time series: 10° box mean", txt)                # the series falls back to the box table
        @test occursin("Native series unavailable:", txt)               # and Activity says why
        @test isempty(readdir(notstore))                                # read only
    end

    @testset "refusals" begin
        @test_throws ErrorException define_explorer(; data_path = joinpath(root, "nothing_here"), stats_path = d.stats, output_dir = out)
        e = try define_explorer(; data_path = joinpath(root, "nothing_here"), stats_path = d.stats, output_dir = out); nothing catch e; e end
        @test e isa ErrorException && occursin("OISST", e.msg)
        empty_stats = mkpath(joinpath(root, "empty_stats"))
        e = try define_explorer(; data_path = d.data, stats_path = empty_stats, output_dir = out); nothing catch e; e end
        @test e isa ErrorException && occursin("Climatology file not found", e.msg)
    end

    @testset "read only: the data and the statistics folders are unchanged, and no output folder was made" begin
        @test (tree(d.data), tree(d.stats)) == before
        @test !ispath(out)
    end
end
