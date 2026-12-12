# Optional check of the REAL OISST Explorer figure with the local data and the native Zarr store. Not part of the synthetic tiers of run_tests.jl.
# It replaces check_figure_local.jl of the notebook version (the notebook is gone since 0.7.0; the figure now comes from `define_explorer`).
#
#   OISST_PATH=<daily files folder> OISST_ZARR_OUT=<native Zarr folder> \
#   julia --startup-file=no --project=<env> test/explorer/check_real_data.jl
#
# What it does (headless, CairoMakie by default; no browser, no network, no downloads):
#   builds the figure with `define_explorer` (data, store and climatology file as in the docs), checks the structure (eight control groups, seven export
#   buttons), the start state (map on the last Zarr day, native series, Activity), one native series at a real location, that the output guard refuses the
#   data folders and creates nothing there, the exports into a temporary folder (two dashboards, map, series, JLD2 snapshot), `explorer_stats`, and that
#   the figure renders. It also compares a listing of the data folder and of the store before and after: nothing in them may change.
#   Not covered (still manual, see SMOKE_CHECKLIST.md): mouse events, wheel zoom, pixel layout in a browser, polygons, the GeoJSON and MP4 exports.
#
# <env> needs: Climatology (this checkout, with its extensions: `Pkg.develop(path = ".")` in a COPY of docs/Project.toml and docs/Manifest.toml),
# CairoMakie, NCDatasets, Zarr. This script never edits a Project or Manifest, and needs no FileIO or ImageIO (it reads PNG sizes from the file header).
# The climatology file OISST_mean_monthly_1992_2011.nc and lowres_oisst_sst_10.0.csv must be in ENV["OISST_STATS"] (default: the OISST_PATH folder).
# EXPLORER_CHECK_BACKEND=WGLMakie renders in a browser session instead (it can time out on a busy machine: run it again; WGLMakie must be in <env>).
# Without data, store or packages the script prints why and exits 0 (skipped); a failed check exits 1. EXPLORER_TESTS_STRICT=true makes a skip exit 1.
using Test, Dates

skip_run(why) = (println("SKIPPED: ", why); exit(lowercase(get(ENV, "EXPLORER_TESTS_STRICT", "false")) == "true" ? 1 : 0))

backend = get(ENV, "EXPLORER_CHECK_BACKEND", "CairoMakie")
backend in ("CairoMakie", "WGLMakie") || skip_run("EXPLORER_CHECK_BACKEND must be CairoMakie or WGLMakie (got $(backend))")
data = get(ENV, "OISST_PATH", ""); zarr = get(ENV, "OISST_ZARR_OUT", ""); stats = get(ENV, "OISST_STATS", data)
isdir(data) || skip_run("ENV[\"OISST_PATH\"] is not a folder of daily OISST files")
isdir(zarr) || skip_run("ENV[\"OISST_ZARR_OUT\"] is not the native Zarr folder")
for f in ("OISST_mean_monthly_1992_2011.nc", "lowres_oisst_sst_10.0.csv")
    isfile(joinpath(stats, f)) || skip_run("$(joinpath(stats, f)) not found (set ENV[\"OISST_STATS\"])")
end
for p in ("Climatology", "NCDatasets", "Zarr", backend)
    Base.find_package(p) === nothing && skip_run("package $(p) is not in the project")
end

using Climatology, NCDatasets, Zarr
if backend == "WGLMakie"
    using WGLMakie; WGLMakie.activate!()
else
    using CairoMakie; CairoMakie.activate!()
end
import Climatology.OISSTExplorer: define_explorer, explorer_stats
const JLD2 = Climatology.JLD2

# --- helpers
GROUPS = ["Data", "Time", "Locations", "Display", "Analysis", "Export", "Details", "Activity"]
EXPORT_LABELS = ["Save dashboard as PNG", "Save clean dashboard PNG", "Save map as PNG", "Save series as PNG", "Save data snapshot (JLD2)", "Save animation as MP4", "Save polygon as GeoJSON"]
messages(h) = [e.message for e in h.activity[]]                       # newest first
details_line(h, key) = only(filter(startswith(key), split(h.details_text[], "\n")))
# What a run must not change. The data folder: every name, size and time. The store has about 600,000 chunk files, so only its top level
# (names, sizes and times of the entries, plus the small marker and metadata files and the manifest) is listed; a file created or removed there changes it.
listing_data(d) = sort!([relpath(joinpath(r, f), d) => (filesize(joinpath(r, f)), mtime(joinpath(r, f))) for (r, _, fs) in walkdir(d) for f in fs])
function listing_store(d)
    top = [(e, isdir(joinpath(d, e)) ? mtime(joinpath(d, e)) : (filesize(joinpath(d, e)), mtime(joinpath(d, e)))) for e in sort(readdir(d))]
    arr = [joinpath(d, e) for e in readdir(d) if isdir(joinpath(d, e)) && endswith(e, ".zarr")]          # inside each array folder: only the small marker and metadata files
    small = [(relpath(f, d), read(f, String)) for a in arr for f in (joinpath(a, "_SUCCESS"), joinpath(a, ".zarray")) if isfile(f)]
    push!(small, ("manifest.csv", isfile(joinpath(d, "manifest.csv")) ? read(joinpath(d, "manifest.csv"), String) : ""))
    return (top, small)
end
files_in(d) = ispath(d) ? sort!(String[relpath(joinpath(r, f), d) for (r, _, fs) in walkdir(d) for f in fs]) : String[]
png_size(f) = open(f) do io          # (width, height) from the IHDR chunk; checks the PNG signature
    read(io, 8) == UInt8[0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a] || error("not a PNG: $f")
    skip(io, 8); (Int(ntoh(read(io, UInt32))), Int(ntoh(read(io, UInt32))))
end

t0 = time()
tick(name) = println("  [", round(time() - t0; digits = 1), " s] ", name)     # where the time goes
println("check_real_data: backend $(backend), data $(data), store $(zarr), stats $(stats)")
before = (listing_data(data), listing_store(zarr))
println("  listed the data folder ($(length(before[1])) files) and the top level of the store")
out = mktempdir()

r = define_explorer(; data_path = data, stats_path = stats, zarr_path = zarr, output_dir = out)
h = r.app_handles; fig = r.figure; M = parentmodule(typeof(fig))
println("  figure built in $(round(time() - t0; digits = 1)) s: $(length(r.days.dates)) file days, $(r.n_cells) box cells, store $(r.native.store === nothing ? "none" : length(r.native.store.dates)) days")

@testset "real figure (local data and store)" begin
    @testset "source and structure" begin
        tick("source and structure")
        @test r.figure isa M.Figure
        @test r.source.mode === :local && r.source.input_path == data
        @test r.native.store !== nothing && r.native.aligned && isempty(r.native.error)
        labels = [b.label[] for b in h.group_btns]
        @test [chop(l; head = 2, tail = 0) for l in labels] == GROUPS
        @test h.open_group[] == 3 && count(startswith("▾"), labels) == 1
        @test sort([b.label[] for b in values(h.export_btns)]) == sort(EXPORT_LABELS)
    end

    @testset "start state: the last Zarr day, the native cell, Activity" begin
        tick("start state: the last Zarr day, the native cell, Activity")
        cov = h.zarr_cov
        @test cov !== nothing && cov[2] == r.native.store.dates[end]
        @test h.map_sources == [:zarr, :files] && h.map_source[] === :zarr && h.series_source[] === :native
        @test h.map_shown[].date == cov[2] && h.map_used[] === :zarr && h.refusal[] === nothing && h.clamping[] == false
        @test h.series_kind[] === :native && occursin("(Zarr)", h.series_title[])
        @test h.cursor_text[] == "Cursor: $(cov[2])"
        @test "Data source: local OISST files, read only" in messages(h)
        newer = count(>(cov[2]), r.days.dates)
        newer > 0 ? @test(any(startswith("Zarr store covers $(cov[1]) to $(cov[2])"), messages(h))) : @test(!any(startswith("Zarr store covers"), messages(h)))
        @test occursin("Zarr", h.details_text[])
    end

    @testset "a native series at a real location" begin
        tick("a native series at a real location")
        n0 = length(h.activity[])
        h.go_to_location!("-155, 25")                                  # open ocean, north of Hawaii; 205°E in the data frame
        s = h.raw_series[]
        @test h.series_kind[] === :native && length(s.tx) == length(r.native.store.dates)
        @test count(isfinite, s.an) > 0.99 * length(s.an) && count(isfinite, s.sst) > 0.99 * length(s.sst)
        @test all(-5 .< filter(isfinite, s.an) .< 5) && all(-3 .< filter(isfinite, s.sst) .< 40)       # degC, no raw Int16 or fill values
        @test startswith(details_line(h, "Time series"), "Time series: native")
        @test length(h.activity[]) == n0 + 1 && startswith(h.activity[][1].message, "Point selected: ")
        h.go_to_location!("not a place")                               # a bad text goes back to the last valid one, with a warning
        @test h.activity[][1].severity === :warning && h.series_kind[] === :native
    end

    @testset "the output guard refuses the data folders and creates nothing" begin
        tick("the output guard refuses the data folders and creates nothing")
        for d in (data, joinpath(data, "new"), zarr, joinpath(zarr, "new"), stats, joinpath(stats, "new"), dirname(data), "")
            for k in (:map, :series, :data, :dashboard, :dashboard_clean)
                res = h.run_export(k, d); @test !res.ok && res.file == "" && startswith(res.message, "Not saved")
            end
        end
        lnk = joinpath(out, "lnk"); symlink(data, lnk)                  # a link into the data folder is the data folder
        @test !h.run_export(:map, joinpath(lnk, "new")).ok
        @test !ispath(joinpath(data, "new")) && !ispath(joinpath(zarr, "new")) && !ispath(joinpath(out, "exports"))
    end

    @testset "exports into a temporary folder" begin
        tick("exports into a temporary folder")
        good = joinpath(out, "exports", "sub")
        blks = [b for b in fig.content if b isa M.Button || b isa M.Label]          # visibility and column sizes must be the same after the exports
        vis(b) = b isa M.Label ? b.visible[] : b.blockscene.visible[]
        vis0 = map(vis, blks); cols0 = copy(fig.layout.colsizes)
        for k in (:dashboard, :dashboard_clean, :map, :series, :data)
            res = h.run_export(k, good); @test res.ok && isfile(res.file) && filesize(res.file) > 1000 && res.message == "Saved " * basename(res.file)
        end
        files = files_in(good)
        @test length(files) == 5 && !any(startswith(basename(f), ".tmp_") for f in files)
        pick(p) = joinpath(good, only(filter(f -> startswith(basename(f), p), files)))
        clean = pick("oisst_dashboard_clean")
        plain = joinpath(good, only(filter(f -> startswith(basename(f), "oisst_dashboard_") && !startswith(basename(f), "oisst_dashboard_clean"), files)))
        area(f) = prod(png_size(f))
        @test png_size(clean) == png_size(plain) && read(clean) != read(plain)      # same size (the figure is not resized), different pixels (no controls)
        @test area(pick("oisst_map")) < area(plain) && area(pick("oisst_series")) < area(plain)
        jf = pick("oisst_data_")
        ks = JLD2.jldopen(f -> collect(keys(f)), jf)
        @test all(in(ks), ["meta", "map", "series", "selection", "display", "cursor"]) && issubset(Set(ks), Set(["meta", "map", "series", "selection", "display", "cursor", "polygon"]))
        meta = JLD2.load(jf, "meta"); @test meta["schema_version"] == 1 && haskey(meta, "provenance")
        @test length(JLD2.load(jf, "series")["tx"]) == length(r.native.store.dates)
        @test map(vis, blks) == vis0 && fig.layout.colsizes == cols0                  # the layout is back after both dashboard saves
    end

    @testset "explorer_stats and the render" begin
        tick("explorer_stats and the render")
        txt = explorer_stats(r)
        @test occursin("--- Details ---", txt) && occursin("--- Activity (newest first) ---", txt) && occursin("days: $(length(r.days.dates))", txt)
        img = M.colorbuffer(fig); @test size(img, 1) > 500 && size(img, 2) > 1000
    end

    @testset "read only: the data folder and the store are unchanged" begin
        tick("read only: the data folder and the store are unchanged")
        @test listing_data(data) == before[1]
        @test listing_store(zarr) == before[2]
    end
end

rm(out; recursive = true, force = true)
println("check_real_data: done in $(round(time() - t0; digits = 1)) s")
