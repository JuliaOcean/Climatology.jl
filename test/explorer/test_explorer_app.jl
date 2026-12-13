# Tests of the interactive figure function `build_explorer` (explorer_app.jl) under CairoMakie, with fake data (no data, no downloads, no browser):
#   julia --startup-file=no --project=<env with Climatology, CairoMakie, NCDatasets> test/explorer/test_explorer_app.jl
# The fakes are in test_fixtures.jl (`AppFixtures.app_kwargs`): 9 file days 2020-01-28 to 2020-02-05, a fake Zarr store that ends on 2020-02-02, and the real
# 1440 x 720 grid. The Zarr map of time index t is 9 + t, the climatology of month m is m (the value at the middle of the month, interpolated in time between
# the middles), so the anomaly map of 2020-02-02 (index 6) is 15 minus 1 + (1.5 / 29 + 0.5) = 13.448 (`zanom`, below).
# A first build takes about 20 s (compilation), the next ones under a second, so each group of tests builds once and reuses the figure.
# What only a browser can show (mouse events, pixel widths, Pluto's reactivity) is not here: see test/explorer/SMOKE_CHECKLIST.md.
using Test, Dates, CairoMakie, NCDatasets
using CairoMakie.Makie
CairoMakie.activate!()
import Climatology

import Climatology.OISSTExplorer: ExplorerCore, OISSTAdapter, build_explorer   # the package modules and the entry point; its method is in the extension, loaded with CairoMakie
using .OISSTAdapter
include(joinpath(@__DIR__, "test_fixtures.jl"))
using .AppFixtures

# The handles the tests below read (every `h.<name>`). Pinned by name, so adding a handle to the figure does not break the suite; removing or renaming one does.
# (It used to be `length(h) == 86`.)
blur!(tb) = (tb.focused[] = true; tb.focused[] = false)          # click in the box, then elsewhere: the box loses the focus

const HANDLE_NAMES = (:series_ylabel, :ts_height, :ylabel_text, :ylabel_size, :marks_toggle, :anom_color, :sst_color, :poly_color, :cursor_inset, :activity, :anom_level, :anom_level_box, :apply_range!, :ax_sst, :ax_ts, :box_xy, :clamping, :play_btn, :cycle_toggle, :speed_hint, :speed_box, :playing, :play_speed, :start_play!, :stop_play!, :apply_speed!, :centre, :centre_box, :set_centre!, :apply_centre!, :class_menu, :classify, :controls, :cursor_text, :day_live, :day_slider, :density_two, :details_text, :extremes_on, :group_btns, :last_export, :loc_box, :map_loaded, :map_shown, :map_source, :map_sources, :map_status, :map_used, :mode_menu, :nday, :nday_menu, :notice!, :open_group, :ov, :pdf1, :pdf2, :poly_series_btn, :poly_series_busy, :poly_stat_text, :range_box, :raw_series, :refusal, :req_xy, :sel_variable, :select_at!, :select_epoch, :series_col, :series_desc, :series_insert_obs, :series_kind, :series_menu, :series_mode, :series_pts, :series_shown, :series_source, :series_tag, :series_title, :series_where, :sst_level, :sst_level_box, :sst_pts, :tools, :var_menu, :view_range, :zarr_cov)

# The geometry in these tests (clicks, polygon vertices, display longitudes such as 150 or 205) was written for the map centred on 20 degE
# (-160...200). They build with centre = 20 unless a test says otherwise; the default centre (-160) and 180 have their own testsets at the end.
# The Zarr anomaly map of a day: 9 + its time index, minus the monthly climatology of that day (month m holds m at the middle of the month; day d of n is at (d - 0.5) / n).
fclim(d) = (p = (Dates.day(d) - 0.5) / Dates.daysinmonth(d); p >= 0.5 ? Dates.month(d) + (p - 0.5) : Dates.month(d) - 1 + (p + 0.5))
zanom(d) = Float32(9 + findfirst(==(d), DAYS) - fclim(d))
isz(d) = isapprox(zanom(d); atol = 1e-4)           # all(isz(d), field): the field is the Zarr anomaly of day d
# The NetCDF anomaly map of a day: the fake file holds its file number (day index in DAYS), minus the same interpolated climatology.
fanom(d) = Float32(findfirst(==(d), DAYS) - fclim(d))
isf(d) = isapprox(fanom(d); atol = 1e-4)
build(; centre = 20.0, kw...) = build_explorer(; app_kwargs(; kw...)..., jld2 = Climatology.JLD2, centre = centre)
messages(h) = [e.message for e in h.activity[]]                  # newest first

const GROUPS = ["Data", "Time", "Locations", "Display", "Analysis", "Export", "Details", "Activity"]

@testset "build_explorer: the figure and what it returns" begin
    app = build(); h = app.handles
    @test app.fig isa Figure && app.ax_map isa Axis && app.ax_pdf isa Axis
    @test keys(app) == (:fig, :ax_map, :map_obs, :save_clean, :export_png, :ax_pdf, :handles)
    @test all(in(keys(h)), HANDLE_NAMES) && h.activity === app.export_png.activity && h.map_status === app.export_png.status
    @test sort(collect(keys(app.export_png))) == sort([:run, :map_name, :series_name, :data_name, :dashboard_name, :snapshot, :buttons, :status, :activity, :log])
    @test sort([b.label[] for b in values(app.export_png.buttons)]) ==
          sort(["Save dashboard as PNG", "Save clean dashboard PNG", "Save map as PNG", "Save series as PNG", "Save data snapshot (JLD2)", "Save animation as MP4", "Save polygon as GeoJSON"])
    img = Makie.colorbuffer(app.fig); @test size(img, 1) > 500 && size(img, 2) > 1000                  # it renders
    # a second build in the same process is a different figure with the same start state
    app2 = build(); @test app2.fig !== app.fig && app2.handles.map_shown[].date == h.map_shown[].date
end

@testset "build_explorer: the days on the slider are the adapter's time axis (S3a), not the `days` argument" begin
    kw = app_kwargs()
    ax = Climatology.TimeAxes
    @test ax.TimeAxis === typeof(Climatology.OISSTExplorer.OISSTAdapter.time_axis(kw.adapter.data)).name.wrapper
    h = build_explorer(; kw..., jld2 = Climatology.JLD2).handles
    @test h.day_slider.range[] == 1:length(Climatology.OISSTExplorer.OISSTAdapter.time_axis(kw.adapter.data))
    # the same adapter data with a `days` argument that disagrees (a shorter list): the slider still follows the adapter's axis
    short = (; kw..., days = (dates = kw.days.dates[1:3], files = kw.days.files[1:3]))
    hs = build_explorer(; short..., jld2= Climatology.JLD2).handles
    @test hs.day_slider.range[] == 1:9 && hs.day_slider.range[] == h.day_slider.range[]
    # a record with a missing day builds, with the slider over the days that exist
    d9 = kw.days.dates; hole = d9[[1, 2, 3, 5, 6, 7, 8, 9]]                           # 2020-01-31 is not in the record
    data = Climatology.OISSTExplorer.OISSTAdapter.OISSTAdapterData(; days = (dates = hole, files = ["f$(k).nc" for k in 1:8], preliminary = falses(8)), native = kw.native,
        file_climatology = kw.adapter.data.file_climatology, calc = kw.adapter.data.calc, box_series = kw.adapter.data.box_series, map_data = kw.adapter.data.map_data)
    @test ax.gaps(Climatology.OISSTExplorer.OISSTAdapter.time_axis(data)) == [d9[4]]
    hg = build_explorer(; kw..., adapter = (mod = kw.adapter.mod, data = data), jld2 = Climatology.JLD2).handles
    @test hg.day_slider.range[] == 1:8
end

@testset "build_explorer: the eight control groups, Locations open at the start" begin
    h = build().handles
    @test length(h.group_btns) == 8
    labels = [b.label[] for b in h.group_btns]
    @test [chop(l; head = 2, tail = 0) for l in labels] == GROUPS                                       # without the "▸ " or "▾ " mark
    @test h.open_group[] == 3 && labels[3] == "▾ Locations" && count(startswith("▾"), labels) == 1 && count(startswith("▸"), labels) == 7
end

@testset "build_explorer: start state with a Zarr store (the last Zarr day, not the newest file day)" begin
    app = build(); h = app.handles
    @test h.map_sources == [:zarr, :files] && h.map_source[] === :zarr && h.series_source[] === :native
    @test h.day_slider.value[] == 6 && h.day_live[] == 6 && h.day_slider.range[] == 1:9                    # 2020-02-02; the files go on to 02-05
    @test h.map_shown[] == (date = Date(2020, 2, 2), variable = "anom_recompute") && h.map_used[] === :zarr
    @test app.map_obs.title[] == "Monthly-climatology anomaly, 2020-02-02"
    @test all(isz(Date(2020, 2, 2)), app.map_obs.z[]) && size(app.map_obs.z[]) == (1440, 720)                       # Zarr 15 minus the climatology of 2 February (1.55)
    @test app.map_obs.colorrange[] == (-4.0, 4.0) && app.map_obs.units[] == "degC"
    @test h.map_loaded[] == (6, :zarr) && h.refusal[] === nothing && h.clamping[] == false
    @test h.map_status[] == ""                                                                             # the status line is for progress and transient messages only
    @test h.cursor_text[] == "Cursor: 2020-02-02"                                                          # the cursor and the map agree
    # the first series: the native cell, with its title and insert
    @test h.series_kind[] === :native && h.series_shown[] === :anom
    @test h.series_title[] == "Daily-climatology anomaly (Zarr)" && h.series_insert_obs[] == "Cell 154.875°W, 25.125°N"
    @test length(h.raw_series[].tx) == 6 && h.select_epoch[] == 1
    # Activity: the data source and what the store does not cover; nothing else, and no "Point selected" for the startup selection
    @test messages(h) == ["Zarr store covers 2020-01-28 to 2020-02-02; 3 newer days exist only as NetCDF files.", "Data source: local OISST files, read only"]
    @test all(e -> e.severity === :info, h.activity[])
    # Details describes the same state
    t = h.details_text[]
    @test occursin("Data source: local OISST files (read only)", t) && occursin("OISST_PATH: set, /fake/data (read only)", t) && !occursin("in use:", t)
    @test occursin("Native Zarr store: /fake/zarr (read only); covers 2020-01-28 to 2020-02-02", t)
    @test occursin("Map date: 2020-02-02, Monthly-climatology anomaly", t) && occursin("Map: Zarr store (", t) && occursin("Time series: native 0.25° cell; full record", t)
end

@testset "build_explorer: start state without a Zarr store (the newest file day, box series)" begin
    h = build(; store = false).handles
    @test h.map_sources == [:files] && h.map_source[] === :files && h.series_source[] === :box
    @test h.day_slider.value[] == 9 && h.map_shown[].date == Date(2020, 2, 5) && h.map_used[] === :files && h.map_loaded[] == (9, :files)
    @test h.map_status[] == "" && h.cursor_text[] == "Cursor: 2020-02-05" && h.zarr_cov === nothing
    @test h.series_kind[] === :box && h.series_title[] == "Daily-climatology anomaly (box table)"
    @test h.series_insert_obs[] == "10×10° box near selected point, centre 155°E, 25°N"
    # no store: no "newer days" entry; the native note says why, with the reason the notebook knows
    @test messages(h) == ["Native series unavailable: no readable Zarr store folder", "Data source: local OISST files, read only"]
    @test occursin("Native Zarr store: not available", h.details_text[]) && occursin("Map: NetCDF files", h.details_text[]) &&
          !occursin("covers", h.details_text[])
end

@testset "build_explorer: demo mode says so, and has no temporary folder in the text" begin
    h = build(; store = false, mode = :demo, env = Dict{String,String}()).handles
    @test messages(h) == ["Native series: not used in demo mode", "Data source: temporary demo files (short_demo)"]
    @test occursin("Data source: temporary demo files", h.details_text[]) && occursin("OISST_PATH: not set", h.details_text[])
    @test !any(m -> occursin("/tmp", m) || occursin("/var", m), messages(h))
end

@testset "build_explorer: the output folder is checked at the start and nothing is created" begin
    out = mktempdir(); kw = app_kwargs(; out = out)
    h = build_explorer(; kw..., jld2 = Climatology.JLD2).handles
    @test !ispath(joinpath(out, "exports"))                                                                  # created only by an export
    @test occursin("Output folder: ", h.details_text[]) && !any(m -> occursin("Output folder refused", m), messages(h))
    bad = build_explorer(; kw..., output_request = (dir = "/fake/data/exports", chosen_by = "test"), jld2 = Climatology.JLD2).handles   # inside the protected data folder
    @test any(m -> startswith(m, "Output folder refused: "), messages(bad)) && all(e -> e.severity in (:info, :refusal), bad.activity[])
    @test !ispath("/fake/data/exports")
end

# ---- The map path: clamp, refusals, source switch, read errors, contours ------------------------------------------------------------------
# Days: index 1 = 2020-01-28 ... index 6 = 2020-02-02 (the last Zarr day) ... index 9 = 2020-02-05. Zarr anomaly of index t is 9 + t - (month), SST 9 + t; a file map is the file number.
# `set_close_to!` is what the date slider's ▲ ▼ buttons and a release after a drag do: it commits a day. A drag in progress (the cursor ahead of the map) cannot be driven
# headless: setting `selected_index` commits the day too. The cursor readout itself is tested through refusals and failed reads below.
day!(h, k) = set_close_to!(h.day_slider, k)
clamp_msg(asked) = "Zarr store ends 2020-02-02; showing 2020-02-02 instead of $(asked). Choose NetCDF files for later dates."
const ANOM_REFUSAL = "The provided anomaly is only in the NetCDF files; choose NetCDF files or another field."
n_refusals(h) = count(e -> e.severity === :refusal, h.activity[])

@testset "map path: past the end of the Zarr store the slider, the cursor and the map go to the last Zarr day" begin
    app = build(); h = app.handles; reset_reads!(); n0 = length(h.activity[])
    day!(h, 7)                                                                                  # ▲ at the end: 2020-02-03 is after the store
    @test h.day_slider.value[] == 6 && h.day_live[] == 6 && h.map_shown[].date == Date(2020, 2, 2) && h.clamping[] == false
    @test h.map_loaded[] == (6, :zarr) && h.refusal[] === nothing && h.cursor_text[] == "Cursor: 2020-02-02"
    @test h.map_status[] == clamp_msg("2020-02-03")
    @test length(h.activity[]) == n0 + 1 && h.activity[][1].severity === :info && h.activity[][1].message == clamp_msg("2020-02-03")   # one entry
    day!(h, 7); @test length(h.activity[]) == n0 + 1                                              # the same message again: not logged again
    day!(h, 3); @test h.map_shown[].date == Date(2020, 1, 30) && h.cursor_text[] == "Cursor: 2020-01-30"
    day!(h, 9)                                                                                  # a jump of three days past the end
    @test h.day_slider.value[] == 6 && h.map_shown[].date == Date(2020, 2, 2) && h.map_status[] == clamp_msg("2020-02-05")
    @test h.activity[][1].message == clamp_msg("2020-02-05") && h.clamping[] == false
    @test all(isz(Date(2020, 2, 2)), app.map_obs.z[]) && app.map_obs.title[] == "Monthly-climatology anomaly, 2020-02-02"
    h.var_menu.i_selected[] = 3; day!(h, 8)                                                      # the same for SST
    @test h.day_slider.value[] == 6 && h.map_shown[] == (date = Date(2020, 2, 2), variable = "sst") && all(==(15.0f0), app.map_obs.z[])
end

@testset "map path: a failing read during a clamp leaves the flag down, the old map and the read error" begin
    app = build(); h = app.handles
    day!(h, 3); n0 = length(h.activity[]); fail_zarr!(true)
    day!(h, 9)                                                                                  # clamps to day 6, whose read fails
    @test h.clamping[] == false && h.day_slider.value[] == 6
    @test h.map_shown[].date == Date(2020, 1, 30) && h.map_loaded[] == (3, :zarr)               # the map on screen is still day 3
    @test startswith(h.map_status[], "Could not read 2020-02-02 (anom_recompute) from the Zarr store: ")
    @test length(h.activity[]) == n0 + 1 && h.activity[][1].severity === :warning && !any(m -> startswith(m, "Zarr store ends"), messages(h))   # the warning, not a clamp entry
    @test h.cursor_text[] == "Cursor: 2020-02-02  (map shows 2020-01-30)"
    fail_zarr!(false); day!(h, 5)                                                               # the next successful load recovers
    @test h.map_shown[].date == Date(2020, 2, 1) && h.map_loaded[] == (5, :zarr) && h.cursor_text[] == "Cursor: 2020-02-01"
    reset_reads!()
end

@testset "map path: a Dates range that excludes the last Zarr day cannot be clamped into" begin
    app = build(); h = app.handles
    h.apply_range!("2020-02-03, 2020-02-05")                                                    # all after the end of the store
    @test h.day_slider.range[] == 7:9 && h.day_slider.value[] == 7                                # the slider moves to the nearest end of the range ...
    @test h.map_shown[].date == Date(2020, 2, 2) && h.map_loaded[] == (6, :zarr) && h.refusal[] === :not_on_axis   # ... and the map stays: refused
    @test h.map_status[] == "Zarr store ends 2020-02-02; no map for 2020-02-03. Choose NetCDF files or an earlier date."
    @test n_refusals(h) == 1 && h.cursor_text[] == "Cursor: 2020-02-03  (map shows 2020-02-02)"
    day!(h, 8); @test h.map_shown[].date == Date(2020, 2, 2) && occursin("no map for 2020-02-04", h.map_status[])
    @test n_refusals(h) == 1                                                                    # one Activity entry per reason, not per day
    @test !any(m -> startswith(m, "Zarr store ends 2020-02-02; showing"), messages(h))          # and never a clamp
    h.apply_range!(""); @test h.day_slider.range[] == 1:9
    day!(h, 4); @test h.map_shown[].date == Date(2020, 1, 31) && h.refusal[] === nothing && h.map_status[] == ""   # a served day ends the refusal
    # a range that includes the last Zarr day clamps as usual
    h.apply_range!("2020-02-01, 2020-02-05"); @test h.day_slider.range[] == 5:9
    day!(h, 9); @test h.day_slider.value[] == 6 && h.map_shown[].date == Date(2020, 2, 2) && h.map_status[] == clamp_msg("2020-02-05")
    # an invalid range changes nothing but the message
    n = length(h.activity[]); h.apply_range!("garbage")
    @test h.day_slider.range[] == 5:9 && startswith(h.map_status[], "Date range must be two dates") && length(h.activity[]) == n + 1 && h.activity[][1].severity === :warning
end

@testset "map path: the provided anomaly is refused under Zarr, nothing moves, and the other fields still load" begin
    app = build(); h = app.handles
    h.var_menu.i_selected[] = 2                                                                 # "OISST anomaly (provided)"
    @test h.sel_variable[] == "anom" && h.refusal[] === :anom_not_in_zarr && h.day_slider.value[] == 6
    @test h.map_status[] == ANOM_REFUSAL && h.map_shown[] == (date = Date(2020, 2, 2), variable = "anom_recompute") && all(isz(Date(2020, 2, 2)), app.map_obs.z[])
    @test n_refusals(h) == 1 && h.activity[][1].message == ANOM_REFUSAL && h.activity[][1].severity === :refusal
    day!(h, 5)                                                                                  # another day: still refused, still one entry
    @test h.refusal[] === :anom_not_in_zarr && n_refusals(h) == 1 && h.map_shown[].date == Date(2020, 2, 2) && h.map_loaded[] == (6, :zarr)
    @test h.cursor_text[] == "Cursor: 2020-02-01  (map shows 2020-02-02)" && h.day_slider.value[] == 5
    day!(h, 9); @test h.day_slider.value[] == 9 && h.map_shown[].date == Date(2020, 2, 2)       # no clamp either: moving cannot help (the guard of zarr_clamp)
    h.var_menu.i_selected[] = 3; @test h.sel_variable[] == "sst"                                 # the other two fields load (day 9 is clamped to 6)
    @test h.map_shown[] == (date = Date(2020, 2, 2), variable = "sst") && h.refusal[] === nothing && h.day_slider.value[] == 6
    h.var_menu.i_selected[] = 1; day!(h, 5)
    @test h.map_shown[] == (date = Date(2020, 2, 1), variable = "anom_recompute") && all(isz(Date(2020, 2, 1)), app.map_obs.z[])
    h.var_menu.i_selected[] = 2; day!(h, 4); @test n_refusals(h) == 2                              # a new refusal after the state was left is logged again
    # under NetCDF the provided anomaly is served
    h.map_source[] = :files
    @test h.refusal[] === nothing && h.map_shown[] == (date = Date(2020, 1, 31), variable = "anom") && h.map_used[] === :files && all(==(4.0f0), app.map_obs.z[])
end

@testset "map path: switching the map source (NetCDF files and back to Zarr)" begin
    app = build(); h = app.handles; day!(h, 5); reset_reads!()
    h.map_source[] = :files
    @test h.map_used[] === :files && h.map_loaded[] == (5, :files) && all(isf(Date(2020, 2, 1)), app.map_obs.z[]) && file_reads() == 1 && zarr_reads() == 0     # the anomaly: file 5 minus the climatology of 1 February
    @test h.map_shown[].date == Date(2020, 2, 1) && "Map: NetCDF files" in messages(h)
    day!(h, 9)                                                                                  # past the Zarr end: the files serve it, no clamp
    @test h.day_slider.value[] == 9 && h.map_shown[].date == Date(2020, 2, 5) && h.map_loaded[] == (9, :files) && all(isf(Date(2020, 2, 5)), app.map_obs.z[])
    @test h.cursor_text[] == "Cursor: 2020-02-05" && h.refusal[] === nothing && !any(m -> startswith(m, "Zarr store ends"), messages(h))
    h.map_source[] = :zarr                                                                      # back to Zarr while on day 9: the slider goes to the last Zarr day
    @test h.day_slider.value[] == 6 && h.map_used[] === :zarr && h.map_loaded[] == (6, :zarr) && h.map_shown[].date == Date(2020, 2, 2)
    @test h.map_status[] == clamp_msg("2020-02-05")
    @test messages(h)[1:2] == ["Map: Zarr store", clamp_msg("2020-02-05")]                  # the load runs first, so its entry is under the "Map" entry
    # a failing file read when the source is switched: the map on screen (and its source) stay
    day!(h, 4); fail_files!(true); h.map_source[] = :files
    @test h.map_used[] === :zarr && h.map_loaded[] == (4, :zarr) && h.map_shown[].date == Date(2020, 1, 31)
    @test startswith(h.map_status[], "Could not read 2020-01-31 (anom_recompute) from the NetCDF files: ")
    @test messages(h)[1] == "Map: NetCDF files" && h.activity[][2].severity === :warning && startswith(h.activity[][2].message, "Could not read 2020-01-31")
    fail_files!(false)
    h.map_source[] = :zarr; reset_reads!()
end

@testset "map path: a failing Zarr read leaves the map, its title and the contours as they were" begin
    app = build(); h = app.handles; day!(h, 3); n0 = length(h.activity[])
    h.anom_level[] = 1.0; z_anom = copy(h.ov[1].z[]); fail_zarr!(true)
    day!(h, 4)
    @test h.map_shown[].date == Date(2020, 1, 30) && h.map_loaded[] == (3, :zarr) && app.map_obs.title[] == "Monthly-climatology anomaly, 2020-01-30"
    @test all(isz(Date(2020, 1, 30)), app.map_obs.z[]) && h.ov[1].z[] == z_anom                              # the map and the contour field are those of day 3
    @test h.map_status[] == "Could not read 2020-01-31 (anom_recompute) from the Zarr store: map boom"
    @test h.cursor_text[] == "Cursor: 2020-01-31  (map shows 2020-01-30)" && length(h.activity[]) == n0 + 1 && h.activity[][1].severity === :warning   # one warning entry
    day!(h, 4); @test length(h.activity[]) == n0 + 1                                              # the same failure again: deduplicated
    day!(h, 5); @test occursin("Could not read 2020-02-01", h.map_status[]) && length(h.activity[]) == n0 + 2      # another day: a new entry
    # The slider stays on the day whose read failed, and asking for that day again does not retry (the slider's value does not change) ...
    fail_zarr!(false); day!(h, 5); @test h.day_slider.value[] == 5 && h.map_shown[].date == Date(2020, 1, 30) && h.cursor_text[] == "Cursor: 2020-02-01  (map shows 2020-01-30)"
    day!(h, 6); @test h.map_shown[].date == Date(2020, 2, 2)                                      # ... another day, or a change of field or source, loads
    reset_reads!()
end

@testset "map path: contours follow the map, never a refused or failed request" begin
    app = build(); h = app.handles
    @test !h.ov[1].visible[] && !h.ov[2].visible[] && app.ax_map.xlabel[] == "longitude"
    h.anom_level[] = 1.0; h.sst_level[] = 12.0; day!(h, 3)
    @test h.ov[1].visible[] && h.ov[2].visible[] && h.ov[1].levels[] == Float32[1.0] && h.ov[2].levels[] == Float32[12.0]
    @test all(isz(Date(2020, 1, 30)), h.ov[1].z[]) && all(==(12.0f0), h.ov[2].z[])                             # day 3 (2020-01-30): the monthly anomaly 12 - 1.45, SST 12
    @test occursin("contours: Monthly-climatology anomaly 1.0 °C (black)", app.ax_map.xlabel[]) && occursin("SST 12.0 °C (white)", app.ax_map.xlabel[])
    @test occursin("outside this day's range", app.ax_map.xlabel[])                                # a constant field, level 1.0 is not in it
    day!(h, 9)                                                                                  # clamp: the contours are those of the day the map shows
    @test h.map_shown[].date == Date(2020, 2, 2) && all(isz(Date(2020, 2, 2)), h.ov[1].z[]) && all(==(15.0f0), h.ov[2].z[])
    h.var_menu.i_selected[] = 2; day!(h, 3)                                                      # refused: map, contours and their day stay
    @test h.map_shown[].date == Date(2020, 2, 2) && all(isz(Date(2020, 2, 2)), h.ov[1].z[]) && all(==(15.0f0), h.ov[2].z[]) && h.map_loaded[] == (6, :zarr)
    h.anom_level[] = 2.0                                                                        # a level can still change
    @test h.ov[1].levels[] == Float32[2.0] && all(isz(Date(2020, 2, 2)), h.ov[1].z[])
    h.var_menu.i_selected[] = 1; h.anom_level[] = nothing                                        # Off: hidden, its field released
    @test !h.ov[1].visible[] && all(isnan, h.ov[1].z[]) && h.ov[2].visible[] && !occursin("Monthly-climatology anomaly 2.0", app.ax_map.xlabel[])
    # the contour fields come from the map source too
    h.map_source[] = :files; h.sst_level[] = 4.5
    @test h.map_loaded[] == (3, :files) && all(==(3.0f0), h.ov[2].z[])                              # the file of day 3
    @test h.map_shown[].date == Date(2020, 1, 30)
end

@testset "map path: clamps, stale status messages and cleared ranges" begin
    app = build(); h = app.handles
    # ▲ at the Zarr end clamps back to the day that is already on screen without reading it again; coming from another day reads it once
    reset_reads!(); day!(h, 7)
    @test zarr_reads() == 0 && file_reads() == 0 && h.day_slider.value[] == 6 && h.map_loaded[] == (6, :zarr) && h.map_status[] == clamp_msg("2020-02-03") && all(isz(Date(2020, 2, 2)), app.map_obs.z[])
    @test h.cursor_text[] == "Cursor: 2020-02-02" && h.refusal[] === nothing && !h.clamping[]
    day!(h, 7); @test zarr_reads() == 0 && count(==(clamp_msg("2020-02-03")), messages(h)) == 1       # again: still no read, one Activity entry
    day!(h, 3); @test zarr_reads() == 1; day!(h, 9); @test zarr_reads() == 2 && h.map_shown[].date == Date(2020, 2, 2) && h.map_status[] == clamp_msg("2020-02-05")   # from another day: one read of the last day
    # the clamp still ends a refusal state, as the load it replaces did (:not_on_axis: a Dates range without the day)
    h.apply_range!("2020-01-28, 2020-02-02"); day!(h, 3); @test h.refusal[] === nothing
    # a provided-anomaly refusal does not clamp at all, so nothing is skipped or read
    reset_reads!(); h.var_menu.i_selected[] = 2; day!(h, 7); @test zarr_reads() == 0 && h.refusal[] === :anom_not_in_zarr
    app = build(); h = app.handles; day!(h, 7)
    # The clamp message goes away with the next successful load of another day; its Activity entry stays
    @test h.map_status[] == clamp_msg("2020-02-03")
    day!(h, 3); @test h.map_shown[].date == Date(2020, 1, 30) && h.map_loaded[] == (3, :zarr)
    @test h.map_status[] == "" && clamp_msg("2020-02-03") in messages(h)
    day!(h, 9); @test h.map_status[] == clamp_msg("2020-02-05")                                    # a new clamp writes its own message again
    fail_zarr!(true); day!(h, 4); fail_zarr!(false)                                                # a failed read replaces it with its own, which a later success also clears
    @test startswith(h.map_status[], "Could not read 2020-01-31"); day!(h, 3)
    # The read-error warning goes away with the next successful load, like a refusal or clamp message; its Activity entry stays
    @test h.map_shown[].date == Date(2020, 1, 30) && h.map_status[] == ""
    @test any(startswith("Could not read 2020-01-31"), messages(h))
    # a warning that a later message replaced is not cleared by mistake: the status line only loses its own text
    fail_zarr!(true); day!(h, 4); fail_zarr!(false); h.notice!(:info, "other text"); day!(h, 3)
    @test h.map_status[] == "other text"
    # Clearing a Dates range that caused a refusal reloads the day on the slider, so slider, cursor and map agree again (here: clamped to the last Zarr day)
    app2 = build(); h2 = app2.handles; h2.apply_range!("2020-02-03, 2020-02-05")
    @test h2.refusal[] === :not_on_axis && h2.day_slider.value[] == 7                              # the refusal itself is unchanged
    reset_reads!(); h2.apply_range!("")
    @test h2.day_slider.value[] == 6 && h2.day_slider.range[] == 1:9 && h2.map_shown[].date == Date(2020, 2, 2) && h2.refusal[] === nothing && zarr_reads() == 0
    @test h2.map_status[] == clamp_msg("2020-02-03") && h2.cursor_text[] == "Cursor: 2020-02-02" && !h2.clamping[]
    # changing the range to one that holds the last Zarr day does the same; a range that still excludes it keeps the refusal (and its one Activity entry)
    h3 = build().handles; h3.apply_range!("2020-02-03, 2020-02-05"); n0 = n_refusals(h3)
    h3.apply_range!("2020-02-04, 2020-02-05")
    @test h3.refusal[] === :not_on_axis && n_refusals(h3) == n0
    h3.apply_range!("2020-02-01, 2020-02-05")
    @test h3.day_slider.value[] == 6 && h3.refusal[] === nothing && h3.cursor_text[] == "Cursor: 2020-02-02"
end

# ---- The series path: selection, sources, display modes, running mean, classification, Dates box, location box, contour levels ------------------------
# Fake series: a native cell north of the equator has SST 10.1 ... 10.6 on the six store days (south of it is "land"), the fake calc takes the mean of the series as
# its climatology (anomaly -0.25 ... +0.25, "hot" from 0.1 up: 4 blue and 2 red days). The box series has SST 21 ... 26 (anomaly -2.5 ... +2.5: 3 and 3).
ys(h) = [Float64(p[2]) for p in h.series_pts[]]
n_new(h, n0) = length(h.activity[]) - n0
newest(h, k = 2) = [e.message for e in first(h.activity[], k)]
details_line(h, key) = only(filter(startswith(key), split(h.details_text[], "\n")))

@testset "build_explorer: the words follow the axis' step (S3b): OISST is daily, a monthly record says months" begin
    # daily (the default): every OISST text as before
    h = build().handles
    @test h.speed_box.placeholder[] == "fps, days/frame" && h.speed_hint.text[] == "5 fps, 1 day per frame" && details_line(h, "Running mean") == "Running mean: off (daily values)"
    @test h.nday_menu.options[][1][1] == "off (daily values)" && h.nday_menu.options[][2][1] == "120 days"
    # the same figure over a monthly record: 12 first-of-month stamps, a declared Month(1) step; every word comes from the axis
    months = [Date(2020, m, 1) for m in 1:12]
    app = build_explorer(; app_kwargs(; dates = months, step = Month(1))..., jld2 = Climatology.JLD2); hm = app.handles
    @test hm.day_slider.range[] == 1:12
    @test hm.speed_box.placeholder[] == "fps, months/frame" && hm.speed_hint.text[] == "5 fps, 1 month per frame"
    @test hm.nday_menu.options[][1][1] == "off (monthly values)" && hm.nday_menu.options[][2][1] == "120 months"
    @test details_line(hm, "Running mean") == "Running mean: off (monthly values)"
    speed(txt) = (hm.speed_box.displayed_string[] = txt; hm.speed_box.stored_string[] = txt)
    speed("2, 3"); @test hm.speed_hint.text[] == "2 fps, 3 months per frame"
    n0 = length(hm.activity[]); speed("abc")                                             # a bad speed: the message names the unit
    @test occursin("then optionally months per frame", hm.map_status[]) && !occursin("days", hm.map_status[])
    hm.map_status[] = ""
    hm.range_box.stored_string[] = "2020-12, 2020-12"                                    # a range of one month: refused, in months
    @test startswith(hm.map_status[], "Fewer than two months of data between")
    hm.range_box.stored_string[] = ""
    hm.nday_menu.i_selected[] = 2; sleep(0.3)
    @test details_line(hm, "Running mean") == "Running mean: 120 months"
    # the OISST texts that are about files, not the axis, are untouched
    @test any(m -> startswith(m, "Data source:"), [e.message for e in hm.activity[]])
end

@testset "build_explorer: an hourly (DateTime) axis gives the hourly words (S3b); only the words, not the maps" begin
    # 12 hours, a declared Hour(1) step. The figure builds and every word comes from the axis. What does NOT work for DateTime yet is reading a map
    # (the app's `map_shown`, the Dates box and the fake store are Date-typed): the first map read warns in Activity. That is S5 (ERA5), not this step.
    hours = [DateTime(2020, 1, 28, k) for k in 0:11]
    ah = build_explorer(; app_kwargs(; dates = hours, step = Hour(1))..., jld2 = Climatology.JLD2); hh = ah.handles
    @test hh.day_slider.range[] == 1:12
    @test hh.speed_box.placeholder[] == "fps, hours/frame" && hh.speed_hint.text[] == "5 fps, 1 hour per frame"
    @test hh.nday_menu.options[][1][1] == "off (hourly values)" && hh.nday_menu.options[][2][1] == "120 hours"
    @test details_line(hh, "Running mean") == "Running mean: off (hourly values)"
    speed(txt) = (hh.speed_box.displayed_string[] = txt; hh.speed_box.stored_string[] = txt)
    speed("30, 6"); @test hh.speed_hint.text[] == "30 fps, 6 hours per frame"
    speed("abc"); @test occursin("then optionally hours per frame", hh.map_status[]) && !occursin("days", hh.map_status[])
    hh.map_status[] = ""
    hh.range_box.stored_string[] = "2020-01-28, 2020-01-28"                          # one instant: fewer than two steps, said in hours
    @test startswith(hh.map_status[], "Fewer than two hours of data between")
    # the daily default is not hard-wired: the same builder over a daily axis still says days (the first testset), and the words differ
    @test hh.speed_hint.text[] != build().handles.speed_hint.text[]
end
acc_button(app) = only(filter(b -> b isa Makie.Button && b.label[] == "Accept", app.fig.content))

@testset "series path: the native cell at the start, and a new selection" begin
    app = build(); h = app.handles
    @test isapprox(ys(h), [-0.25, -0.15, -0.05, 0.05, 0.15, 0.25]; atol = 1e-5) && length(h.sst_pts[]) == 0
    @test count(==(:blue), h.series_col[]) == 4 && count(==(:red), h.series_col[]) == 2          # days at or above the threshold 0.1 are red
    @test h.series_tag[] == "native_205.125E_25.125N" && h.series_where[] == "Native 0.25° cell at centre (205.125°E, 25.125°N)"
    @test h.series_desc[] == "Daily-climatology anomaly, Native 0.25° cell at centre (205.125°E, 25.125°N)."
    @test h.series_ylabel[] == "Daily-climatology anomaly\n(degC, vs 1992–2011 mean)" && h.req_xy[] == Point2f(-154.875, 25.125) && isempty(h.box_xy[])
    @test h.loc_box.displayed_string[] == "-154.875, 25.125" && h.density_two[] == false
    @test occursin("6 valid days; red 33.3 %", h.pdf1.note[]) && startswith(h.pdf1.note[], "Daily-climatology anomaly\ndaily values")
    @test h.series_shown[] === :anom && h.map_status[] == ""
    n0 = length(h.activity[]); e0 = h.select_epoch[]
    h.select_at!(100.3, 40.2)
    @test h.select_epoch[] == e0 + 1 && newest(h, 1) == ["Point selected: 100.3°E, 40.2°N"] && n_new(h, n0) == 1       # the request as asked, once
    @test h.series_tag[] == "native_100.375E_40.125N" && h.series_insert_obs[] == "Cell 100.375°E, 40.125°N" && h.req_xy[] == Point2f(100.375, 40.125)
    @test h.loc_box.displayed_string[] == "100.375, 40.125"                                       # the box shows the cell, not the request
    @test h.series_title[] == "Daily-climatology anomaly (Zarr)" && h.series_kind[] === :native
    @test occursin("Point selected", join(messages(h), "\n")) && !any(m -> occursin("Point selected: 154", m), messages(h))   # the startup selection is not logged
end

@testset "series path: land, a rejected latitude and a failing read" begin
    app = build(); h = app.handles; n0 = length(h.activity[])
    h.select_at!(100.3, 40.2); n0 = length(h.activity[])
    # a latitude the cell lookup rejects: nothing but a message changes (the series and the marker stay)
    pt0 = h.req_xy[]
    h.select_at!(100.3, 88.0)
    @test newest(h, 2) == ["Native 0.25° series: latitude out of range", "Point selected: 100.3°E, 88°N"] && h.map_status[] == "Native 0.25° series: latitude out of range"
    @test h.series_kind[] === :native && length(h.series_pts[]) == 6 && h.req_xy[] == pt0 && h.series_title[] == "Daily-climatology anomaly (Zarr)"
    # land: no series; the marker moves to the cell, the title says why, the insert is hidden, the status line has the reason
    h.select_at!(100.3, -20.0)
    @test h.series_kind[] === :none && isempty(h.series_pts[]) && isempty(h.series_col[]) && h.series_tag[] == "" && h.series_insert_obs[] == ""
    @test h.series_title[] == "No native data at this cell (land or ice-masked)" && h.series_shown[] === :sst && h.series_ylabel[] == "Sea-surface temperature\n(degC)"
    @test h.req_xy[] == Point2f(100.375, -19.875) && startswith(h.map_status[], "Requested (100.3°E, -20.0°N); native OISST 0.25° cell centre (100.375°E, -19.875°N) has no valid SST")
    @test h.activity[][1].severity === :warning && h.activity[][1].message == h.map_status[] && newest(h, 2)[2] == "Point selected: 100.3°E, 20°S"
    # an ocean cell again: the series and its text come back, and the old message goes
    h.select_at!(110.0, 30.0)
    @test h.series_kind[] === :native && length(h.series_pts[]) == 6 && h.map_status[] == "" && h.series_title[] == "Daily-climatology anomaly (Zarr)"
    # a store read that fails is a message and an empty series, never an exception
    fail_series!(true); h.select_at!(120.0, 35.0); fail_series!(false)
    @test h.series_kind[] === :none && isempty(h.series_pts[]) && h.series_title[] == "Native 0.25° series could not be read"
    @test endswith(h.map_status[], "could not read the Zarr store: series boom") && h.activity[][1].severity === :warning && h.req_xy[] == Point2f(120.125, 35.125)
    h.select_at!(120.0, 35.0); @test h.series_kind[] === :native                                # it recovers
end

@testset "series path: the 10° box mean, a location without an ocean cell, and back to the native cell" begin
    app = build(); h = app.handles; n0 = length(h.activity[])
    h.series_menu.i_selected[] = 2                                                              # "10° box mean"
    @test h.series_source[] === :box && newest(h, 1) == ["Time series: 10° box mean"] && n_new(h, n0) == 1       # no "Point selected": it is the same request
    @test h.series_kind[] === :box && h.series_title[] == "Daily-climatology anomaly (box table)" && h.series_tag[] == "box_205.0E_25.0N"
    @test isapprox(ys(h), [-2.5, -1.5, -0.5, 0.5, 1.5, 2.5]; atol = 1e-6) && count(==(:red), h.series_col[]) == 3
    @test h.series_insert_obs[] == "10×10° box near selected point, centre 155°E, 25°N" && length(h.box_xy[]) == 5 && h.req_xy[] == Point2f(-155, 25)   # the marker is the request
    @test h.series_desc[] == "Daily-climatology anomaly, 10.0°×10.0° box mean, centre (155.0°E, 25.0°N)." && details_line(h, "Time series") == "Time series: 10° box mean; full record"
    h.select_at!(100.0, -70.0)                                                                  # no ocean cell in the 10° table
    @test h.series_kind[] === :none && isempty(h.series_pts[]) && isempty(h.box_xy[]) && h.series_title[] == "No series for this location"
    @test h.map_status[] == "No ocean cell in the 10° table at (100.0°E, -70.0°N). No box selected." && h.req_xy[] == Point2f(100.0, -70.0)
    h.select_at!(100.0, 30.0); @test h.series_kind[] === :box && length(h.box_xy[]) == 5 && h.map_status[] == ""
    h.series_menu.i_selected[] = 1                                                              # back: the last request is selected again with the native cell
    @test h.series_source[] === :native && h.series_kind[] === :native && h.series_tag[] == "native_100.125E_30.125N" && newest(h, 1) == ["Time series: native 0.25° cell"]
    @test isempty(h.box_xy[]) && !any(startswith("Point selected: 100°E, 30°N"), messages(h)[1:1])
end

@testset "series path: display modes, running mean and the red and blue classes" begin
    app = build(); h = app.handles
    # Sea-surface temperature alone: the classes still follow the anomaly threshold
    h.mode_menu.i_selected[] = 2
    @test h.series_mode[] === :sst && h.series_shown[] === :sst && isapprox(ys(h), Float64.(Float32[10.1, 10.2, 10.3, 10.4, 10.5, 10.6]); atol = 1e-5)
    @test h.series_title[] == "Sea-surface temperature (Zarr)" && h.series_ylabel[] == "Sea-surface temperature\n(degC)" && h.series_desc[] == "Sea-surface temperature, Native 0.25° cell at centre (205.125°E, 25.125°N)."
    @test count(==(:red), h.series_col[]) == 2 && startswith(h.pdf1.note[], "Sea-surface temperature\ndaily values") && h.density_two[] == false
    @test h.ax_sst.yticklabelsvisible[] == false
    # both: the SST on the right-hand axis and a second density panel, each series in its own band of the panel
    h.mode_menu.i_selected[] = 3
    @test h.series_shown[] === :both && length(h.series_pts[]) == 6 && length(h.sst_pts[]) == 6 && h.density_two[] == true && h.ax_sst.yticklabelsvisible[] == true
    @test h.series_title[] == "Daily-climatology anomaly and sea-surface temperature (Zarr)" && h.series_ylabel[] == "Daily-climatology anomaly\n(degC, vs 1992–2011 mean)"
    @test h.pdf2.note[] == "Sea-surface temperature\n(right axis)\n6 valid days" && startswith(h.pdf1.note[], "Daily-climatology anomaly\ndaily values")
    function band(pts, b0, b1)                                                                   # the limits that put the values in the band [b0, b1] of the axis
        lo, hi = extrema(Float64[p[2] for p in pts]); S = (hi - lo) / (b1 - b0)
        return (lo - b0 * S, lo - b0 * S + S)
    end
    for (ax, pts, b) in ((h.ax_ts, h.series_pts[], (0.04, 0.46)), (h.ax_sst, h.sst_pts[], (0.54, 0.96)))
        @test isapprox(collect(ax.limits[][2]), collect(band(pts, b...)); rtol = 1e-4)                       # anomaly in the lower band, SST in the upper one: the curves never overlap
    end
    h.mode_menu.i_selected[] = 1
    @test h.series_shown[] === :anom && h.density_two[] == false && h.ax_sst.yticklabelsvisible[] == false && isempty(h.sst_pts[])
    # running mean: centred, over the whole record (120 days is longer than the six days here: every point is the mean of all of them)
    h.nday_menu.i_selected[] = 2
    @test h.nday[] == 120 && isapprox(ys(h), zeros(6); atol = 1e-5) && endswith(h.series_desc[], "(120-day running mean).") && details_line(h, "Running mean") == "Running mean: 120 days"
    @test count(==(:red), h.series_col[]) == 2                                                  # "Daily values" classes: each day on its own, whatever the smoothing
    h.class_menu.i_selected[] = 2                                                               # "Smoothed series": the smoothed anomaly (0) against the smoothed threshold (0.1)
    @test h.classify[] === :smooth && all(==(:blue), h.series_col[]) && occursin("red 0.0 %", h.pdf1.note[]) && occursin("120-day running mean", h.pdf1.note[])
    h.class_menu.i_selected[] = 1
    h.extremes_on.active[] = false                                                              # no classes: one grey line and one grey density
    @test all(==(:gray40), h.series_col[]) && h.pdf1.classed[] == false && !occursin("red", h.pdf1.note[])
    h.extremes_on.active[] = true; h.nday_menu.i_selected[] = 1
    @test count(==(:red), h.series_col[]) == 2 && isapprox(ys(h), [-0.25, -0.15, -0.05, 0.05, 0.15, 0.25]; atol = 1e-5) && details_line(h, "Running mean") == "Running mean: off (daily values)"
end

@testset "series path: missing days are skipped by the running mean and counted; no anomaly means the SST is shown" begin
    app = build(); h = app.handles
    nan_series!(true); h.select_at!(205.0, 25.0); nan_series!(false)                            # the second day is missing in the store
    @test h.series_shown[] === :sst && isnan(ys(h)[2]) && count(isnan, ys(h)) == 1             # a missing value in the series: the anomaly cannot be computed, so SST is shown
    @test h.series_desc[] == "Sea-surface temperature, Native 0.25° cell at centre (205.125°E, 25.125°N) (1 missing day). Anomaly could not be computed here, so SST is shown."
    @test h.map_status[] == "Anomaly could not be computed here, so SST is shown." && h.activity[][1].severity === :warning && h.activity[][1].message == h.map_status[]
    h.nday_menu.i_selected[] = 2                                                                # the window skips the missing value: every point is the mean of the five that exist
    @test isapprox(ys(h), fill(sum(Float64.(Float32[10.1, 10.3, 10.4, 10.5, 10.6])) / 5, 6); atol = 1e-4)
    h.nday_menu.i_selected[] = 1
    h.mode_menu.i_selected[] = 2                                                                # SST asked for: no fallback message (the status line is cleared by the refresh)
    @test h.map_status[] == "" && !occursin("Anomaly could not", h.series_desc[]) && occursin("(1 missing day).", h.series_desc[])
    h.mode_menu.i_selected[] = 1; n0 = length(h.activity[])                                     # anomaly asked for again: the same message, deduplicated against the newest entry
    @test h.series_shown[] === :sst && h.map_status[] == "Anomaly could not be computed here, so SST is shown."
    # the calc returning nothing (the real one can) is the same
    h2 = build().handles; calc_none!(true); h2.select_at!(205.0, 25.0); calc_none!(false)
    @test h2.series_shown[] === :sst && occursin("Anomaly could not be computed here", h2.map_status[]) && all(==(:gray40), h2.series_col[])   # no anomaly, no classes
    h2.select_at!(205.0, 25.0); @test h2.series_shown[] === :anom && h2.map_status[] == ""
end

@testset "series path: the Dates box limits the plotted series and the slider, and says what it did" begin
    app = build(); h = app.handles
    h.range_box.stored_string[] = "2020-02, 2020-02"                                           # two dates are needed; a bare month covers its whole period (1st to last day)
    @test h.map_status[] == ""
    @test h.view_range[] == (Date(2020, 2, 1), Date(2020, 2, 5)) && h.day_slider.range[] == 5:9 && h.range_box.displayed_string[] == "2020-02-01, 2020-02-05"
    @test length(h.series_pts[]) == 2 && isapprox(ys(h), [0.15, 0.25]; atol = 1e-5) && h.day_slider.value[] == 6   # only the store days of February; the day 6 is inside the range
    @test details_line(h, "Time series") == "Time series: native 0.25° cell; 2020-02-01 to 2020-02-05"
    @test occursin("2020-02-01 to 2020-02-05", h.pdf1.note[]) && occursin("2 valid days", h.pdf1.note[]) && h.series_tag[] == "native_205.125E_25.125N"
    @test app.export_png.series_name() == "oisst_series_native_205.125E_25.125N_anom_2020-02-01to2020-02-05.png"
    n0 = length(h.activity[])
    h.range_box.stored_string[] = "2020-02-05, 2020-02-01"
    @test startswith(h.map_status[], "The start date must not be after the end date (2020-02-05 > 2020-02-01)") && h.view_range[] == (Date(2020, 2, 1), Date(2020, 2, 5)) && n_new(h, n0) == 1
    h.range_box.stored_string[] = "2020-02-01, 2020-02-01"
    @test startswith(h.map_status[], "Fewer than two days of data between 2020-02-01 and 2020-02-01 (the data run 2020-01-28 to 2020-02-05)") && h.day_slider.range[] == 5:9
    h.range_box.stored_string[] = "all"
    @test h.view_range[] === nothing && h.day_slider.range[] == 1:9 && h.range_box.displayed_string[] == "" && length(h.series_pts[]) == 6
    @test details_line(h, "Time series") == "Time series: native 0.25° cell; full record" && app.export_png.series_name() == "oisst_series_native_205.125E_25.125N_anom.png"
    h.range_box.stored_string[] = "2020"                                                        # one date only: refused with the format help, nothing changes
    @test startswith(h.map_status[], "Date range must be two dates, from then to") && h.view_range[] === nothing
end

@testset "series path: the location box, Go, and Select point / Accept" begin
    app = build(); h = app.handles; n0 = length(h.activity[])
    h.loc_box.stored_string[] = "-150, 30"                                                      # Enter in the box selects it, longitude wrapped to the data's 0-360
    @test h.series_tag[] == "native_210.125E_30.125N" && newest(h, 1) == ["Point selected: 150°W, 30°N"] && h.loc_box.displayed_string[] == "-149.875, 30.125"
    for (txt, msg) in (("hello", "Location must be two numbers, longitude °E then latitude °N, e.g. -155, 25 or 205, 25 (got \"hello\")."),
                       ("10, 89.5", "Latitude must be between -89 and 89 (got 89.5)."), ("1 2 3", "Location must be two numbers"))
        n = length(h.activity[]); h.loc_box.stored_string[] = txt
        @test startswith(h.map_status[], msg) && n_new(h, n) == 1 && h.activity[][1].severity === :warning && h.series_tag[] == "native_210.125E_30.125N"   # nothing is selected
    end
    h.loc_box.displayed_string[] = "20, 10"; blur!(h.loc_box)                                   # leaving the box applies what is displayed
    @test h.series_tag[] == "native_20.125E_10.125N" && newest(h, 1) == ["Point selected: 20°E, 10°N"]
    # Select point: a click only proposes (the ring); the box shows the proposal; Accept selects it
    e0 = h.select_epoch[]; h.tools.pending_xy[] = [Point2f(40.0, 15.0)]
    @test h.loc_box.displayed_string[] == "40.0, 15.0" && h.select_epoch[] == e0 && h.series_tag[] == "native_20.125E_10.125N"
    acc_button(app).clicks[] += 1
    @test h.series_tag[] == "native_40.125E_15.125N" && isempty(h.tools.pending_xy[]) && newest(h, 1) == ["Point selected: 40°E, 15°N"] && h.loc_box.displayed_string[] == "40.125, 15.125"
    acc_button(app).clicks[] += 1                                                               # Accept with nothing proposed: a hint, nothing selected
    @test h.map_status[] == ExplorerCore.POINT_HINT && h.select_epoch[] == e0 + 1
    h.tools.pending_xy[] = [Point2f(60.0, 10.0)]; h.tools.pending_xy[] = Point2f[]               # the proposal is dropped: the box shows the accepted location again
    @test h.loc_box.displayed_string[] == "40.125, 15.125"
end

@testset "series path: contour level boxes take a number, empty or off" begin
    app = build(); h = app.handles; n0 = length(h.activity[])
    h.anom_level_box.stored_string[] = " 1.5 "; @test h.anom_level[] == 1.5 && n_new(h, n0) == 0
    h.anom_level_box.stored_string[] = "abc"
    @test h.anom_level[] == 1.5 && startswith(h.map_status[], "Contour level must be a number in °C, or empty / off (got \"abc\"); the level stays 1.5.") && n_new(h, n0) == 1   # the old level stays, and the box goes back to it
    @test h.anom_level_box.displayed_string[] == "1.5" && h.anom_level_box.stored_string[] == "1.5"
    h.anom_level_box.stored_string[] = "off"; @test h.anom_level[] === nothing
    h.sst_level_box.stored_string[] = "13"; @test h.sst_level[] == 13.0 && h.ov[2].visible[] && all(==(15.0f0), h.ov[2].z[])
    h.sst_level_box.stored_string[] = "NaN"; @test h.sst_level[] == 13.0 && n_new(h, n0) == 2    # not finite: refused like text
    h.sst_level_box.stored_string[] = ""; @test h.sst_level[] === nothing && !h.ov[2].visible[]
end

@testset "text boxes: Enter or leaving the box commits, Escape cancels, a bad text goes back to the last valid one" begin
    app = build(); h = app.handles; fig = app.fig
    boxes = (centre = (h.centre_box, "100", "100"), speed = (h.speed_box, "10, 2", "10, 2"), dates = (h.range_box, "2020-02-01, 2020-02-05", nothing),
             loc = (h.loc_box, "20, 10", "20, 10"), anom = (h.anom_level_box, "0.5", "0.5"), sst = (h.sst_level_box, "20", "20"))
    stored(tb) = something(tb.stored_string[], "")
    for (name, (tb, txt, _)) in pairs(boxes)
        n0 = length(h.activity[])
        # leaving the box with a new text commits it (once)
        tb.focused[] = true; tb.displayed_string[] = txt; @test stored(tb) != txt
        tb.focused[] = false
        @test stored(tb) != "" || name === :dates
        @test length(h.activity[]) >= n0                                                                      # (what each box logs is tested with the box)
        # leaving without a change does nothing
        n1 = length(h.activity[]); tb.focused[] = true; tb.focused[] = false; @test length(h.activity[]) == n1
        # Escape puts the stored text back: nothing is applied
        before = stored(tb); n2 = length(h.activity[])
        tb.focused[] = true; tb.displayed_string[] = "7, 7, 7, x"
        Makie.events(fig).keyboardbutton[] = Makie.KeyEvent(Makie.Keyboard.escape, Makie.Keyboard.press)
        tb.focused[] = false
        @test tb.displayed_string[] == before && stored(tb) == before && length(h.activity[]) == n2
        # a bad text: warning, and the box shows the last valid value again
        tb.focused[] = true; tb.displayed_string[] = "abc xyz"; tb.focused[] = false
        @test tb.displayed_string[] == before && stored(tb) == before && h.activity[][1].severity === :warning
    end
    @test h.centre[] == 100.0 && h.play_speed[] == (fps = 10.0, step = 2) && h.view_range[] !== nothing && h.anom_level[] == 0.5 && h.sst_level[] == 20.0
    # Enter (the stored string changes) commits at once, and leaving the box afterwards applies nothing a second time
    n3 = length(h.activity[]); h.centre_box.focused[] = true
    h.centre_box.displayed_string[] = "20"; h.centre_box.stored_string[] = "20"; h.centre_box.focused[] = false
    @test h.centre[] == 20.0 && length(h.activity[]) == n3 + 1
end

# ---- Exports, the snapshot, Details after them -------------------------------------------------------------------------------------------------
JLD2 = Climatology.JLD2
wait_for(f; t = 60.0) = timedwait(f, t; pollint = 0.05) === :ok

@testset "exports: the five files, their names, and what the data snapshot holds" begin
    out = mktempdir(); app = build(; out = out); h = app.handles; ex = app.export_png; dir = joinpath(out, "exports")
    @test ex.map_name() == "oisst_map_anom_recompute_2020-02-02.png" && ex.series_name() == "oisst_series_native_205.125E_25.125N_anom.png"
    @test ex.data_name() == "oisst_data_native_205.125E_25.125N_anom_recompute_2020-02-02.jld2"
    @test ex.dashboard_name() == "oisst_dashboard_anom_recompute_2020-02-02_native_205.125E_25.125N.png" && ex.dashboard_name(clean = true) == "oisst_dashboard_clean_anom_recompute_2020-02-02_native_205.125E_25.125N.png"
    res = Dict(k => ex.run(k, dir) for k in (:dashboard, :dashboard_clean, :map, :series, :data))
    @test all(r -> r.ok && isfile(r.file) && filesize(r.file) > 1000 && r.message == "Saved " * basename(r.file), values(res))
    @test sort(readdir(dir)) == sort([ex.map_name(), ex.series_name(), ex.data_name(), ex.dashboard_name(), ex.dashboard_name(clean = true)])   # five files, no temporary file left
    @test !ispath(joinpath(out, "exports", ".tmp_" * ex.data_name()))
    f = res[:data].file
    meta = JLD2.load(f, "meta"); map_ = JLD2.load(f, "map"); ser = JLD2.load(f, "series")
    @test meta["schema_version"] == 2 && sort(meta["contents"]) == ["cursor", "display", "map", "selection", "series"]   # the sections besides `meta` itself
    @test meta["map_source"] == "zarr" && map_["source"] == "zarr" && meta["series_source"] == "native" && meta["series_kind"] == "native" && meta["native_store_open"] == true
    @test meta["map_quantity"] == "Monthly-climatology anomaly" && map_["variable"] == "anom_recompute" && map_["date"] == Date(2020, 2, 2) && size(map_["field"]) == (1440, 720) && all(isz(Date(2020, 2, 2)), map_["field"])
    @test meta["series_anomaly_quantity"] == "Daily-climatology anomaly" && occursin("Map: Monthly-climatology anomaly", meta["provenance"]) && occursin("from Zarr store", meta["provenance"])
    @test length(ser["tx"]) == 6 && ser["dates"] == DAYS[1:6] && ser["kind"] == "native" && length(ser["an"]) == 6 && ser["tag"] == "native_205.125E_25.125N"   # dates only when they reproduce tx
    @test JLD2.load(f, "cursor")["day_commit"] == Date(2020, 2, 2) && JLD2.load(f, "display")["series_shown"] == "anom" && JLD2.load(f, "selection")["requested"] == [205.0, 25.0]
    # the Activity log is not part of a snapshot, not even by accident
    ex.log(:info, "ACTIVITY-CHECK-MARKER")
    ExplorerCore.write_snapshot(joinpath(dir, "marker.jld2"), ex.snapshot(), JLD2)
    @test !occursin("ACTIVITY-CHECK-MARKER", String(read(joinpath(dir, "marker.jld2"))))
    # a polygon drawn and closed goes in too, with the vertices as entered
    h.tools.poly_verts[] = Point2f[(150, 20), (160, 20), (160, 30)]; h.tools.poly_closed[] = true
    pol = JLD2.load(ExplorerCore.write_snapshot(joinpath(dir, "poly.jld2"), ex.snapshot(), JLD2), "polygon")
    @test pol["closed"] == true && pol["verts"] == Float64[150 20; 160 20; 160 30]
end

@testset "exports: the snapshot records the source the map was read from, not the menu choice" begin
    out = mktempdir(); app = build(; out = out); h = app.handles; ex = app.export_png; dir = joinpath(out, "exports")
    day!(h, 3); fail_files!(true); h.map_source[] = :files                                       # the NetCDF read fails: the Zarr map of day 3 stays on screen
    @test h.map_source[] === :files && h.map_used[] === :zarr && h.map_shown[].date == Date(2020, 1, 30)
    snap = ex.snapshot()
    @test snap["meta"]["map_source"] == "zarr" && snap["map"]["source"] == "zarr" && snap["map"]["date"] == Date(2020, 1, 30)
    @test occursin("from Zarr store", snap["meta"]["provenance"]) && occursin("Map: Zarr store", h.details_text[])
    fail_files!(false); h.map_source[] = :zarr; h.map_source[] = :files                          # it is served now: the source is the files
    snap = ex.snapshot(); @test snap["meta"]["map_source"] == "files" && snap["map"]["source"] == "files" && occursin("from NetCDF files", snap["meta"]["provenance"])
    @test occursin("Map: NetCDF files", h.details_text[]) && !occursin("monthly climatology file", details_line(h, "Map:"))
    # the refused provided anomaly under Zarr: the snapshot describes the map on screen (the monthly anomaly), not the field asked for
    h.map_source[] = :zarr; h.var_menu.i_selected[] = 2
    snap = ex.snapshot(); @test h.sel_variable[] == "anom" && snap["map"]["variable"] == "anom_recompute" && snap["display"]["map_variable"] == "anom"   # shown, and what is asked for
    # the file and the series name follow what is on screen too
    @test ex.data_name() == "oisst_data_native_205.125E_25.125N_anom_recompute_2020-01-30.jld2"
    r = ex.run(:data, dir); @test r.ok && JLD2.load(r.file, "map")["variable"] == "anom_recompute"
end

@testset "exports: nothing to save yet, the output guard, and the buttons" begin
    # no series (land): the series PNG and the data snapshot need one ... the data snapshot also works with the map alone
    out = mktempdir(); app = build(; out = out); h = app.handles; ex = app.export_png; dir = joinpath(out, "exports")
    h.select_at!(100.3, -20.0); @test h.series_kind[] === :none
    r = ex.run(:series, dir); @test !r.ok && r.message == "Not saved: there is no series to save yet" && !r.refused && !ispath(dir)
    r = ex.run(:data, dir); @test r.ok && !haskey(JLD2.load(r.file), "series") && "map" in JLD2.load(r.file, "meta")["contents"]
    # a folder inside a data folder is refused with nothing created
    for bad in ("/fake/data", "/fake/data/new", "")
        for k in (:map, :series, :data, :dashboard, :dashboard_clean)
            r = ex.run(k, bad); @test !r.ok && startswith(r.message, "Not saved") && r.file == ""
        end
    end
    @test !ispath("/fake/data") && !ispath("/fake/data/new")
    # the data button: busy guard, status line, Activity (the file name only), Details (the last export, name only)
    @test h.last_export[] == "" && occursin("Last export: none yet", h.details_text[])
    app = build(; out = mktempdir()); h = app.handles; b = app.export_png.buttons
    b.data.clicks[] += 1
    @test wait_for(() -> h.last_export[] != "")
    name = basename(h.last_export[])
    @test name == app.export_png.data_name() && isfile(h.last_export[]) && h.map_status[] == "Saved " * name
    shown = ExplorerCore.clip_path(name, 40)                                                    # a long file name is cut in the middle (40 characters) in Activity; Details shows it whole
    @test length(name) > 40 && shown != name && length(shown) == 40
    @test h.activity[][1].message == "saved " * shown && h.activity[][1].severity === :info && details_line(h, "Last export") == "Last export: " * name
    @test !occursin(dirname(h.last_export[]), h.activity[][1].message) && !occursin(dirname(h.last_export[]), details_line(h, "Last export"))   # the folder is in Details' Output line only
    # a refused folder through the button: a refusal entry and the status line, and no last export
    kw = app_kwargs(); app2 = build_explorer(; kw..., output_request = (dir = "/fake/data/exports", chosen_by = "test"), jld2 = JLD2); h2 = app2.handles
    app2.export_png.buttons.map.clicks[] += 1
    @test wait_for(() -> startswith(h2.activity[][1].message, "Save map as PNG: Not saved")) && h2.activity[][1].severity === :refusal && h2.last_export[] == ""
    @test startswith(h2.map_status[], "Save map as PNG: Not saved") && !ispath("/fake/data/exports")
end

@testset "exports: the MP4 of the animation" begin
    out = mktempdir(); app = build(; out = out); h = app.handles; ex = app.export_png; dir = joinpath(out, "exports")
    @test app.export_png.buttons.video.label[] == "Save animation as MP4"
    # the days, name and size: files source, all 9 days, 2 frames per second, 2 days per frame: days 1,3,5,7,9
    h.map_menu.i_selected[] = 2; sleep(0.5); day!(h, 4); sleep(0.4)
    h.speed_box.displayed_string[] = "2, 2"; h.speed_box.stored_string[] = "2, 2"
    seen = Date[]; w = on(h.map_shown) do sh; push!(seen, sh.date); end
    r = ex.run(:video); off(w)
    @test r.ok && r.message == "Saved " * basename(r.file) && isfile(r.file) && filesize(r.file) > 1000
    @test basename(r.file) == "oisst_anim_$(h.sel_variable[])_$(DAYS[1])_to_$(DAYS[9])_2fps_2d.mp4"
    @test seen == DAYS[[1, 3, 5, 7, 9, 4]]                                                                           # the days Play would show, then the day it was on
    @test h.day_slider.value[] == 4 && h.map_shown[].date == DAYS[4]                                                 # the slider is back where it was
    hdr = read(r.file, 12); @test String(hdr[5:8]) == "ftyp"                                                         # an MP4 container
    # a Dates range limits it, and a range that is too short is refused with its reason (nothing written)
    h.apply_range!("2020-01-30, 2020-02-01"); sleep(0.5)
    r2 = ex.run(:video); @test r2.ok && occursin("$(DAYS[3])_to_$(DAYS[5])", basename(r2.file))
    h.apply_range!(""); sleep(0.4)       # (a one-day Dates range is refused by the Dates box itself; video_days is tested in the frame tests)
    # while it plays: refused by the button (the day slider is in use)
    h.speed_box.displayed_string[] = "2, 1"; h.speed_box.stored_string[] = "2, 1"; day!(h, 1); sleep(0.4); h.play_btn.clicks[] += 1
    @test wait_for(() -> h.playing[]); n1 = length(h.activity[]); app.export_png.buttons.video.clicks[] += 1
    @test h.activity[][1].severity === :refusal && occursin("stop the animation first", h.activity[][1].message); h.play_btn.clicks[] += 1   # Pause
    # the button: Activity gets the file name, Details the last export; and Play is refused while the export runs
    h.speed_box.displayed_string[] = "30, 4"; h.speed_box.stored_string[] = "30, 4"; day!(h, 2); sleep(0.4)
    app.export_png.buttons.video.clicks[] += 1
    @test wait_for(() -> startswith(h.last_export[] == "" ? "" : basename(h.last_export[]), "oisst_anim_"); t = 120.0) && endswith(h.last_export[], ".mp4")
    @test startswith(h.activity[][1].message, "saved oisst_anim_") && h.day_slider.value[] == 2
end

@testset "details: the Details group follows the state on screen" begin
    app = build(); h = app.handles
    @test details_line(h, "Polygon") == "Polygon: none" && details_line(h, "Running mean") == "Running mean: off (daily values)"
    @test h.nday_menu.selection[] == 1 && h.nday_menu.options[][1][1] == "off (daily values)"                  # the menu and Details say the same about no running mean
    h.tools.poly_verts[] = Point2f[(150, 20), (160, 20)]; @test details_line(h, "Polygon") == "Polygon: open, 2 vertices"
    h.tools.poly_verts[] = Point2f[(150, 20), (160, 20), (160, 30)]; h.tools.poly_closed[] = true; @test details_line(h, "Polygon") == "Polygon: closed, 3 vertices"
    h.tools.poly_closed[] = false; h.tools.poly_verts[] = Point2f[(150, 20)]; @test details_line(h, "Polygon") == "Polygon: open, 1 vertex"
    day!(h, 3); @test details_line(h, "Map date") == "Map date: 2020-01-30, Monthly-climatology anomaly"
    day!(h, 7); @test details_line(h, "Map date") == "Map date: 2020-02-02, Monthly-climatology anomaly"                    # the map on screen, not the slider's request
    h.var_menu.i_selected[] = 3; @test details_line(h, "Map date") == "Map date: 2020-02-02, Sea-surface temperature"
    @test details_line(h, "Map:") == "Map: Zarr store"                                           # plain SST: no explanation of the monthly anomaly
    h.map_source[] = :files; @test occursin("Map: NetCDF files", h.details_text[]) && !occursin("provided anomaly is NetCDF only", h.details_text[])
    h.series_menu.i_selected[] = 2; @test details_line(h, "Time series") == "Time series: 10° box mean; full record" && occursin("Series: Daily-climatology anomaly, 10.0°×10.0° box mean", h.details_text[])   # the Field menu is the map; the series display is the Shows menu
    @test occursin("Provenance: Data: local OISST files (read only)", h.details_text[]) && occursin("Reference period 1992–2011", h.details_text[]) && occursin("Map centred on 20°E, edge at 160°W", h.details_text[])
end

has_series_line(h) = any(startswith("Series:"), split(h.details_text[], "\n"))     # the "Series:" line is left out when there is no series text
# After a selection that gives no series (land, a failed read) Details must not keep the series sentence of the previous series
@testset "series path: no series, no stale series text in Details" begin
    h = build().handles
    h.select_at!(100.3, 40.2); @test occursin("Native 0.25° cell at centre (100.375°E, 40.125°N)", details_line(h, "Series"))
    h.select_at!(100.3, -20.0)                                                                   # land
    @test h.series_kind[] === :none && details_line(h, "Time series") == "Time series: none yet; full record"
    @test h.series_where[] == "" && h.series_desc[] == "" && !has_series_line(h)
    h.select_at!(100.3, 40.2); @test occursin("(100.375°E, 40.125°N)", details_line(h, "Series"))   # a good selection brings it back
    fail_series!(true); h.select_at!(110.3, 10.2); fail_series!(false)                           # a failing read gives the same
    @test h.series_kind[] === :none && h.series_where[] == "" && !has_series_line(h)
    reset_reads!()
end

# ---- The polygon, the polygon series, the accordion ---------------------------------------------------------------------------------------------
const SQ = Point2f[(150, 20), (160, 20), (160, 30), (150, 30)]                       # 1600 native cells (0.25°), 150.125 to 159.875°E, 20.125 to 29.875°N
polybtn(app, label) = only(filter(b -> b isa Makie.Button && b.label[] == label, app.fig.content))
function click_map!(app, lon, lat)                                                    # a left click on the map at display (lon, lat), through the figure's own mouse events
    ev = Makie.events(app.fig); px = Makie.shift_project(app.ax_map.scene, Point2f(lon, lat))
    ev.mouseposition[] = (Float64(px[1]), Float64(px[2]))
    ev.mousebutton[] = Makie.MouseButtonEvent(Makie.Mouse.left, Makie.Mouse.press)
    ev.mousebutton[] = Makie.MouseButtonEvent(Makie.Mouse.left, Makie.Mouse.release)
end
close_poly!(h, verts = SQ) = (h.tools.poly_closed[] = false; h.tools.poly_verts[] = copy(verts); h.tools.poly_closed[] = true)

@testset "polygon: drawing with the buttons and the map, the note, the mean and the Activity entries" begin
    app = build(); h = app.handles; n0 = length(h.activity[])
    @test h.tools.mode[] === :none && h.poly_stat_text[] == "Polygon mean: no polygon drawn.\nDraw polygon, click the map, then Close."
    @test h.tools.poly_note[] == "" && details_line(h, "Polygon") == "Polygon: none"
    # outside a mode a map click does nothing
    click_map!(app, 155, 25); @test isempty(h.tools.poly_verts[]) && isempty(h.tools.pending_xy[]) && n_new(h, n0) == 0
    # Draw polygon: the mode, the button, and a vertex per click
    polybtn(app, "Draw polygon").clicks[] += 1
    @test h.tools.mode[] === :polygon && any(b -> b isa Makie.Button && b.label[] == "Click map…", app.fig.content)
    click_map!(app, 150, 20); click_map!(app, 160, 20)
    @test length(h.tools.poly_verts[]) == 2 && all(isapprox.(h.tools.poly_verts[][1], (150, 20); atol = 1.5)) && details_line(h, "Polygon") == "Polygon: open, 2 vertices"
    @test h.poly_stat_text[] == "Polygon mean: needs 3 or more points."
    polybtn(app, "Close").clicks[] += 1                                                  # refused: two vertices
    @test !h.tools.poly_closed[] && h.tools.poly_note[] == "need 3+ vertices to close" && n_new(h, n0) == 0
    click_map!(app, 160, 30); click_map!(app, 150, 30); @test length(h.tools.poly_verts[]) == 4 && h.poly_stat_text[] == "Polygon mean: press Close to compute it."
    @test n_new(h, n0) == 0                                                              # vertices and a refused Close log nothing
    # Close: one Activity entry, and the polygon mean of the plotted field (Zarr anomaly 13.448 everywhere)
    polybtn(app, "Close").clicks[] += 1
    @test h.tools.poly_closed[] && newest(h, 1) == ["Polygon closed: 4 vertices"] && n_new(h, n0) == 1 && details_line(h, "Polygon") == "Polygon: closed, 4 vertices"
    @test startswith(h.poly_stat_text[], "Polygon mean: +13.448 degC\n2020-02-02, Monthly-climatology anomaly\n") && endswith(h.poly_stat_text[], " cells valid, cos(lat) weights")
    polybtn(app, "Close").clicks[] += 1; @test n_new(h, n0) == 1                          # closing again changes nothing and says nothing
    click_map!(app, 170, 40); @test length(h.tools.poly_verts[]) == 4 && h.tools.poly_note[] == "closed: Undo reopens it" && n_new(h, n0) == 1   # a closed polygon takes no more vertices
    # the mean follows the map: another field and another day
    h.var_menu.i_selected[] = 3; @test startswith(h.poly_stat_text[], "Polygon mean: 15.0 degC\n2020-02-02, Sea-surface temperature\n")   # unsigned for SST (Zarr map 15)
    h.var_menu.i_selected[] = 1
    # Undo reopens (one entry), Undo again removes a vertex (no entry), Clear on an open polygon (no entry)
    polybtn(app, "Undo").clicks[] += 1
    @test !h.tools.poly_closed[] && length(h.tools.poly_verts[]) == 3 && newest(h, 1) == ["Polygon reopened or cleared"] && n_new(h, n0) == 2
    polybtn(app, "Undo").clicks[] += 1; polybtn(app, "Clear").clicks[] += 1
    @test isempty(h.tools.poly_verts[]) && n_new(h, n0) == 2 && h.tools.poly_note[] == ""
    # Clear on a closed polygon: one entry
    close_poly!(h); @test n_new(h, n0) == 3
    polybtn(app, "Clear").clicks[] += 1; @test isempty(h.tools.poly_verts[]) && !h.tools.poly_closed[] && newest(h, 1) == ["Polygon reopened or cleared"] && n_new(h, n0) == 4
    # leaving the mode: the button toggles; Select point and Draw polygon exclude each other
    @test h.tools.mode[] === :polygon                                                    # still in polygon mode: that button reads "Click map…"
    polybtn(app, "Click map…").clicks[] += 1; @test h.tools.mode[] === :none && polybtn(app, "Draw polygon") isa Makie.Button
    polybtn(app, "Draw polygon").clicks[] += 1; @test h.tools.mode[] === :polygon
    polybtn(app, "Select point").clicks[] += 1; @test h.tools.mode[] === :point && polybtn(app, "Draw polygon") isa Makie.Button   # the modes exclude each other
    polybtn(app, "Click map…").clicks[] += 1; @test h.tools.mode[] === :none
end

@testset "polygon: the mean refuses what it cannot compute, in words" begin
    h = build().handles
    h.tools.poly_verts[] = Point2f[(150, 20), (160, 20), (160, 30)]; h.tools.poly_closed[] = true
    @test occursin("820 of 820 cells valid", h.poly_stat_text[])
    h.tools.poly_closed[] = false; h.tools.poly_verts[] = Point2f[(150, 20), (160, 30), (160, 20), (150, 30)]; h.tools.poly_closed[] = true       # a bow tie
    @test h.poly_stat_text[] == "Polygon mean: not computed.\nThe polygon crosses itself."
    h.tools.poly_closed[] = false; h.tools.poly_verts[] = Point2f[(150.01, 20.01), (150.05, 20.01), (150.05, 20.05)]; h.tools.poly_closed[] = true # no cell centre inside
    @test h.poly_stat_text[] == "Polygon mean: no grid cell centre inside.\n2020-02-02, Monthly-climatology anomaly"
    h.tools.poly_closed[] = false; h.tools.poly_verts[] = Point2f[(190, 20), (210, 20), (210, 30)]; h.tools.poly_closed[] = true                  # beyond the 160°W edge
    @test startswith(h.poly_stat_text[], "Polygon mean: not computed.\nPoints beyond the map")
    h.tools.poly_closed[] = false; h.tools.poly_verts[] = Point2f[(-10, 20), (10, 20), (10, 30), (-10, 30)]; h.tools.poly_closed[] = true         # across 0°E: the mean works
    @test occursin("3200 of 3200 cells valid", h.poly_stat_text[])
end

@testset "polygon series: refusals leave the series and the epoch alone" begin
    reset_reads!(); h = build().handles; n0 = length(h.activity[]); e0 = h.select_epoch[]; before = (h.series_kind[], h.series_title[], h.raw_series[])
    refused(msg) = (n = length(h.activity[]); h.poly_series_btn.clicks[] += 1; e = h.activity[][1];
                    @test length(h.activity[]) == n + 1 && e.severity === :refusal && e.message == msg && h.map_status[] == msg)
    refused("Polygon series: no polygon drawn.")
    h.tools.poly_verts[] = SQ[1:2]; refused("Polygon series: needs 3 or more points.")
    h.tools.poly_verts[] = copy(SQ); refused("Polygon series: press Close first.")
    close_poly!(h, Point2f[(150, 20), (160, 30), (160, 20), (150, 30)]); refused("Polygon series: the polygon crosses itself.")
    close_poly!(h, Point2f[(190, 20), (210, 20), (210, 30)]); refused("Polygon series: points beyond the map, -160°…200°E (no crossing of the 160°W edge).")
    close_poly!(h, Point2f[(-10, 20), (10, 20), (10, 30), (-10, 30)])
    refused("Polygon series: a polygon across 0°E is not supported yet (the polygon mean on the map works); draw it on one side of 0°E.")
    close_poly!(h, Point2f[(150.01, 20.01), (150.05, 20.01), (150.05, 20.05)]); refused("Polygon series: no 0.25° cell centre lies inside the polygon.")
    # the bounding box limit: 150° x 120° is 600 x 480 cells, more than REGION_MAX_CELLS (250,000)
    close_poly!(h, Point2f[(20, -60), (170, -60), (170, 60), (20, 60)])
    h.poly_series_btn.clicks[] += 1; e = h.activity[][1]
    @test e.severity === :refusal && startswith(e.message, "Polygon series: the polygon's bounding box has 288000 cells (limit 250000)") && endswith(e.message, "draw a smaller polygon.")
    @test region_calls() == 0 && !h.poly_series_busy[] && h.select_epoch[] == e0 && (h.series_kind[], h.series_title[], h.raw_series[]) == before
    @test count(e -> e.severity === :refusal, h.activity[]) == 8 && all(e -> e.severity === :refusal || startswith(e.message, "Polygon "), first(h.activity[], length(h.activity[]) - n0))   # eight refusals, and the polygon's own close and reopen entries
end

@testset "polygon series: without a store" begin
    h = build(; store = false).handles; close_poly!(h)
    h.poly_series_btn.clicks[] += 1
    @test h.activity[][1].severity === :refusal && h.activity[][1].message == "Polygon series needs the native Zarr store, which is not open." && !h.poly_series_busy[] && region_calls() == 0
end

@testset "polygon series: the read, its progress, and what it replaces" begin
    reset_reads!(); app = build(); h = app.handles; e0 = h.select_epoch[]; n0 = length(h.activity[]); close_poly!(h); n1 = length(h.activity[])
    req0 = h.req_xy[]; marker0 = h.box_xy[]
    hold_region!()
    h.poly_series_btn.clicks[] += 1
    @test h.poly_series_busy[] && h.map_status[] == "Reading the polygon series: 1600 native cells (bounding box 1600), full record … 0%" && h.series_kind[] === :native   # the old series stays while it reads
    # a second press while the read runs: a refusal, no second read
    h.poly_series_btn.clicks[] += 1
    @test h.activity[][1].severity === :refusal && h.activity[][1].message == "Polygon series: a read is already running." && h.poly_series_busy[]
    @test timedwait(() -> region_calls() == 1, 10.0; pollint = 0.02) === :ok && region_calls() == 1
    release_region!()
    @test wait_for(() -> !h.poly_series_busy[])
    @test h.series_kind[] === :polygon && h.series_title[] == "Daily-climatology anomaly (Zarr)"
    @test h.series_insert_obs[] == "Polygon area, 1600 cells, 150.125–159.875°E, 20.125–29.875°N"
    @test h.series_where[] == "Polygon mean, 1600 native cells (150.125–159.875°E, 20.125–29.875°N)" && h.series_tag[] == "polygon_1600cells_150.1to159.9E_20.1to29.9N"
    @test h.activity[][1].severity === :info && h.activity[][1].message == "Polygon series read: Polygon mean, 1600 native cells (150.125–159.875°E, 20.125–29.875°N)"
    @test length(h.raw_series[].tx) == 6 && h.raw_series[].sst == Float64[21, 22, 23, 24, 25, 26] && length(h.raw_series[].an) == 6          # the fake: 20 + day number, the anomaly from fake_calc
    @test h.select_epoch[] == e0 && h.req_xy[] == req0 && h.box_xy[] == marker0                                                                   # the marker and the location do not move
    @test length(h.activity[]) == n1 + 2                                                                                                         # the refusal and the result, nothing else
    # Details describes it, the snapshot records it
    @test details_line(h, "Time series") == "Time series: mean of native cells in the polygon; full record"
    @test occursin("Polygon mean, 1600 native cells", details_line(h, "Series"))
    # the series in other display modes keeps the polygon (same raw series)
    h.mode_menu.i_selected[] = 2; @test h.series_kind[] === :polygon && h.series_shown[] === :sst && h.series_title[] == "Sea-surface temperature (Zarr)" && h.select_epoch[] == e0
    h.mode_menu.i_selected[] = 1
    # a new location replaces the polygon series, with the epoch counted
    h.select_at!(100.3, 40.2); @test h.series_kind[] === :native && h.select_epoch[] == e0 + 1
end

@testset "polygon series: late result is discarded when another location was selected, failures are warnings" begin
    reset_reads!(); h = build().handles; close_poly!(h)
    hold_region!(); h.poly_series_btn.clicks[] += 1; @test h.poly_series_busy[]
    h.select_at!(100.3, 40.2); title0 = h.series_insert_obs[]; where0 = h.series_where[]
    release_region!(); @test wait_for(() -> !h.poly_series_busy[])
    @test h.activity[][1].severity === :warning && h.activity[][1].message == "Polygon series discarded: another location was selected while it was being read."
    @test h.series_kind[] === :native && h.series_insert_obs[] == title0 && h.series_where[] == where0 && occursin("100.375°E", where0)
    # the next press works again (the busy flag was released)
    h.poly_series_btn.clicks[] += 1; @test wait_for(() -> !h.poly_series_busy[]) && h.series_kind[] === :polygon && region_calls() == 2
    # a read that throws: a warning with the reason, the series stays, the button is free again
    fail_region!(true); k0 = h.series_insert_obs[]; n = length(h.activity[])
    h.poly_series_btn.clicks[] += 1; @test wait_for(() -> !h.poly_series_busy[])
    @test length(h.activity[]) == n + 1 && h.activity[][1].severity === :warning && h.activity[][1].message == "Polygon series: could not read the Zarr store: region boom"
    @test h.series_kind[] === :polygon && h.series_insert_obs[] == k0
    fail_region!(false); h.poly_series_btn.clicks[] += 1; @test wait_for(() -> !h.poly_series_busy[]) && h.activity[][1].severity === :info
    # a series-source switch re-selects the last request, which also counts as a selection
    e = h.select_epoch[]; h.series_menu.i_selected[] = 1; h.series_source[] = :box; @test h.select_epoch[] == e + 1 && h.series_kind[] === :box
    reset_reads!()
end

@testset "accordion: one group open at a time, closed groups at size 0" begin
    app = build(); h = app.handles; gb = h.group_btns; rows() = Float64[r.x for r in h.controls.rowsizes]
    opened() = findall(b -> startswith(b.label[], "▾"), gb)
    @test opened() == [3] && h.open_group[] == 3 && rows()[3] > 100 && all(==(16.0), rows()[[1, 2, 4, 5, 6, 7, 8]])
    sel = [h.poly_series_btn, polybtn(app, "Draw polygon")]
    full = Dict(b => (b.width[], b.height[]) for b in sel)
    @test all(b -> full[b][1] > 0 && full[b][2] > 0, sel)
    @test h.var_menu.width[] == 0 && h.var_menu.height[] == 0                               # the Data group is closed at the start: its menu takes no mouse events
    bodyh = Float64[]
    for i in 1:8
        gb[i].clicks[] += 1
        @test h.open_group[] == i && opened() == [i] && count(>(16.0), rows()) == 1 && rows()[i] > 16.0
        push!(bodyh, rows()[i] - 16.0 - 2.0)
        i == 3 || @test all(b -> (b.width[], b.height[]) == (0, 0), sel)                      # the blocks of a closed group take no mouse events
        i == 3 && @test all(b -> (b.width[], b.height[]) == full[b], sel)
        i == 1 && @test h.var_menu.height[] > 0 && h.var_menu.width[] > 0 && h.cmap_menu.height[] == 0 && h.cmap_menu.width[] == 0
        i == 2 && @test h.range_box.height[] > 0 && h.var_menu.height[] == 0
    end
    @test bodyh[7] == bodyh[8] && bodyh[7] == 207.0                                           # Details and Activity: 18 lines of text, the button strip and the gaps
    @test sum(rows()) == 8 * 16 + 2 + bodyh[8]                                                # one body and eight headers
    gb[8].clicks[] += 1; @test h.open_group[] === nothing && isempty(opened()) && all(==(16.0), rows())      # the open group's own button closes it
    @test all(b -> (b.width[], b.height[]) == (0, 0), sel) && h.var_menu.width[] == 0
    gb[3].clicks[] += 1; @test h.open_group[] == 3 && all(b -> (b.width[], b.height[]) == full[b], sel)         # sizes come back unchanged
    h.open_group[] = 6; @test opened() == [6] && h.open_group[] == 6                                          # the Observable does the same as the buttons
    @test Makie.colorbuffer(app.fig) isa AbstractMatrix                                                       # and the figure still renders
end

@testset "menus: every control is in its group, in the order Data, Time, Locations, Display, Analysis" begin
    app = build(); h = app.handles
    where_ = Dict(
        1 => (:var_menu, :map_menu, :mode_menu, :series_menu),
        2 => (:range_box, :nday_menu, :play_btn, :cycle_toggle, :speed_box),
        3 => (:loc_box, :poly_series_btn),
        4 => (:cmap_menu, :centre_box, :marks_toggle),
        5 => (:extremes_on, :class_menu, :anom_level_box, :sst_level_box))
    names = union(values(where_)...)
    @test length(names) == 18                                                                 # 4 + 5 + 2 + 3 + 4: none lost, none twice
    for i in 1:5
        h.open_group[] = i; sleep(0.1)
        for n in names
            b = getproperty(h, n); mine = n in where_[i]
            @test (b.height[] > 0 && b.width[] > 0) == mine
        end
    end
    h.open_group[] = 3
    # the row labels name the quantity, not the file format: Map, Time series, Central longitude; the sub-headings of the Time group
    txt = Set(String[l.text[] for l in app.fig.content if l isa Label && l.text[] isa String])
    @test all(in(txt), ("Field:", "Map:", "Shows:", "Time series:", "Dates:", "Running mean:", "Play:", "Cycle:", "Speed:", "Series range", "Animation",
                        "Colormap:", "Central longitude:", "Marks:", "Classify:", "Mon. anom. (°C):", "SST contour (°C):"))
    @test !any(in(txt), ("Centre:", "Source:", "Series", "Selection:", "Location:"))
    # one left edge for every widget of a group: the labels end at the same x and the widgets start at the same x
    h.open_group[] = 1; sleep(0.1)
    xs = [getproperty(h, n).layoutobservables.computedbbox[].origin[1] for n in where_[1]]
    @test maximum(xs) - minimum(xs) < 1.0
    h.open_group[] = 4; sleep(0.1)
    xs = [getproperty(h, n).layoutobservables.computedbbox[].origin[1] for n in (:cmap_menu, :centre_box)]
    @test maximum(xs) - minimum(xs) < 1.0
    h.open_group[] = 3
end

inset_rects(h) = [p[1][] for p in h.ax_ts.scene.plots if p isa Makie.Poly && Makie.transformation(p).translation[][3] == 100]   # cursor box, insert box
inset_texts(h) = [only(p.text[]) for p in h.ax_ts.scene.plots if p isa Makie.Text && Makie.transformation(p).translation[][3] == 101]   # what they draw
@testset "insets: the cursor box and the insert box stay inside the axis (3 modes x 3 insert kinds, longest texts)" begin
    for kind in (:native, :box, :polygon), mi in 1:3
        app = build(); h = app.handles
        if kind === :box
            h.series_menu.i_selected[] = 2
        elseif kind === :polygon
            close_poly!(h); h.poly_series_btn.clicks[] += 1
            @test wait_for(() -> !h.poly_series_busy[] && h.series_kind[] === :polygon)
        end
        h.mode_menu.i_selected[] = mi; Makie.colorbuffer(app.fig)
        @test h.series_kind[] === kind
        w = h.ax_ts.scene.viewport[].widths[1]; rs = inset_rects(h)
        @test length(rs) == 2 && all(r -> r.origin[1] >= 0 && r.origin[1] + r.widths[1] < w, rs)
        @test rs[1].origin[1] + rs[1].widths[1] < rs[2].origin[1]                                  # the two boxes do not overlap
    end
    # the longest texts: the cursor readout of a refused request names the map's day too, and the longest polygon insert the series accepts (one side of 0°E,
    # 500 x 500 cells = 250,000, the bounding box limit) has two long ranges, built here by the real `series_insert`. The box clips its text to what the axis
    # leaves it (`add_inset_text!`): whole text in the two single-axis modes, clipped with "…" in "Anomaly + SST" (a narrower axis), always inside the axis.
    longest = ExplorerCore.series_insert(:polygon, (cells = 250000, lon = (20.125, 144.875), lat = (-62.375, 62.375)))
    @test longest == "Polygon area, 250000 cells, 20.125–144.875°E, 62.375°S–62.375°N"
    for mi in 1:3
        app = build(); h = app.handles; h.mode_menu.i_selected[] = mi
        h.series_insert_obs[] = longest
        h.apply_range!("2020-02-03, 2020-02-05")                                                   # refused (no Zarr day in the range): the map stays on 2020-02-02
        @test occursin("(map shows", h.cursor_text[]); Makie.colorbuffer(app.fig)
        w = h.ax_ts.scene.viewport[].widths[1]; rs = inset_rects(h)
        @test length(rs) == 2 && rs[2].origin[1] + rs[2].widths[1] < w
        shown = inset_texts(h)[2]
        if mi == 3
            @test shown != longest && contains(shown, "…") && startswith(shown, "Polygon ") && endswith(shown, "°N") && length(shown) < length(longest)
        else
            @test shown == longest
        end
    end
end

@testset "the centre of the map: default, 20 and 180" begin
    DEF = ExplorerCore.FRAME_CENTRE
    @test DEF == -160.0
    for (c, label) in ((DEF, "default"), (20.0, "20"), (180.0, "180"))
        app = c == 20.0 ? build() : c == DEF ? build_explorer(; app_kwargs()..., jld2 = Climatology.JLD2) : build(centre = c); h = app.handles
        w, e = ExplorerCore.frame_west(c), ExplorerCore.frame_east(c)
        @test h.centre[] == c && h.centre_box.displayed_string[] == string(Int(ExplorerCore.wrap180(c))) && h.centre_box.stored_string[] == h.centre_box.displayed_string[]
        fl = app.ax_map.finallimits[]; @test fl.origin[1] ≈ w && fl.origin[1] + fl.widths[1] ≈ e && fl.origin[2] ≈ -90 && fl.widths[2] ≈ 180   # the view is the whole window
        @test h.req_xy[] == Point2f(ExplorerCore.data_to_display(205.125; centre = c), 25.125)                 # the startup marker, in the frame
        @test occursin("Map centred on $(ExplorerCore.lon_label(c)), edge at $(ExplorerCore.lon_label(e))", h.details_text[])
        @test occursin("Map centred on $(ExplorerCore.lon_label(c))", h.provenance[])
        # a typed location is a data longitude; the marker follows in the frame, and the location box reads -180...180
        h.select_at!(100.3, 40.2)
        @test h.req_xy[] == Point2f(ExplorerCore.data_to_display(100.375; centre = c), 40.125) && h.loc_box.displayed_string[] == "100.375, 40.125"
        # polygon: a vertex outside the window is refused with the wording of this frame; one inside gives a mean
        h.tools.poly_closed[] = false; h.tools.poly_verts[] = Point2f[(e + 5, 20), (e + 20, 20), (e + 20, 30)]; h.tools.poly_closed[] = true
        @test startswith(h.poly_stat_text[], "Polygon mean: not computed.\nPoints beyond the map") && occursin("$(ExplorerCore.lon_label(e)) edge", h.poly_stat_text[])
        x0 = ExplorerCore.data_to_display(100.0; centre = c)
        h.tools.poly_closed[] = false; h.tools.poly_verts[] = Point2f[(x0, 20), (x0 + 10, 20), (x0 + 10, 30)]; h.tools.poly_closed[] = true
        @test occursin("cells valid", h.poly_stat_text[]) && !occursin("not computed", h.poly_stat_text[])
        # the status line under the polygon buttons names this frame's edge
        stat = only(filter(b -> b isa Makie.Label && occursin("no crossing of the", b.text[]), app.fig.content))
        @test occursin("no crossing of the $(ExplorerCore.edge_label(c)) edge", stat.text[])
    end
end

# The plotted columns of the heatmap: its x (Makie keeps the cell edges, 1441 values: the centres are their midpoints) and its matrix.
heat(h) = ((e = h.hm[1][]; (e[1:end-1] .+ e[2:end]) ./ 2), h.hm[3][])
lon_grid() = collect(range(0.125, 359.875; length = 1440))

@testset "set_centre!: the live centre" begin
    E = ExplorerCore
    reset_reads!(); app = build(); h = app.handles                               # built on 20
    @test h.centre[] == 20.0 && h.centre_box.displayed_string[] == "20" && h.centre_box.stored_string[] == "20" && h.centre_box.placeholder[] == "longitude °E"
    @test E.centre_label(-160.0) == "160°W (edge 20°E)" && E.centre_label(180.0) == "180° (edge 0°)" && E.centre_label(0.0) == "0° (edge 180°)"
    @test build(centre = 100.0).handles.centre_box.displayed_string[] == "100" && build(centre = 200.0).handles.centre_box.displayed_string[] == "-160"   # the text is the wrapped value
    day!(h, 3); h.anom_level[] = 1.0; h.sst_level[] = 12.0
    z0 = copy(app.map_obs.z[]); ov1 = copy(h.ov[1].z[]); ov2 = copy(h.ov[2].z[])
    @test heat(h)[2] == E.to_display_order(z0, E.display_order(lon_grid(); centre = 20.0)[1])      # centre 20: the columns from 200.125
    h.select_at!(205.3, 25.2); xy0 = h.req_xy[]
    reads0 = (zarr_reads(), file_reads())
    n0 = length(h.activity[]); nax = length(filter(c -> c isa Axis, app.fig.content)); nplots = length(app.ax_map.scene.plots)
    limits!(app.ax_map, 100, 150, 0, 40)                                              # a zoom: reset by the change
    typed(h, txt) = (h.centre_box.displayed_string[] = txt; h.centre_box.stored_string[] = txt)              # what typing a value and pressing Enter does
    typed(h, "-160")                                                                   # the default
    @test h.centre[] == -160.0
    fl = app.ax_map.finallimits[]; @test fl.origin[1] ≈ -340 && fl.origin[1] + fl.widths[1] ≈ 20 && fl.origin[2] ≈ -90 && fl.widths[2] ≈ 180
    perm, lon = E.display_order(lon_grid(); centre = -160.0)
    @test heat(h)[1] ≈ lon && heat(h)[2] == z0[perm, :]                                # the heatmap has the new columns and longitudes, in place
    @test app.map_obs.z[] == z0                                                        # the data are untouched
    @test h.ov[1].z[] == ov1[perm, :] && h.ov[2].z[] == ov2[perm, :]                   # the contour fields follow, the same day and data
    @test h.req_xy[] == Point2f(E.data_to_display(205.375; centre = -160.0), 25.125) && h.req_xy[] == xy0   # 205.3 is in the cell centred on 205.375, inside both windows: the marker stays
    @test h.loc_box.displayed_string[] == "-154.625, 25.125"                           # the box is wrapped to -180...180, whatever the frame
    @test (zarr_reads(), file_reads()) == reads0                                      # nothing was read again
    @test occursin("Map centred on 160°W, edge at 20°E", h.details_text[]) && occursin("Map centred on 160°W", h.provenance[])
    @test h.activity[][1].severity === :info && h.activity[][1].message == "Map centred on 160°W (edge 20°E); view reset" && length(h.activity[]) == n0 + 1
    @test length(filter(c -> c isa Axis, app.fig.content)) == nax && length(app.ax_map.scene.plots) == nplots      # nothing was rebuilt
    stat = only(filter(b -> b isa Makie.Label && occursin("no crossing of the", b.text[]), app.fig.content))
    @test occursin("no crossing of the 20°E edge", stat.text[])
    # a new day after the change: the map and the contours come in the new order
    day!(h, 4); @test heat(h)[2] == app.map_obs.z[][perm, :] && h.ov[1].z[] == E.to_display_order(h.ov[1].z[][sortperm(perm), :], perm)
    # centre 180 (0...360): the display order is the data order
    typed(h, "180")
    @test h.centre[] == 180.0 && heat(h)[2] == app.map_obs.z[] && heat(h)[1] ≈ lon_grid()
    fl = app.ax_map.finallimits[]; @test fl.origin[1] ≈ 0 && fl.origin[1] + fl.widths[1] ≈ 360
    @test h.req_xy[][1] ≈ 205.375
    # the same centre again does nothing
    na = length(h.activity[]); typed(h, "180"); h.set_centre!(180.0); blur!(h.centre_box); @test length(h.activity[]) == na
    # a place that is in a different position in the two frames: the marker moves by 360 degrees, the Location box does not change
    h.set_centre!(20.0); h.select_at!(100.3, 40.2); @test h.req_xy[] == Point2f(100.375, 40.125) && h.loc_box.displayed_string[] == "100.375, 40.125"
    h.set_centre!(-160.0); @test h.req_xy[] == Point2f(-259.625, 40.125) && h.loc_box.displayed_string[] == "100.375, 40.125"
    # the menu follows a call
    h.set_centre!(0.0); @test h.centre_box.displayed_string[] == "0" && h.centre_box.stored_string[] == "0" && h.centre[] == 0.0 && h.req_xy[] == Point2f(100.375, 40.125)
end

@testset "the Centre box: type a value, Enter or leave the box; the same rules as the date range and the location" begin
    E = ExplorerCore
    reset_reads!(); app = build(); h = app.handles                                       # built on 20
    typed(txt) = (h.centre_box.displayed_string[] = txt; h.centre_box.stored_string[] = txt)
    shown() = (h.centre[], h.centre_box.displayed_string[], h.centre_box.stored_string[])
    @test shown() == (20.0, "20", "20")
    n0 = length(h.activity[])
    # Enter (the stored string changes) applies; the box shows the value in use
    typed("100"); @test shown() == (100.0, "100", "100") && h.activity[][1].message == "Map centred on 100°E (edge 80°W); view reset" && length(h.activity[]) == n0 + 1
    # a hemisphere letter and a degree sign
    typed("160W"); @test shown() == (-160.0, "-160", "-160")
    typed("20°E"); @test shown() == (20.0, "20", "20")
    # another way to say the same map: wrapped, and the figure follows the wrapped value
    typed("380"); @test shown() == (20.0, "20", "20")                                   # 380 is 20: no change
    typed("200"); @test shown() == (-160.0, "-160", "-160")
    # leaving the box applies what is displayed, without Enter: type (displayed only), then click elsewhere
    h.centre_box.displayed_string[] = "180"; @test h.centre[] == -160.0                     # typing alone changes nothing
    blur!(h.centre_box); @test shown() == (180.0, "180", "180")
    # empty means the default
    typed(""); @test shown() == (-160.0, "-160", "-160")
    h.centre_box.displayed_string[] = "0"; blur!(h.centre_box); h.centre_box.displayed_string[] = ""; blur!(h.centre_box); @test h.centre[] == -160.0
    # a bad text changes nothing, says why in the status line and the Activity, and the box goes back to the value in use
    na = length(h.activity[])
    for bad in ("abc", "20 40", "20N", "1e3")
        typed(bad)
        @test shown() == (-160.0, "-160", "-160")
        @test h.activity[][1].severity === :warning && startswith(h.activity[][1].message, "Centre must be one longitude in degrees east") && h.map_status[] == h.activity[][1].message
        @test occursin("(got \"$bad\")", h.activity[][1].message)
    end
    @test length(h.activity[]) == na + 4                                                  # one warning each, nothing else
    # the same centre again: nothing logged (the date range and the location do not log a repeat either)
    nb = length(h.activity[]); typed("-160"); blur!(h.centre_box); @test length(h.activity[]) == nb
    # applying changes what set_centre! changes: the heatmap follows the typed value
    typed("100")
    perm, lon = E.display_order(lon_grid(); centre = 100.0); @test heat(h)[1] ≈ lon && heat(h)[2] == app.map_obs.z[][perm, :]
    @test app.ax_map.finallimits[].origin[1] ≈ -80 && app.ax_map.finallimits[].widths[1] ≈ 360
    # the box lies in the Map group (hidden with it) and inside the figure
    @test h.centre_box.blockscene.visible[] == false         # the Locations group is open at the start
    h.open_group[] = 4; sleep(0.3)
    @test h.centre_box.blockscene.visible[]
    bb = h.centre_box.layoutobservables.computedbbox[]
    @test bb.widths[1] > 50 && bb.origin[1] + bb.widths[1] <= size(app.fig.scene)[1]
    h.open_group[] = 3
end

@testset "set_centre!: polygon, proposal and polygon series" begin
    E = ExplorerCore
    reset_reads!(); app = build(); h = app.handles                                     # centre 20: -160...200
    day!(h, 3)
    # the same cells before and after: the polygon moves with the map
    close_poly!(h, Point2f[(150, 20), (160, 20), (160, 30)])
    @test occursin("cells valid", h.poly_stat_text[]); m20 = h.poly_stat_text[]
    h.set_centre!(180.0); @test h.tools.poly_closed[] && h.tools.poly_verts[] == Point2f[(150, 20), (160, 20), (160, 30)] && h.poly_stat_text[] == m20
    h.set_centre!(-160.0)                                                              # window -340...20: 150...160 is -210...-200
    @test h.tools.poly_closed[] && h.tools.poly_verts[] == Point2f[(-210, 20), (-200, 20), (-200, 30)] && h.poly_stat_text[] == m20
    h.set_centre!(20.0); @test h.tools.poly_verts[] == Point2f[(150, 20), (160, 20), (160, 30)]      # and back
    # across Greenwich: still one piece for the centres whose seam is elsewhere
    close_poly!(h, Point2f[(-10, 0), (10, 0), (10, 10), (-10, 10)]); mg = h.poly_stat_text[]; @test occursin("3200 of 3200 cells valid", mg)
    h.set_centre!(-160.0); @test h.tools.poly_verts[] == Point2f[(-10, 0), (10, 0), (10, 10), (-10, 10)] && h.poly_stat_text[] == mg
    h.set_centre!(20.0)
    # a polygon the new edge would cut is cleared, with a warning in the Activity and the status line
    close_poly!(h, Point2f[(10, 0), (30, 0), (30, 10), (10, 10)])                      # 10...30 degE: the edge of centre -160 is 20 degE
    n0 = length(h.activity[]); h.set_centre!(-160.0)
    @test isempty(h.tools.poly_verts[]) && !h.tools.poly_closed[] && occursin("no polygon", h.poly_stat_text[])
    @test h.activity[][2].severity === :warning && h.activity[][2].message == "Polygon cleared: the new edge of the map, 20°E, would cut it." && h.map_status[] == h.activity[][2].message
    @test h.activity[][1].message == "Map centred on 160°W (edge 20°E); view reset" && h.activity[][3].message == "Polygon reopened or cleared" && length(h.activity[]) == n0 + 3   # the clearing is logged by the polygon events, then the warning, then the change
    # no polygon: no warning
    n1 = length(h.activity[]); h.set_centre!(180.0); @test length(h.activity[]) == n1 + 1 && h.activity[][1].severity === :info
    # a pending proposal in point mode moves with the map (the same place), and the Location box shows it wrapped
    h.set_centre!(20.0)
    h.tools.mode[] = :point; h.tools.pending_xy[] = [Point2f(190.0, 10.0)]
    h.set_centre!(180.0); @test h.tools.pending_xy[] == [Point2f(190.0, 10.0)] && h.loc_box.displayed_string[] == "-170.0, 10.0"   # 190 is inside 0...360 and inside -160...200: it stays
    h.set_centre!(-160.0); @test h.tools.pending_xy[] == [Point2f(-170.0, 10.0)] && h.loc_box.displayed_string[] == "-170.0, 10.0"  # window -340...20: the same place, 360 to the left
    h.set_centre!(20.0); @test h.tools.pending_xy[] == [Point2f(190.0, 10.0)]
    h.tools.mode[] = :none; h.tools.pending_xy[] = Point2f[]
    # a polygon series made on centre 20 keeps the vertices it was made with, in the frame of the map now
    close_poly!(h, Point2f[(150, 20), (160, 20), (160, 30)]); h.poly_series_btn.clicks[] += 1
    @test wait_for(() -> !h.poly_series_busy[] && h.series_kind[] === :polygon)
    h.set_centre!(-160.0)
    snap = app.export_png.snapshot()
    @test snap["series"]["region"]["verts"] == Float64[-210 20; -200 20; -200 30]
    @test occursin("centre -160", snap["polygon"]["frame"]) && occursin("-340 to 20", snap["polygon"]["frame"])
    @test h.tools.poly_verts[] == Point2f[(-210, 20), (-200, 20), (-200, 30)]
    # and the refusals use the frame of the moment: a vertex beyond the new edge
    close_poly!(h, Point2f[(10, 20), (30, 20), (30, 30)])
    @test startswith(h.poly_stat_text[], "Polygon mean: not computed.\nPoints beyond the map") && occursin("20°E edge", h.poly_stat_text[])
end

@testset "animation: play, stop, resume, speed, and where it ends" begin
    reset_reads!(); app = build(); h = app.handles                       # 9 file days; the fake Zarr store ends on day 6
    ndays = length(h.day_slider.range[])
    speed(txt) = (h.speed_box.displayed_string[] = txt; h.speed_box.stored_string[] = txt)
    @test ndays == 9 && h.playing[] == false && h.play_btn.label[] == "▶ Play" && !hasproperty(h, :stop_btn) && !hasproperty(h, :speed_go_btn) && !hasproperty(h, :centre_go_btn) && !hasproperty(h, :go_btn)
    @test h.speed_box.displayed_string[] == "5, 1" && h.speed_box.stored_string[] == "5, 1" && h.play_speed[] == (fps = 5.0, step = 1)
    @test h.speed_box.placeholder[] == "fps, days/frame"
    @test h.cycle_toggle.active[] == true                                                                            # Cycle is on by default
    h.cycle_toggle.active[] = false                                                                                  # the next checks are about the end of the range
    # the speed box: Enter and Go, a bad text changes nothing and says why
    speed("30, 1"); @test h.play_speed[] == (fps = 30.0, step = 1) && h.speed_box.displayed_string[] == "30, 1"
    speed("10"); @test h.play_speed[] == (fps = 10.0, step = 1) && h.speed_box.displayed_string[] == "10, 1"          # the box shows the pair in use
    h.speed_box.displayed_string[] = "20, 2"; @test h.play_speed[] == (fps = 10.0, step = 1)                          # typing alone changes nothing
    blur!(h.speed_box); @test h.play_speed[] == (fps = 20.0, step = 2) && h.speed_box.stored_string[] == "20, 2"
    na = length(h.activity[])
    for bad in ("abc", "0", "99", "5, 0")
        speed(bad)
        @test h.play_speed[] == (fps = 20.0, step = 2) && h.speed_box.displayed_string[] == "20, 2" && h.speed_box.stored_string[] == "20, 2"
        @test h.activity[][1].severity === :warning && startswith(h.activity[][1].message, "Speed must be frames per second") && h.map_status[] == h.activity[][1].message
        @test occursin("(got \"$bad\")", h.activity[][1].message)
    end
    @test length(h.activity[]) == na + 4
    speed(""); @test h.play_speed[] == (fps = 5.0, step = 1) && h.speed_box.displayed_string[] == "5, 1"                # empty: the default
    # Zarr map source: play from day 1; the store ends on day 6, so the animation stops there and says why
    speed("30, 1"); day!(h, 1); sleep(0.5); e0 = h.select_epoch[]; zr0 = zarr_reads()
    h.play_btn.clicks[] += 1
    @test h.playing[] || h.day_slider.value[] > 1                                                                    # it started (a very fast run may already be over)
    @test wait_for(() -> !h.playing[])
    @test h.day_slider.value[] == 6 && h.map_shown[].date == h.zarr_cov[2] && h.day_live[] == 6                      # the last Zarr day: the map, the slider and the cursor agree
    @test any(m -> occursin("Animation started at $(DAYS[1])", m), messages(h))
    stop_msg = only(filter(m -> startswith(m, "Animation finished at"), messages(h)))     # the end of the store is the end of the range, and it says so
    @test startswith(stop_msg, "Animation finished at $(h.zarr_cov[2]) (the Zarr store ends there") && h.activity[][1].message == stop_msg && h.activity[][1].severity === :info
    @test h.play_btn.label[] == "▶ Play" && zarr_reads() > zr0 && h.select_epoch[] == e0                              # maps were read; the selected place did not change
    @test h.series_kind[] === :native                                                                                # the series is the full record: it did not move
    # files map source: the same, but it runs to the last day, and says it finished
    h.map_menu.i_selected[] = 2; sleep(0.5); day!(h, 3); sleep(0.5)
    h.play_btn.clicks[] += 1
    @test wait_for(() -> !h.playing[]) && h.day_slider.value[] == 9 && h.map_shown[].date == DAYS[9]
    @test h.activity[][1].message == "Animation finished at $(DAYS[9])" && h.activity[][1].severity === :info && h.play_btn.label[] == "▶ Play"
    @test h.map_used[] === :files
    # play again at the last day: it starts again from the first day of the range
    n0 = length(h.activity[]); h.play_btn.clicks[] += 1
    @test wait_for(() -> !h.playing[]) && h.day_slider.value[] == 9 && any(m -> occursin("Animation started at $(DAYS[1])", m), messages(h)[1:length(h.activity[]) - n0 + 1])
    # the days per frame: 4 days a frame from day 1 shows days 1, 5, 9
    speed("30, 4"); day!(h, 1); sleep(0.4); seen = Date[]; stop_watch = on(h.map_shown) do sh; push!(seen, sh.date); end
    h.play_btn.clicks[] += 1; @test wait_for(() -> !h.playing[]); off(stop_watch)
    @test seen == [DAYS[5], DAYS[9]] && h.day_slider.value[] == 9
    # a Dates range limits it: from the first day of the range to its last, and a start before the range begins there
    h.apply_range!("2020-01-30, 2020-02-02"); sleep(0.5); lo, hi = first(h.day_slider.range[]), last(h.day_slider.range[])
    @test (lo, hi) == (3, 6) && h.day_slider.value[] == 6                                                            # the committed day was moved into the range
    speed("30, 1"); h.play_btn.clicks[] += 1; @test wait_for(() -> !h.playing[])
    @test h.day_slider.value[] == hi && h.activity[][1].message == "Animation finished at $(DAYS[hi])"
    h.apply_range!(""); sleep(0.4)
    # Stop in the middle, then Resume where it stopped; the speed applies while it plays
    speed("4, 1"); day!(h, 1); sleep(0.5)
    h.play_btn.clicks[] += 1
    @test wait_for(() -> h.day_slider.value[] >= 3) && h.playing[] && h.play_btn.label[] == "Pause"
    h.play_btn.clicks[] += 1                                                                                         # the same button pauses
    @test !h.playing[] && h.play_btn.label[] == "▶ Resume"
    stopped_at = h.day_slider.value[]; sleep(0.6); @test h.day_slider.value[] == stopped_at && 3 <= stopped_at < 9      # it stays where it stopped
    @test h.activity[][1].message == "Animation paused at $(DAYS[stopped_at])" && h.activity[][1].severity === :info
    n1 = length(h.activity[]); h.stop_play!(); @test length(h.activity[]) == n1                                           # Pause when not playing: nothing
    speed("30, 1"); h.play_btn.clicks[] += 1                                                                          # resume, faster
    @test wait_for(() -> !h.playing[]) && h.day_slider.value[] == 9 && h.activity[][1].message == "Animation finished at $(DAYS[9])"
    @test h.play_btn.label[] == "▶ Play"
    # one button: Play, Pause, Resume, Pause; start_play! while playing does nothing (one task only)
    speed("2, 1"); day!(h, 1); sleep(0.5); h.play_btn.clicks[] += 1
    @test wait_for(() -> h.playing[]); n2 = length(h.activity[]); h.start_play!(); h.start_play!()
    @test length(h.activity[]) == n2 && h.playing[] && h.play_btn.label[] == "Pause"
    h.play_btn.clicks[] += 1; @test !h.playing[] && h.play_btn.label[] == "▶ Resume" && startswith(h.activity[][1].message, "Animation paused at")
    h.play_btn.clicks[] += 1; @test h.playing[] && h.play_btn.label[] == "Pause" && startswith(h.activity[][1].message, "Animation resumed at")
    h.play_btn.clicks[] += 1; @test !h.playing[]
    # the controls lie in the Map group, inside the figure
    h.open_group[] = 2; sleep(0.3)
    for b in (h.play_btn, h.speed_box)
        @test b.blockscene.visible[]
        bb = b.layoutobservables.computedbbox[]; @test bb.widths[1] > 15 && bb.origin[1] >= 0 && bb.origin[1] + bb.widths[1] <= size(app.fig.scene)[1] && bb.origin[2] >= 0
    end
    h.open_group[] = 3
end

@testset "animation: cycle around, and the speed in words" begin
    reset_reads!(); app = build(); h = app.handles
    speed(txt) = (h.speed_box.displayed_string[] = txt; h.speed_box.stored_string[] = txt)
    # the two numbers in words, next to the box, kept in step with the speed in use
    @test h.speed_hint.text[] == "5 fps, 1 day per frame"
    speed("12.5, 7"); @test h.speed_hint.text[] == "12.5 fps, 7 days per frame"
    speed("abc"); @test h.speed_hint.text[] == "12.5 fps, 7 days per frame"
    # Cycle on (default), files source: at the last day it goes back to the first and keeps playing until Stop
    h.map_menu.i_selected[] = 2; sleep(0.5); speed("30, 1"); day!(h, 7); sleep(0.4)
    @test h.cycle_toggle.active[]
    seen = Date[]; w = on(h.map_shown) do sh; push!(seen, sh.date); end
    h.play_btn.clicks[] += 1
    @test wait_for(() -> length(seen) >= 6) && h.playing[]
    h.play_btn.clicks[] += 1; off(w); @test !h.playing[]
    @test seen[1:4] == [DAYS[8], DAYS[9], DAYS[1], DAYS[2]]                                                           # 8, 9, then around to 1, 2
    @test any(m -> startswith(m, "Animation cycles back to $(DAYS[1])"), messages(h))
    @test !any(m -> startswith(m, "Animation finished"), messages(h))
    # Play from the last frame with Cycle on starts at once, from the first day
    day!(h, 9); sleep(0.4); seen = Date[]; w = on(h.map_shown) do sh; push!(seen, sh.date); end
    h.play_btn.clicks[] += 1; @test wait_for(() -> length(seen) >= 3); h.play_btn.clicks[] += 1; off(w)
    @test seen[1] == DAYS[1] || seen[1] == DAYS[2]
    # Cycle off: it stops at the last day
    h.cycle_toggle.active[] = false; day!(h, 7); sleep(0.4); h.play_btn.clicks[] += 1
    @test wait_for(() -> !h.playing[]) && h.day_slider.value[] == 9 && h.activity[][1].message == "Animation finished at $(DAYS[9])"
    # Zarr source with Cycle on: the store's last day is the end, then back to the first day of the range
    h.cycle_toggle.active[] = true; h.map_menu.i_selected[] = 1; sleep(0.5); day!(h, 5); sleep(0.4)
    seen = Date[]; w = on(h.map_shown) do sh; push!(seen, sh.date); end
    h.play_btn.clicks[] += 1; @test wait_for(() -> length(seen) >= 4) && h.playing[]
    h.play_btn.clicks[] += 1; off(w)
    @test seen[1:3] == [DAYS[6], DAYS[1], DAYS[2]]
    h.open_group[] = 2; sleep(0.3); @test h.cycle_toggle.blockscene.visible[]; h.open_group[] = 3
end

@testset "exports: the polygon as GeoJSON" begin
    out = mktempdir(); app = build(; out = out); h = app.handles; ex = app.export_png; dir = joinpath(out, "exports")
    @test ex.buttons.polygon.label[] == "Save polygon as GeoJSON"
    # no polygon, an open one: refused with the reason, nothing written or created
    r = ex.run(:polygon); @test !r.ok && occursin("no polygon drawn", r.message) && !ispath(dir)
    h.tools.poly_verts[] = copy(SQ[1:3]); r = ex.run(:polygon); @test !r.ok && occursin("press Close", r.message) && !ispath(dir)
    # closed: the file, its name, its ring
    close_poly!(h); r = ex.run(:polygon)
    @test r.ok && r.message == "Saved " * basename(r.file) && realpath(dirname(r.file)) == realpath(dir) && basename(r.file) == "oisst_polygon_4pts_150.0to160.0E_20.0to30.0N.geojson"
    txt = read(r.file, String); @test txt == ExplorerCore.polygon_geojson([(Float64(p[1]), Float64(p[2])) for p in SQ], true; centre = h.centre[]).text
    @test occursin("\"coordinates\":[[[150.0,20.0],[160.0,20.0],[160.0,30.0],[150.0,30.0],[150.0,20.0]]]", txt)
    @test !any(startswith(".tmp_"), readdir(dir))                                                                 # no temporary file left
    # the button: one Activity entry with the file name (clipped in the middle when long, as for the other exports), and the file path in Details
    n0 = length(h.activity[]); ex.buttons.polygon.clicks[] += 1
    @test wait_for(() -> length(h.activity[]) > n0) && (m = h.activity[][1].message; startswith(m, "saved oisst_polygon") && endswith(m, ".geojson")) && h.last_export[] == r.file
end

@testset "glitch fixes: Marks toggle, colours that follow the colormap, year ticks, a steady cursor box, the MP4 button hidden" begin
    app = build(); h = app.handles
    # Marks: the point marker, the 10° box and the polygon follow the toggle; a drawing mode shows the polygon anyway
    marks() = filter(p -> p isa Makie.Lines || p isa Makie.Scatter, app.ax_map.scene.plots)     # 7: the box outline, the point marker (2), the polygon (halo line, dashed line, vertices) and the proposed-point ring
    close_poly!(h)
    @test h.marks_toggle.active[] && length(marks()) == 7 && all(p -> p.visible[], marks())
    h.marks_toggle.active[] = false
    @test !any(p -> p.visible[], marks()) && h.req_xy[] isa Point2f && details_line(h, "Polygon") == "Polygon: closed, 4 vertices"   # all hidden; the selection and the polygon are kept
    polybtn(app, "Draw polygon").clicks[] += 1
    @test count(p -> p.visible[], marks()) == 4                                                    # drawing: the polygon (halo, dashed line, vertices) and the proposed-point ring show anyway
    polybtn(app, "Click map…").clicks[] += 1; @test !any(p -> p.visible[], marks()); h.marks_toggle.active[] = true
    @test all(p -> p.visible[], marks())
    # colours: from the colormap, the SST contour differs from the anomaly one, and they follow a new colormap
    lum(name) = ExplorerCore.MARK_CANDIDATES[findfirst(x -> x[1] == name, ExplorerCore.MARK_CANDIDATES)][2]
    c0 = (h.anom_color[], h.sst_color[], h.poly_color[]); @test all(c -> c in first.(ExplorerCore.MARK_CANDIDATES), c0) && h.anom_color[] != h.sst_color[]
    h.cmap_menu.i_selected[] = 2            # viridis (dark to light)
    c1 = (h.anom_color[], h.sst_color[], h.poly_color[]); @test all(c -> c in first.(ExplorerCore.MARK_CANDIDATES), c1) && h.anom_color[] != h.sst_color[]
    cm = Makie.to_colormap(h.cmap[]); lums = [ExplorerCore.relative_luminance(c.r, c.g, c.b) for c in cm]
    @test h.poly_color[] == ExplorerCore.pick_mark_color(lums)                                              # the polygon is judged on the whole colormap
    @test h.ov[1].color[] == h.anom_color[] && h.ov[2].color[] == h.sst_color[]                             # the overlays carry the same colours
    h.anom_level[] = 1.0; h.sst_level[] = 12.0
    @test occursin("($(h.anom_color[]))", app.ax_map.xlabel[]) && occursin("($(h.sst_color[]))", app.ax_map.xlabel[])             # the x label names the colours in use
    # the time series x axis: ticks at most 5 years apart over the record
    xt = h.ax_ts.xticks[]; v, l = xt(1982.0, 2026.0); @test v == collect(1985.0:5:2025.0) && l[1] == "1985"          # a long record: the year ticks
    v, l = xt(2020.07, 2020.09); @test length(v) >= 2 && length(v) == length(l) && all(x -> 2020.07 - 1e-9 <= x <= 2020.09 + 1e-9, v)   # a few days: Makie's ticks, not none
    # the cursor box keeps its width while the text changes, so the box after it stays
    w0 = h.cursor_inset.box[].widths[1]; @test w0 == 6 * 42 + 12
    day!(h, 3); @test h.cursor_inset.box[].widths[1] == w0
    fail_zarr!(true); day!(h, 4); @test occursin("map shows", h.cursor_text[]) && h.cursor_inset.box[].widths[1] == w0; fail_zarr!(false)   # the long form: the same width
    # the MP4 button is not shown (its code and the export still work: see the MP4 testset)
    @test !h.export_btns.video.blockscene.visible[] && h.export_btns.video.label[] == "Save animation as MP4"
    h.open_group[] = 6; @test !h.export_btns.video.blockscene.visible[] && h.export_btns.polygon.blockscene.visible[]          # opening the Export group does not bring it back
    @test colorbuffer(app.fig) isa AbstractMatrix
end

@testset "step A: the y label on one line, Details and Activity filled to their width" begin
    app = build(); h = app.handles; colorbuffer(app.fig)
    # the y label: the whole text on one line at a size that fits the panel; two rows only when nothing fits
    H = h.ts_height[]; @test H > 100 && H == h.ax_ts.scene.viewport[].widths[2] - 8
    h.series_mode[] = :sst; h.mode_menu.i_selected[] = 2
    @test h.series_ylabel[] == "Sea-surface temperature\n(degC)" && h.ylabel_text[] == "Sea-surface temperature (degC)" && 10 <= h.ylabel_size[] <= 16 &&
          ExplorerCore.text_width(h.ylabel_text[], h.ylabel_size[]) <= H && h.ax_ts.ylabel[] == h.ylabel_text[] && h.ax_ts.ylabelsize[] == h.ylabel_size[]
    h.mode_menu.i_selected[] = 1
    # the anomaly label (the whole name is 253 px at size 10) is too long for this 214 px panel: the abbreviated words on ONE line, not two rows
    @test h.ylabel_text[] == "Daily-clim. anomaly (degC, vs 1992–2011)" && h.ylabel_size[] == 11 && !occursin('\n', h.ylabel_text[])
    @test h.series_title[] == "Daily-climatology anomaly (Zarr)" || !occursin("clim.", h.series_title[])           # the quantity name stays whole in the title
    @test h.ylabel_text[] == ExplorerCore.ylabel_fit(h.series_ylabel[], H).text && h.ylabel_size[] == ExplorerCore.ylabel_fit(h.series_ylabel[], H).fontsize
    # the label follows the panel: a shorter panel (the row of the figure is fixed at a smaller height) gives a smaller size or the shorter wording
    full(txt) = replace(txt, "\n" => " ")
    rowsize!(app.fig.layout, 2, Fixed(150)); colorbuffer(app.fig)
    H2 = h.ts_height[]; @test H2 < H && h.ylabel_text[] == ExplorerCore.ylabel_fit(h.series_ylabel[], H2).text && h.ylabel_size[] == ExplorerCore.ylabel_fit(h.series_ylabel[], H2).fontsize
    @test (h.ylabel_text[] != full(h.series_ylabel[])) || h.ylabel_size[] <= 11                                  # not at the size of the tall panel
    rowsize!(app.fig.layout, 2, Fixed(400)); colorbuffer(app.fig)
    H3 = h.ts_height[]; @test H3 > H && h.ylabel_text[] == ExplorerCore.ylabel_fit(h.series_ylabel[], H3).text
    @test ExplorerCore.text_width(h.ylabel_text[], h.ylabel_size[]) <= H3 || occursin('\n', h.ylabel_text[])
    # Details and Activity: the lines are as wide as the window allows, no wider
    for t in (h.details_text[], join(["Details line number $k, a few words more to fill" for k in 1:30], "\n"))
        L = ExplorerCore.wrap_px(t, ExplorerCore.TEXT_PX, ExplorerCore.TEXT_FS)
        @test all(l -> ExplorerCore.text_width(l, ExplorerCore.TEXT_FS) <= ExplorerCore.TEXT_PX, L)
    end
    # a long output folder is shown whole in Details (no "…"), over several lines none wider than the window; Activity still clips a path (40 characters)
    deep = joinpath(mktempdir(), "a_long_folder_name_" * "x" ^ 20, "and_another_long_one_" * "y" ^ 20)
    hd = build_explorer(; app_kwargs()..., output_request = (dir = deep, chosen_by = "test"), jld2 = Climatology.JLD2).handles
    outline = details_line(hd, "Output folder"); @test !occursin("…", outline) && occursin(joinpath("a_long_folder_name_" * "x" ^ 20, "and_another_long_one_" * "y" ^ 20), outline)
    Lo = ExplorerCore.wrap_px(hd.details_text[], ExplorerCore.TEXT_PX, ExplorerCore.TEXT_FS)
    @test !any(l -> occursin("…", l), Lo) && all(l -> ExplorerCore.text_width(l, ExplorerCore.TEXT_FS) <= ExplorerCore.TEXT_PX, Lo) && length(Lo) > length(split(hd.details_text[], "\n"))
    for k in 1:6; h.log_activity!(:info, "Entry $k: " * join(fill("words", 14), " ")); end
    lines = h.activity_lines_obs[]; @test length(lines) > 6 && all(l -> ExplorerCore.text_width(l, ExplorerCore.TEXT_FS) <= ExplorerCore.TEXT_PX, lines)
    h.open_group[] = 7; @test h.details_win.label.width[] == 258; h.open_group[] = 8; @test h.activity_win.label.width[] == 258             # the window is 258 px wide when its group is open
    @test colorbuffer(app.fig) isa AbstractMatrix
end

