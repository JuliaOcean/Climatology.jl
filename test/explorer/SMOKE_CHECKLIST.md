# OISST Explorer: release smoke checklist (manual, browser)

Run by hand before a release, with local data and a Zarr store, in a Julia session with WGLMakie. The automated tests (`test/explorer/run_tests.jl`, tiers `core adapter native makie cairo app`)
use synthetic data and do not cover a browser: mouse events, pixel widths and what WGLMakie renders are only checked here. Tick each line; note the date, the Climatology.jl version and the browser.

**Scripted part.** `test/explorer/check_real_data.jl` checks, headless and read only, with the real data and store, what can be checked without a person: the eight groups and seven export buttons, the start state (last Zarr day, native series, Activity), a native series at a real location, the output guard on the data folders, the PNG and JLD2 exports (clean and plain dashboards differ, the layout is restored), `explorer_stats`, the render, and that the data folder and the store are unchanged. Run it first (command in its header; about 40 s, CairoMakie). It does **not** cover mouse events, wheel zoom, pixel layout in a browser, polygons, the GeoJSON and MP4 exports, the date slider, Play, or contours: those are the items below.

Adapted from the checklist of the notebook version (last edited 2026-12-08). The items were carried over; they were **not** re-checked against the code when this file was restored.

**Setup**

```julia
using Climatology, WGLMakie, NCDatasets, Zarr
r = Climatology.OISSTExplorer.define_explorer(;
    data_path = "path/to/OISST", stats_path = Climatology.downloads.OISST_stats_download(),
    zarr_path = "path/to/store", output_dir = mktempdir())
r.figure
```

- [ ] `r.figure` shows in the browser tab without an error, and without a white-out when a control changes.
- [ ] The figure is 1200 px wide, with no overlap of the map, colorbar and control column.

**Map and frame**
- [ ] Longitude labels run −180° to 180° in 45° steps, latitude labels every 10°, grid lines sit on the ticks.
- [ ] A plain click on the map selects nothing. Ctrl/Cmd + wheel zooms, right-click without moving resets the view.
- [ ] Date slider: while dragging, the cursor in the series follows; on release the map and contours update. ▲ ▼ step one day.
- [ ] Map menu: the four quantity names appear; the map title changes with the field, and *Details* names the field, source and date of the map on screen.
- [ ] Eight groups (Data, Time, Locations, Display, Analysis, Export, Details, Activity): each opens and closes, opening one closes the others, and the column never reaches below the map row.
- [ ] No mouse events leak through a closed group: with Details or Activity open, the *Location* box, the menus and the buttons of the groups above and below still react, and a closed group's Textbox or Menu does not open when clicked through.

**Map sources and the Zarr end** (local data with the Zarr store; the files usually end a few days after it)
- [ ] The app starts on the last Zarr day (the date slider handle is not at the top if newer files exist); *Activity* says how many newer days exist only as NetCDF files.
- [ ] Drag the date slider past the end of the Zarr store and release: the map shows the last Zarr day, the *Cursor:* label says "(map shows <date>)" or the handle is on that day, the status line and one *Activity* refusal/notice explain it, and the contours stay with the map. Dragging again does not add a second entry for the same reason.
- [ ] With *Zarr store*, *OISST anomaly (provided)* is refused once (status line and *Activity*), the map and contours stay as they were; with *NetCDF files* it works and the newest file day can be read.
- [ ] Switching the map source to *NetCDF files* and back keeps the map and the contours on the same day; a refused or failed read leaves both unchanged.

**Selection and series**
- [ ] *Select point*, click, *Accept*: the series, its title and the density update; the Location box shows the point; typing `lon, lat` and pressing Enter works, and so does clicking elsewhere (there is no Go button any more); a bad text goes back to the last valid one.
- [ ] *Draw polygon*, click 3+ vertices, *Close*: the polygon mean shows; *Undo* reopens it, *Clear* removes it; a polygon across 0°E has a mean.
- [ ] *Polygon series* (Zarr only) reads a small polygon and plots it; a polygon across 0°E says it is not supported yet; one beyond the 160°W edge gets no value.
- [ ] Series menu (SST / daily anomaly / both), running mean, *Dates* range, right-click reset on the series; the density follows the running mean.
- [ ] *Anomaly + SST* shows two density panels; other modes show one.
- [ ] Classify menu and marine extremes toggle change the red/blue classes.

**Contours**
- [ ] A level typed in *Mon. anom.* and in *SST contour* draws lines with a halo, readable on the colormap; empty or `off` removes them; text that is not a number shows a message.

**Export** (group *Export*; the folder is `joinpath(output_dir, "exports")`, and *Details* gives `define_explorer` as the reason it was chosen)
- [ ] *Details* shows the output folder and, after an export, the file name of the last export; *Activity* records the file name only. *Save dashboard*, *Save clean dashboard*, *Save map*, *Save series* write PNGs that open and show the right part; the dashboard shows the controls as they were on screen, the clean dashboard (`_clean` in the name) has none, and after saving the controls and the layout on screen are as before.
- [ ] *Save data snapshot (JLD2)* writes one `.jld2`; `JLD2.load(file, "meta")` shows `schema_version = 1` and the provenance.
- [ ] With `output_dir` set to the data folder (or a folder inside it, or a link to it) *Details* says the folder is refused, *Activity* has a refusal entry from the start, and a click saves nothing, creates nothing and shows "Not saved: ..." in the status line.
- [ ] No file appears outside the output folder; the data folders and the Zarr store are unchanged.

**Details and Activity** (groups 6 and 7 of the control column; 18-line text windows with ▲ ▼ and a hint; the map, series and selection do not change when they open or close)
- [ ] *Details* lists, one line per fact: the data source, `OISST_PATH` (which `define_explorer` fills from `data_path`), the Zarr store and the days it covers (or why there is none), the time-series source and range, the running mean, the selected date, the map source, the polygon, the output folder, the file name of the last export, a short series sentence and the provenance; a long folder runs over several lines and is never cut with `…` (Activity and the status line do cut it). It follows a new location, a polygon edit, the running mean, the Dates range, the date slider (on release) and an export.
- [ ] ▲ ▼ scroll both windows by 9 lines and stop at the ends; the hint ("N more below", "N above, M below") matches; no text touches the buttons or the next header, also for the longest lines. Scrolling the page or zooming the map is not affected (there is no wheel scrolling in the windows).
- [ ] Every text box (Central longitude, Speed, Dates, location, the two contour levels): Enter applies, a click elsewhere applies, Escape cancels, a bad text goes back to the last valid value and the Activity says why. Play is one button: Play, Pause, Resume (check that the labels draw well). Export is two columns with the labels fitting, and all the widgets start at the same x.
- [ ] *Activity* is newest first as `HH:MM info|warn|refused message` with at most three lines per entry. It shows the start-up data source and Zarr coverage, a *Point selected: 154.875°W, 25.125°N* entry for each Accept or typed location (not at start-up and not when the series source is switched), *Polygon closed: N vertices* once on Close and *Polygon reopened or cleared* once on Undo of a closed polygon or Clear of a closed one (nothing for a refused Close, further Undo, or Clear of an open polygon), exports as `saved <file name>`, refusals (past the Zarr end, provided anomaly under Zarr, open polygon, across 0°E, beyond 160°W, a refused output folder), a bad location or Dates text, and source changes. A new entry brings the window back to the top. It stays quiet for mouse moves, slider drags, running-mean and field changes.
- [ ] After 50 events only the newest remain, all reachable by scrolling; a JLD2 snapshot saved afterwards has no activity in it; the clean dashboard PNG shows no control column, and the default dashboard PNG keeps it.

**Without a Zarr store** (omit `zarr_path`)
- [ ] The series is the 10°×10° box mean, the *Time series* menu has no native option, and *Activity* says why ("Native series unavailable: No native Zarr folder configured …").

**Without a Makie backend** (fresh session, `using Climatology` only)
- [ ] `Climatology.OISSTExplorer.build_explorer(; days = 1)` fails with the message that says a Makie backend is needed (not a bare `MethodError`).
