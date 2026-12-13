# OISST Explorer

An interactive explorer for NOAA's daily OISST v2.1 sea surface temperature (1/4°, 1982 to now), built by the package function
`Climatology.OISSTExplorer.define_explorer`. It returns a [Makie](https://docs.makie.org) figure
(interactive with [WGLMakie](https://docs.makie.org/stable/explanations/backends/wglmakie)):
a map, a time series, a density panel, a date slider and a column of controls.

The code is part of the package (`Climatology.OISSTExplorer`, experimental in 0.x; the figure and the Zarr reader and writer are package extensions that load with Makie and Zarr).

## Dashboard preview

![OISST Explorer dashboard](../examples/OISST_explorer_wgl.png)

This image is a static snapshot, generated during the documentation build: the Explorer is interactive only when run from Julia with WGLMakie, and the buttons, menus and map clicks do not work on this page.
The build makes it with the package function `Climatology.OISSTExplorer.define_explorer` (which calls `build_explorer`) and CairoMakie. It also writes
the text that the figure itself reports, [`OISST_explorer_wgl_stats.txt`](../examples/OISST_explorer_wgl_stats.txt): the number of days and their dates, and the contents of the *Details* and *Activity* groups.
If the build cannot make the figure, it stops with an error at that step.

What the snapshot contains depends on the data the documentation build has:

- The map shows the latest days of a short demo set (about 30 daily files, which the build downloads into a temporary folder and passes as `data_path`), so its dates are recent and the date slider covers only that span.
- The series panel shows a 10°×10° box mean from the precomputed climatology statistics, which do not reach the latest days. The cursor marks the map date, so it sits to the right of the plotted series.
- The 0.25° series up to the present needs a native Zarr store (the `zarr_path` argument, see below). The documentation build passes none, so the map comes from the demo NetCDF files, the series is the 10°×10° box mean, and the *Series* menu has no native option; *Activity* says "Native series unavailable: No native Zarr folder configured …".
- *Details* (the *Details* group of the control column, closed in the image) would list the temporary folder of the build, not a data folder of yours.

A local run with a data folder and a native store gives the full record and a series that reaches the latest day.

## Running it

```julia
using Climatology
using WGLMakie, NCDatasets      # WGLMakie: interactive; CairoMakie: static figure. Add `using Zarr` only for a native store.

stats = Climatology.downloads.OISST_stats_download()   # 10°×10° statistics and monthly climatology (downloaded once)
r = Climatology.OISSTExplorer.define_explorer(;
    data_path = "path/to/OISST",    # daily files YYYYMM/oisst-avhrr-v02r01.YYYYMMDD.nc and oisst_whole_file_list.csv
    stats_path = stats,
    output_dir = mktempdir(),       # exports go to <output_dir>/exports
    # zarr_path = "path/to/store",  # optional native Zarr store
)
r.figure
```

`define_explorer` takes these keyword arguments:

| Argument | Meaning |
|:--|:--|
| `data_path` | folder of daily OISST files (`YYYYMM/oisst-avhrr-v02r01.YYYYMMDD.nc`) and the file list `oisst_whole_file_list.csv`. **Read only**: the explorer never writes there. It is an error if the folder has no daily files. |
| `stats_path` | folder with the statistics `lowres_oisst_sst_10.0.csv` and `OISST_mean_monthly_1992_2011.nc`, as given by `Climatology.downloads.OISST_stats_download()`. Read only. |
| `output_dir` | the folder under which exports are written (`output_dir/exports`, see [Exports](@ref OISST-Explorer-exports) below). Nothing is created until you export. |
| `zarr_path` | optional folder of a prebuilt native Zarr store of the full record (`manifest.csv`, `sst_30x30x30.zarr`; [how to make one](@ref OISST-Explorer-zarr-store)). Read only. It gives the series of a single 0.25° cell and the polygon series. Without it, or if the folder cannot be opened, the series are 10° box means and the reason is in *Activity*. |

`define_explorer` does **not** read `ENV["OISST_PATH"]` or `ENV["OISST_ZARR_OUT"]`, and it downloads nothing: getting the daily files is up to you
(`SST_processing.download_files(path = ..., short_demo = true)` fetches about 30 recent days, as the documentation build does). The arguments
`short_demo` and `output_config` do not apply to `define_explorer`.
`explorer_stats(r)` returns the text of the *Details* and *Activity* groups, as the documentation build saves it.

The figure is a package extension, so it needs a Makie backend loaded first: `using WGLMakie` for the interactive figure (or `using CairoMakie` for a static one),
together with `using NCDatasets` to read the daily files. The native Zarr reader needs `using Zarr`; without it the explorer works with the 10°×10° box series.
Calling `build_explorer` without a backend gives an error that says so.

## The figure

- **Map.** The field of one day. The longitude axis is labelled −180° to 180° (45° steps) and the latitude axis every 10°.
  Ctrl/Cmd + wheel zooms and a right-click without moving resets the view. A plain click selects nothing.
- **Time series.** The full record at the selected place, with the running mean, the date range and the cursor of the selected day.
  The vertical slider at its right edge sets the day: the cursor follows while you drag, the map updates when you release.
  The title names the quantity and the source of the numbers, `(Zarr)` or `(box table)`, and a small text box under the *Cursor:* label says where: the cell, the polygon area or the box centre.
- **Density.** The distribution of the plotted series. In the *Anomaly + SST* mode there are two panels, each with its own scale.
- **Status line** under the figure: hints, progress and the latest message only. Where the data come from and what is plotted is in *Details*, and
  what happened is in *Activity*, both groups of the control column described [below](@ref OISST-Explorer-details).

### Quantities

Four names, never mixed:

| Name | Definition |
|:--|:--|
| Sea-surface temperature | the daily SST |
| OISST anomaly (provided) | the anomaly variable stored in the OISST file |
| Monthly-climatology anomaly | SST minus the 1992–2011 monthly climatology of that day (the map field computed here; the *Mon. anom.* contour follows it). The monthly values are taken at the middle of each month and interpolated linearly in time, so the map has no jump at the end of a month |
| Daily-climatology anomaly | SST minus the 1992–2011 calendar-day mean of the same cell or polygon (the series, its density and the marine extremes) |

### Marine extremes

*Marine extremes* (red in the series) are days at or above that calendar day's 90th percentile of 1992–2011. This is a pointwise rule,
not a duration-qualified heatwave event. With the classification *Smoothed series*, the running-mean anomaly is compared with the equally
smoothed day-of-year 90th percentile; with *Daily values* each day is classified on its own, also when the line is smoothed.
The app does not repeat this definition; this paragraph is where it is written.

### Controls

Eight groups in a column at the top right. Click a group name to open it; opening one closes the others. *Locations* is open at the start.

- **Data**: what is shown and where it is read from. *Field* (monthly-climatology anomaly, provided anomaly, SST), *Map* (the source of the map: *Zarr store* or *NetCDF files*), *Shows* (what the time series shows: SST, daily anomaly or both) and *Time series* (the source of the series: the native 0.25° cell or the 10° box mean).
- **Time**: the *Dates* range and the *Running mean* of the series, then the animation (*Play*, *Cycle*, *Speed*).
  *Play* shows the days one after another on the map, the contours and the date line of the series, from the day on the slider to the last day of the *Dates* range
  (from its first day when the slider is already at the end). It is one button: *Play*, then *Pause* (stops where it is), then *Resume* (goes on from there). With *Cycle* on (the default) the animation goes back to
  the first day at the end of the range and keeps playing until *Pause*; with it off it stops at the last day. *Speed* takes two numbers, **frames per second, days per frame**
  (`5`, `10, 7`; the second is optional; at most 30 frames per second; empty for `5, 1`), (Enter, or a click elsewhere, applies it); a small line under the box repeats the speed in use in words
  (`10 fps, 7 days per frame`), and a new speed applies while it plays. Each frame is read like a click on ▲, so a slow read slows the animation down instead of skipping
  days. With the *Zarr store* the last day is the last day the store covers (the newest days exist only as NetCDF files); the animation also stops when a frame cannot be
  shown (the Activity says why). The series, the polygon and everything else stay as they are. *How smooth it is* depends on how fast a map is read: the Zarr store is
  chunked for point series (30x30x30), so a full map costs about 0.15 s, and the animation then runs at 5 to 7 frames per second at best whatever the speed asked
  for. A layout made for maps (for instance 120x120x7, about 0.04 s per map) would be smoother; see `notes/performance_ZZarr_layouts.md`.
- **Display**: the *Colormap*, the *Central longitude* of the map and *Marks*.
- **Marks** switches the selected point, its 10° box and the polygon on the map on or off (also in the saved PNGs). While *Select point* or *Draw polygon* is active the polygon and the proposed point are shown anyway, so you never draw blind.
  The two contours and the polygon outline take their colours from the colormap (black, white, or a light colour, whichever has the best contrast with the colormap near the contour's level when the map shows the same field, else with the whole colormap); the *longitude* label under the map names the colours in use.
  The polygon is dashed, over a wider solid line of the opposite light or dark colour.
- **Locations**: three rows of buttons. *Select point* (click the map, then *Accept*), with the location box to their right: type `lon, lat` and press Enter, or click elsewhere. *Draw polygon*, *Close* and *Polygon series* below; *Undo* and *Clear* in the third row.
  A closed polygon shows the area-weighted mean of the plotted map field inside it. *Polygon series* reads the full record of the native cells inside it.
  Every text box of the column (*Central longitude*, *Speed*, *Dates*, the location and the two contour levels) works the same way: Enter or leaving the box applies the text, Escape puts the last valid text back, and a text that is not valid is refused (the Activity says why) and the box goes back to the last valid value.
- **Analysis**: marine extremes on or off, the classification, and fixed-value contour levels (°C) for the monthly-climatology anomaly and for SST.
- **Export**: see below.
- **Details** and **Activity**: scrolling text windows, see [below](@ref OISST-Explorer-details).

### Map sources and the start day

The map source is strict: with *Zarr store* the map and its contours come from the Zarr store only, with *NetCDF files* from the files only, and there is no silent
fallback from one to the other. *Zarr store* is the default when the store opened, and the app starts on the **last day of the Zarr store**, which can be earlier than
the newest file (the files are usually a few days ahead of the store). This has three consequences:

- Dragging the date slider past the end of the Zarr store does not leave the app in a confusing state: the map shows the last Zarr day, the *Cursor:* label says so,
  and the status line and *Activity* explain it ("Zarr store ends …; showing … instead of …. Choose NetCDF files for later dates."). Choose *NetCDF files* to see those days.
- *OISST anomaly (provided)* exists only in the NetCDF files. Under *Zarr store* it is refused with a message and the map stays as it was; choose *NetCDF files* or another field.
  *Monthly-climatology anomaly* works under Zarr (it is the Zarr SST minus the monthly climatology file). *Details* says which source the map on screen came from.
- The *Cursor:* label in the series plot says "(map shows <date>)" whenever the map on screen is of another day than the slider, and the contours always belong to the map shown.

Without a Zarr store the only source is the NetCDF files and the series is the 10°×10° box mean.
If the store is shorter than the files, *Activity* says at the start how many newer days exist only as NetCDF files.

### [Details and Activity](@id OISST-Explorer-details)

The last two groups of the control column are text windows of 18 lines. The ▲ ▼ buttons scroll them by half a window, and the hint next to them says how many lines are hidden above or below.
*Details* shows whole folder names, over as many lines as they need; *Activity* and the status line shorten a long folder name in the middle with `…`. Opening one closes the others, and the figure keeps its size.

- **Details**: the current settings and provenance, one fact per line: the data source mode, the data folder (listed as `OISST_PATH`, read only), the native Zarr store
  (its folder, read only, the days it covers, or why there is none), the time-series source and date range, the running mean, the selected date and field, the map source,
  the polygon, the output folder and why it was chosen, the file name of the last export, a short sentence on what the series panel draws, and the full provenance text.
- **Activity**: what happened in this session, newest first, as `HH:MM info|warn|refused message` (at most three lines per entry): exports (the file name only), a point selected (`Point selected: 154.875°W, 25.125°N`),
  a polygon closed, reopened or cleared, warnings, refusals (a day or field the Zarr store cannot serve, a polygon series across 0°E or beyond the edge of the map (20°E by default), a refused output folder)
  and changes of data or source. It does not record the pointer, the sliders or every date change. It keeps the last 50 entries in memory, all reachable by scrolling,
  and it is never written to the data snapshot.

Both are inside the control column, so *Save clean dashboard PNG* leaves them out, and they are closed in the preview image above.

### [Exports](@id OISST-Explorer-exports)

The *Export* group has six buttons: *Save dashboard as PNG* (the whole figure as displayed, controls included), *Save clean dashboard PNG*
(the same without the controls; the file name has `_clean`, so the two never overwrite each other), *Save map as PNG*,
*Save series as PNG*, *Save data snapshot (JLD2)* and *Save polygon as GeoJSON*. (*Save animation as MP4* is hidden for now: recording through the browser is too slow to be useful. It is described below, and the code is still there.) Everything is written to one output folder, shown in *Details*.
With `define_explorer` it is `joinpath(output_dir, "exports")`, and *Details* gives `define_explorer` as the reason it was chosen.

The folder is checked before anything is created. It is refused, with a message in the status line and an entry in *Activity*, if it is, lies inside, or contains
one of the data folders (links are resolved), and an export then writes nothing and creates nothing.
*Activity* records an export by its file name; *Details* has the folder.
*Save animation as MP4* records the map (axis, colorbar, title, selection marks and contours, as in *Save map as PNG*) for the days *Play* would show: from the first
to the last day of the *Dates* range (under the Zarr source, up to the last day of the store), every *days per frame* of *Speed*, at its *frames per second*.
The file name says which (`oisst_anim_<field>_<first>_to_<last>_<fps>fps[_<n>d].mp4`). The days are read one after another, as for *Play*, so a full year at one day per frame
takes a few minutes with the Zarr store chunked as it is now (see the note on smoothness above); a range of more than 3000 frames is refused with the number to cut. The slider is put back on its
day when the video is done. While it records, *Play* is refused, and *Save animation as MP4* is refused while *Play* runs. The encoder (H.264, no sound) is ffmpeg from the
`FFMPEG_jll` package that Makie already depends on, so nothing else needs to be installed.

*Save polygon as GeoJSON* writes the polygon drawn on the map as a GeoJSON file (`oisst_polygon_<n>pts_<lon range>E_<lat range>N.geojson`): one `FeatureCollection` with
one `Polygon` feature, longitude and latitude in degrees (WGS84), longitudes wrapped to -180...180, the ring closed and counter-clockwise (RFC 7946), coordinates to 4 decimals.
It needs the same polygon as the polygon mean (closed, 3 or more vertices, inside the map, not crossing itself); otherwise nothing is written and the status line and *Activity* say why.
The vertices are the ones you clicked, not the grid cells inside. There is no reader in the app yet: load the file in any GIS tool or with the `GeoJSON` package.

The snapshot is a plain JLD2 file (series, map, selection, polygon, display settings, and a `meta` section with `schema_version = 2`
and the provenance); read it with `JLD2.load(file, "meta")`. There is no reader function in the package.
Schema 2 changed the series time `series["tx"]` (decimal years) from `year + (dayofyear - 1) / 365.25` to `year + (dayofyear - 1) / daysinyear(year)`: a point moves by up to 0.75 day (earlier in leap years), and no data value changes. `meta["series_time"]` says which formula a file used; a schema-1 file keeps the old one.

## [Making a native Zarr store](@id OISST-Explorer-zarr-store)

The single-cell series and the polygon series read a native store: the whole daily record of `sst` as one chunked array, so that the series of one 0.25° cell is 547 chunk reads for the full
record (16,407 days in chunks of 30 days) instead of opening 16,407 files. The package can build it from the daily files you already have (`write_store`) and check it (`verify_store`). Both are
experimental, like the rest of `Climatology.OISSTExplorer`.

```julia
using Climatology, Zarr, NCDatasets          # Zarr writes the store, NCDatasets reads the daily files
Native = Climatology.OISSTExplorer.OISSTNative

r = Native.write_store(;
    data_path = "path/to/OISST",             # daily files YYYYMM/oisst-avhrr-v02r01.YYYYMMDD.nc, read only
    store_dir = "path/to/new/store",         # must not exist, or be empty
    # start = Date(1982, 1, 1), stop = nothing,   # the days to include (default: everything found from 1982)
)
r.ndays, r.first, r.last, r.gaps, r.preliminary   # what went in; r.bytes is the size on disk

Native.verify_store("path/to/new/store"; data_path = "path/to/OISST")   # compare with the files again, later, at any time
```

Then pass `zarr_path = "path/to/new/store"` to `define_explorer`.

**What it makes.** `store_dir/manifest.csv` and `store_dir/sst_30x30x30.zarr`. The array holds the raw packed `Int16` values of the files (not decoded temperatures),
in the order longitude, latitude, time, `(1440, 720, ntime)`, with chunks of 30 × 30 × 30 (Zarr format 2, blosc lz4). The fill code (−999) and the scale (0.01, offset 0) are
attributes of the array (`.zattrs`) and are applied by the reader. `manifest.csv` has one row per day (`time_index,date,filename,is_preliminary`) and **is the time axis**:
the reader never works out dates from the array length, so a missing day in the files is simply a missing row and nothing shifts. A test store written with Zarr 0.10.1 and with 0.11.2 (the two ends of the versions the package allows) was
byte-identical, file by file.

**Which days.** One file per date, from `start` to `stop`. A final file is used in preference to a `_preliminary` one of the same date, and a day that only has a preliminary
file is included and marked `true` in the manifest. A store is a snapshot: the values of a day taken from a preliminary file stay as they were when the store was written, even after
NOAA replaces the file. The package does not append days to a store yet; to bring one up to date, write a new store in a new folder.

**Safety.** The data folder is only read. `store_dir` is refused if it has anything in it, and if it is the data folder or lies inside it (links are followed). Nothing is deleted or
overwritten, ever. Each file is checked before it is used (`Int16`, the grid size, the fill code, scale and offset), and the first one is checked before anything is created.
The array is written to `sst_30x30x30.zarr.partial` in blocks of 30 days, and only after the last day are `_SUCCESS` written, the folder renamed, and the manifest written, in that order.
A run that fails half-way therefore leaves a folder that `open_store` does not accept (it has no manifest and no finished store), so `define_explorer` goes on without a native series, and the next call refuses to use that folder
again, with a message that says so: delete it yourself, or choose a new folder.

**The check.** By default `write_store` finishes by calling `verify_store`, which compares 20 evenly spaced days (always including the first and the last) with the source files, cell by cell.
If that fails, `_SUCCESS` is renamed `_FAILED_CHECK` so that the store is refused, nothing is deleted, and the error lists the problems. `verify_store` can be run alone, later, on any store:
it returns `(ok, problems, ndays, compared, structure_only)` and writes nothing. Without `data_path` it checks only the structure (the marker, the manifest, the chunks, and that each row's
file name has the same date and preliminary flag); `structure_only = true` then means no value was compared, so `ok` says less. A sample can miss a change in a day it did not read: `all_days = true`
compares every day and reads every file.

**Size and time.** The full record 1982 to 2 December 2026 (16,407 days) is 11.5 GiB on disk. Building it reads every file once; the time is not given here because it depends on the disk.

### Why chunks of 30 × 30 × 30

The layout was chosen by timing four layouts on a pilot store of 696 days (1 January 2025 on, one 0.25° cell at 205.125°E, 25.125°N, a full-globe map of 14 December 2025 and a 50 × 50 cell patch),
and then two of them (30 × 30 × 30 and 60 × 30 × 15) on the full record. All the values read were equal to the source NetCDF values. These are runs on one computer, not a promise:

| 696 days, chunks (lon, lat, time) | one cell, all days | full map | 50 × 50 patch | 50 × 50, all days | size |
|:--|--:|--:|--:|--:|--:|
| 1440 × 720 × 1 (one chunk per day) | 0.95 s | 0.0014 s | 0.0013 s | 0.96 s | 0.503 GiB |
| 120 × 120 × 7 | 0.014 s | 0.036 s | 0.0006 s | 0.17 s | 0.499 GiB |
| **30 × 30 × 30** | **0.0016 s** | 0.15 s | 0.0006 s | 0.039 s | 0.494 GiB |
| 30 × 30 × 696 (the whole record in one chunk in time) | 0.0007 s | 0.91 s | 0.0067 s | 0.010 s | 0.476 GiB |

The point series is the median of three reads after a warm-up; the full map and the patch are one read each, without a warm-up, so they include some first-use cost.

| Full record, 16,407 days | one cell, all days | full map | 50 × 50 patch | size |
|:--|--:|--:|--:|--:|
| 30 × 30 × 30 | 0.041 s | 0.081 s | 0.0006 s | 11.5 GiB |
| 60 × 30 × 15 | 0.081 s | 0.041 s | 0.0004 s | 11.7 GiB |

Here every value is the median of three reads after a warm-up. A layout with one chunk per day makes maps instant but a time series slow (every day must be opened); a layout that is long in time does
the opposite. 30 × 30 × 30 keeps both in the range of a tenth of a second, which is what an interactive figure needs: a series when you click a cell, a map when you move the date slider.
The reader only knows this layout (`sst_30x30x30.zarr`); the other layouts are not supported by `write_store`.

## Limits

- The *Central longitude* box in the Display group changes it while the figure is open: type a longitude in degrees east (`-160`, `20`, `180`, or `160W`, `20°E`) and press Enter (or click elsewhere), as for *Dates* and *Location*;
  an empty box is the default, a text that is not one longitude is refused and the box goes back to the value in use (the Activity says why). The box always shows the longitude in `(-180, 180]` (`200` becomes `-160`).
  The map, the contour overlays, the marker and the proposed point move in place and nothing is read again; the view is reset to the whole map. A polygon moves with the map, unless the new edge of the map would cut it: then it is cleared and the
  Activity says so (a polygon series already on screen is not affected).
- The map shows 360° of longitude centred on `centre` (the keyword of `define_explorer` and `build_explorer`, in °E). The default, `-160`, shows -340° to 20°E, so the Pacific,
  the Indian Ocean and the Atlantic are in one piece and the edge of the map is the meridian 20°E, through Africa. `centre = 20` puts the edge at 160°W, in the Pacific; `centre = 180`
  shows 0° to 360° with the edge on Greenwich. Clicks, polygon vertices, the Location box and the labels are all in this frame (labels are wrapped to -180°…180°); the data and the file names keep 0°…360°E.
- A polygon cannot cross the edge of the map (it is the edge of the drawing area), whatever the centre. The polygon series is also refused for a polygon that crosses 0°E, because the data
  order breaks there (the polygon mean on the map works across 0°E); with `centre = 180` the edge is Greenwich and no polygon is split.
- The polygon series and the single-cell series need a native Zarr store: see [Making a native Zarr store](@ref OISST-Explorer-zarr-store). A store is not updated in place: to add days, write a new one.
- The static docs page is a snapshot (see above).
- The *Activity* log is in the order things were written: when a source switch causes a clamp or a warning, the line *Map: …* appears below (older than) that warning, although it caused it.
- After a failed read (a day or field the data cannot serve), asking for the same day again does not retry: move to another day, or change the field or the map source, and then come back.

## Tests

The synthetic tests of the app run with `TEST_GROUP=Explorer SKIP_DOWNLOADS=true` through `Pkg.test()`, or with
`test/explorer/run_tests.jl`; they need neither data nor network. The tests of `write_store` and `verify_store` (tier `native`, which needs Zarr and NCDatasets)
build stores from small synthetic NetCDF files and write only into temporary folders.
