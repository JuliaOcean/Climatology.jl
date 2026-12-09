# OISST Explorer

An interactive explorer for NOAA's daily OISST v2.1 sea surface temperature (1/4°, 1982 to now), built by the package function
`Climatology.OISSTExplorer.define_explorer`. It returns a [Makie](https://docs.makie.org) figure
(interactive with [WGLMakie](https://docs.makie.org/stable/explanations/backends/wglmakie)):
a map, a time series, a density panel, a date slider and a column of controls.

The code is part of the package (`Climatology.OISSTExplorer`, experimental in 0.x; the figure and the Zarr reader are package extensions that load with Makie and Zarr).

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
| `zarr_path` | optional folder of a prebuilt native Zarr store of the full record (`manifest.csv`, `sst_30x30x30.zarr`). Read only. It gives the series of a single 0.25° cell and the polygon series. Without it, or if the folder cannot be opened, the series are 10° box means and the reason is in *Activity*. |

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
| Monthly-climatology anomaly | SST minus the 1992–2011 monthly climatology (the map field computed here; the *Mon. anom.* contour follows it) |
| Daily-climatology anomaly | SST minus the 1992–2011 calendar-day mean of the same cell or polygon (the series, its density and the marine extremes) |

### Marine extremes

*Marine extremes* (red in the series) are days at or above that calendar day's 90th percentile of 1992–2011. This is a pointwise rule,
not a duration-qualified heatwave event. With the classification *Smoothed series*, the running-mean anomaly is compared with the equally
smoothed day-of-year 90th percentile; with *Daily values* each day is classified on its own, also when the line is smoothed.
The app does not repeat this definition; this paragraph is where it is written.

### Controls

Seven groups in a column at the top right. Click a group name to open it; opening one closes the others. *Selection* is open at the start.

- **Map**: the field, its source (*Zarr store* or *NetCDF files*) and the colormap.
- **Series**: what to show (SST, daily anomaly or both), the running mean, the *Dates* range and the series source.
- **Selection**: *Select point* (click the map, then *Accept*, or type `lon, lat` and press *Go*); *Draw polygon*, *Close*, *Undo*, *Clear*.
  A closed polygon shows the area-weighted mean of the plotted map field inside it. *Polygon series* reads the full record of the native cells inside it.
- **Analysis / overlays**: marine extremes on or off, the classification, and fixed-value contour levels (°C) for the monthly-climatology anomaly and for SST.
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
Long folder names are shortened in the middle with `…`. Opening one closes the others, and the figure keeps its size.

- **Details**: the current settings and provenance, one fact per line: the data source mode, the data folder (listed as `OISST_PATH`, read only), the native Zarr store
  (its folder, read only, the days it covers, or why there is none), the time-series source and date range, the running mean, the selected date and field, the map source,
  the polygon, the output folder and why it was chosen, the file name of the last export, a short sentence on what the series panel draws, and the full provenance text.
- **Activity**: what happened in this session, newest first, as `HH:MM info|warn|refused message` (at most three lines per entry): exports (the file name only), a point selected (`Point selected: 154.875°W, 25.125°N`),
  a polygon closed, reopened or cleared, warnings, refusals (a day or field the Zarr store cannot serve, a polygon series across 0°E or beyond the 160°W edge, a refused output folder)
  and changes of data or source. It does not record the pointer, the sliders or every date change. It keeps the last 50 entries in memory, all reachable by scrolling,
  and it is never written to the data snapshot.

Both are inside the control column, so *Save clean dashboard PNG* leaves them out, and they are closed in the preview image above.

### [Exports](@id OISST-Explorer-exports)

The *Export* group has five buttons: *Save dashboard as PNG* (the whole figure as displayed, controls included), *Save clean dashboard PNG*
(the same without the controls; the file name has `_clean`, so the two never overwrite each other), *Save map as PNG*,
*Save series as PNG* and *Save data snapshot (JLD2)*. Everything is written to one output folder, shown in *Details*.
With `define_explorer` it is `joinpath(output_dir, "exports")`, and *Details* gives `define_explorer` as the reason it was chosen.

The folder is checked before anything is created. It is refused, with a message in the status line and an entry in *Activity*, if it is, lies inside, or contains
one of the data folders (links are resolved), and an export then writes nothing and creates nothing.
*Activity* records an export by its file name; *Details* has the folder.
The snapshot is a plain JLD2 file (series, map, selection, polygon, display settings, and a `meta` section with `schema_version = 1`
and the provenance); read it with `JLD2.load(file, "meta")`. There is no reader function in the package.

## Limits

- The polygon series is refused for a polygon that crosses 0°E, and for one that crosses the edge of the map at 160°W (such a polygon also has no map mean).
  The map mean works across 0°E.
- The polygon series and the single-cell series need a prebuilt native Zarr store. How to build it is not covered here.
- The static docs page is a snapshot (see above).
- The *Activity* log is in the order things were written: when a source switch causes a clamp or a warning, the line *Map source: …* appears below (older than) that warning, although it caused it.
- After a failed read (a day or field the data cannot serve), asking for the same day again does not retry: move to another day, or change the field or the map source, and then come back.

## Tests

The synthetic tests of the app run with `TEST_GROUP=Explorer SKIP_DOWNLOADS=true` through `Pkg.test()`, or with
`test/explorer/run_tests.jl`; they need neither data nor network.
