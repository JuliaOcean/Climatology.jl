# ECCO Explorer

An interactive explorer for the **climatology of an ECCO or OCCA standard analysis** (a folder such as `ECCO4R4-stdiags` or `OCCA2HR1-stdiags`), built by the package functions
`Climatology.ECCOExplorer.define_ecco_explorer` and `build_ecco_explorer`. It returns a [Makie](https://docs.makie.org) figure
(interactive with [WGLMakie](https://docs.makie.org/stable/explanations/backends/wglmakie)): a map of one product, the seasonal cycle at the ocean cell nearest to a point,
and a column of controls.

It shows a **seasonal cycle, not a time series**: the 12 values are the calendar months of the stored climatology. There is no date slider, running mean or animation.
The code is part of the package (`Climatology.ECCOExplorer`, experimental in 0.x; the figure is a package extension that loads with Makie).

## Dashboard preview

![ECCO Explorer dashboard](../examples/ECCO_explorer_cairo.png)

This image is a static snapshot, generated during the documentation build from the OCCA2HR1 standard analysis with CairoMakie: the Explorer is interactive only when run from Julia with WGLMakie,
and the buttons, menus and map clicks do not work on this page. The text that the figure itself reports (the *Details* group and the *Activity* log) is in
[`ECCO_explorer_cairo_stats.txt`](../examples/ECCO_explorer_cairo_stats.txt). The control groups *Export*, *Details* and *Activity* are closed in the image.
If the build cannot make the figure, it stops with an error at that step.

## Running it

```julia
using Climatology
using WGLMakie                  # interactive; `using CairoMakie` makes a static figure

folder = Climatology.ECCOdiags_add("release4")   # ECCO4R4 standard analysis: downloaded once, by you; the explorer never downloads
r = Climatology.ECCOExplorer.define_ecco_explorer(;
    folder = folder,
    # output_dir = "path/to/exports",   # optional, see Exports below
)
r.fig
```

`define_ecco_explorer(; folder, kw...)` reads an **existing** folder (a missing one is an error) and passes the keywords `kw` to `build_ecco_explorer`:

| Argument | Meaning |
|:--|:--|
| `product` | the product to start on (default `THETA_k01` if the folder has it, else the first one) |
| `statistic` | `"mean"`, `"std"` or `"mon"` (one month of the climatology); the start value of the menu |
| `month` | the month used by `"mon"` (1 to 12) |
| `lon`, `lat` | the point the seasonal cycle starts at (the nearest ocean cell is used) |
| `centre` | the longitude at the middle of the map, in °E (default `-160`, which puts the edge of the map at 20°E) |
| `output_dir` | the folder the exports are written to, see below |
| `protected` | more folders the exports must stay away from (the standard-analysis folder is always protected) |

The explorer **downloads nothing and writes nothing until you export**. Two things it needs must already be on disk, because `ECCO_procs.parameters` (which it calls with `path = folder`)
loads them and fetches them if they are missing: the LLC90 grid and the half-degree interpolation file. If you have used the ECCO notebooks of this package, they are there.
`build_ecco_explorer(; adapter = ECCOAdapter.ECCOAdapterData(folder), ...)` is the same call in two steps; the adapter is where a solution name or another time axis can be declared.
The figure is a package extension, so it needs a Makie backend loaded first; without one `build_ecco_explorer` is a stub and calling it is an error.

## The figure

- **Map.** One product, as the climatological `mean`, the `std`, or the value of one month (*Statistic*, then *Month*). The longitude axis is labelled −180° to 180°; the start centre is −160°
  and the *Central longitude* box moves it in place. A cross marks the request and a ring the ocean cell used.
- **Seasonal cycle.** The 12 monthly values at that cell, with the stored mean as a dashed line (and the marked month under *one month*). Over land the panel says so.
- **Status line** under the figure: the last message only. Where the data come from is in *Details*, and what happened is in *Activity*.

### Controls

A column at the top right. *Data*: the solution (read only), *Product*, *Statistic* and *Month*. *Display*: the *Colormap* and the *Central longitude*. *Locations*: *Select point* (click the map, then *Accept*), and
a box where you type `lon, lat` and press Enter (or click elsewhere; Escape or a bad text puts the last valid value back, and the Activity says why). A plain click on the map selects nothing.
Below them are three groups, closed at the start and opened one at a time by a click on their name: *Export*, *Details* and *Activity*.

### What the numbers mean

The files hold the climatological `mean`, `std` and `mon` (12 months) and **no time label**. The explorer therefore declares the 12 slots as calendar months (record 1 is January), and says so
in *Details* (`provenance: assumed`). The period shown as the climatology (for example 1992-2017 for ECCO4R4) is taken from the solution name, because the files do not store it;
a folder with another name has no period. The stored mean and std are over **all records of the solution**, not over the 12 values of the cycle. When the record is not made of whole years
(OCCA2HR1 has 531 monthly records, 44 years and 3 months), the first months have one record more than the others, and *Details* says so: the stored mean is then a weighted average of the 12 values.
Details reads the record count from one small file of the folder (`THETA_glo3d/glo3d.jld2`).

### Details and Activity

*Details* lists the facts, one per line: the solution and the folder (read only), the product, the statistic, the grid, the request and the ocean cell, the record count, the time axis and where its facts come from,
the map centre, the output folder and why it was chosen, and the last export (file name only). *Activity* is what happened in this session, newest first: points selected, land, refusals, warnings, exports.
Both are scrolling windows; they are inside the control column, so *Save clean dashboard PNG* leaves them out.

### Exports

The *Export* group has five buttons: *Save dashboard as PNG* (the whole figure as displayed), *Save clean dashboard PNG* (the same without the controls and the status line; the file name has `_clean`),
*Save map as PNG*, *Save seasonal cycle as PNG* and *Save data snapshot (JLD2)*. There is no GeoJSON or animation. One export runs at a time.
The files are written to one folder: the `output_dir` argument, else `ENV["ECCO_EXPLORER_OUTPUT"]`, else `~/ECCO_explorer_output`. Nothing is created until you export.
The folder is checked first and refused, with a message and an entry in *Activity*, if it is, lies inside, or contains the standard-analysis folder (or a folder of `protected`); an export then writes nothing.
A file name that is a link or a folder is not overwritten. File names start with `ecco_`, for example `ecco_map_ECCO4R4_THETA_k01_mean.png`, `ecco_seasonal_ECCO4R4_THETA_k01_30W_45N.png`
and `ecco_data_ECCO4R4_THETA_k01_mean_30W_45N.jld2`.

The snapshot is a plain JLD2 file with the sections `map`, `selection`, `display`, `meta` and, over an ocean cell, `cycle` (slot, values, mean, std, the std note, the slot names, the cell and the reference years).
Its `meta` has `schema_version = 2` and `dataset = "ecco_standard_analysis"`, names the data folder by its **name only** (no path of your machine), and lists the sections in `contents`.
Read it with `JLD2.load(file, "meta")`. There is no reader function in the package.

## Limits

- The explorer shows the stored climatology only: no series over the years, no anomaly computed on the fly, no other views and no mean over a polygon (the polygon buttons exist but are hidden).
- The reference years of a solution are an assumption (see above); a mean computed from a series would be trimmed to whole years, and nothing here computes one yet.
- The static docs page is a snapshot of OCCA2HR1 (see above).
- Tests use a synthetic folder and a fake loader, and drive the figure through its own mouse events; only a real run in a browser shows clicks and pixel widths.

## Tests

`test/explorer/run_tests.jl ecco` runs the tier (the adapter, the exports and the figure with CairoMakie); it needs neither data nor network.
With `ENV["ECCO_STDIAGS_PATH"]` set to a standard-analysis folder, the adapter tests also read that folder (read only).
