# Entry points of the OISST Explorer. Experimental (0.x): names and signatures may change in a minor version.
#   define_explorer, explorer_stats  the figure from OISST files on disk (and an optional Zarr store): plain code, needs nothing at load time;
#                                    calling it needs the extensions' packages loaded by the caller (a Makie backend, NCDatasets, and Zarr for a store)
#   build_explorer, open_store        stubs: the package itself has no Makie and no Zarr; their methods live in ClimatologyOISSTExplorerExt and ClimatologyZarrExt,
#                                    and the error hint at the end of this file says what to load when a method is missing
using Dates
import ..Climatology: SST_FILES, SST_coarse_grain, JLD2

"""
    build_explorer(; days, adapter, native, source, input_path, output_request, protected_dirs, jld2, version = "", env = ENV, centre = -160.0)
        -> (; fig, ax_map, map_obs, save_clean, export_png, ax_pdf, handles)

The interactive OISST Explorer figure as a function. Needs Makie: load a backend (`using WGLMakie` or `using CairoMakie`) first. Nothing is
displayed, read or written until a control is used.

- `days`: `(dates, files, ...)` of the daily files (`SST_FILES.local_days`). Not read by the figure any more: the days on the slider are the time axis of the adapter data (`time_axis(adapter.data)`, built from the same `days`), so pass the same `days` to both.
- `adapter`: `(mod, data)`, the OISST adapter module and its data (`OISSTAdapter`); all data access goes through it.
- `native`: `(store, error, ...)` the description of the Zarr store; `source`: `(mode, zarr_dir, ...)` from `OISSTSource`; `input_path`: the daily-files folder.
- `output_request`: `(dir, chosen_by)` and `protected_dirs`: the output folder and the data folders it must stay away from (`validate_output_dir`).
- `jld2`: the JLD2 module (`write_snapshot`); `version`: text for the provenance; `env`: where `OISST_PATH` is read for Details.
- `centre`: the longitude (degE) at the middle of the map, which shows `centre - 180 ... centre + 180`. The default `-160` shows -340...20 degE, so the
  Pacific, the Indian Ocean and the Atlantic are not cut (the edge is the meridian 20°E, through Africa); `20` shows -160...200 (the edge in the Pacific),
  `180` shows 0...360 (the edge on Greenwich). Everything drawn, clicked or typed on the map is in this frame; the data and the file names keep 0...360 °E.

`export_png` is the export interface (`run`, names, `snapshot`, `buttons`, `status`, `activity`, `log`). `handles` is the NamedTuple of the observables, widgets
and functions that tests drive and read; the figure itself does not need it.
"""
function build_explorer end

"""
    define_explorer(; data_path, stats_path, output_dir, zarr_path = nothing, centre = -160.0) -> NamedTuple

The OISST Explorer figure from data on disk: it resolves the source, reads the file list and the 10x10 degree averages, opens the
native store (if any), builds the adapter, then calls `build_explorer`. Used by the documentation build. Nothing is downloaded or written: `data_path` and `stats_path` are only read, and `output_dir` is only the folder the
figure would use for its exports (none is made).

- `data_path`: folder of daily files (`YYYYMM/oisst-avhrr-v02r01.YYYYMMDD.nc`) and the file list `oisst_whole_file_list.csv`.
- `stats_path`: folder with `lowres_oisst_sst_10.0.csv` and `OISST_mean_monthly_1992_2011.nc` (`Climatology.downloads.OISST_stats_download()`).
- `zarr_path`: folder of a native Zarr store (`manifest.csv`, `sst_30x30x30.zarr`), or `nothing`. It needs `Zarr` loaded by the caller; if the store
  cannot be opened the figure is still built without it, and the reason is in `native.error` and in the *Activity* text. Without a store the
  map comes from the files and the series is the 10x10 degree box mean.

- `centre`: the longitude at the middle of the map, as for `build_explorer`.

The caller loads what the extensions need: a Makie backend (`WGLMakie` or `CairoMakie`), `NCDatasets` and, for a store, `Zarr`.
Returns `(figure, days, source, native, n_cells, app_handles)`; `explorer_stats` turns it into text.
"""
function define_explorer(; data_path, stats_path, output_dir, zarr_path = nothing, centre = ExplorerCore.FRAME_CENTRE)
    OISSTSource.has_daily_files(data_path) || error("No daily OISST files under $data_path/YYYYMM/")
    file_climatology = joinpath(stats_path, "OISST_mean_monthly_1992_2011.nc")
    isfile(file_climatology) || error("Climatology file not found: $file_climatology")

    source = OISSTSource.resolve_source(; data_path = data_path, zarr_path = zarr_path, short_demo = true, env = Dict{String,String}())
    source.mode === :none && error(source.message)

    days = SST_FILES.local_days(source.input_path)
    isempty(days.dates) && error("No oisst-avhrr-v02r01.YYYYMMDD.nc files under $(source.input_path)/YYYYMM/")
    list = SST_FILES.read_files_list(path = source.input_path)   # read only (file_lists would rewrite the CSVs)
    (df, gdf, kdf) = SST_coarse_grain.lowres_read(fil = "lowres_oisst_sst_10.0.csv", path = stats_path)

    # Native store (optional). `open_store` is the method added by ClimatologyZarrExt, so it is called through `invokelatest`,
    # and a failure (Zarr not loaded, folder not a store) only turns the native option off.
    native = let m = OISSTNative, store = nothing, dir = "", errs = String[]
        isempty(source.message) || push!(errs, source.message)
        if source.zarr_dir !== nothing
            try
                store = Base.invokelatest(m.open_store, source.zarr_dir); dir = source.zarr_dir
            catch e
                push!(errs, first(sprint(showerror, e), 200))
            end
        end
        # `SST_timeseries.calc` lines a series up with the file list by position: native cells are used only if the manifest dates
        # and the file-list dates are the same day by day.
        aligned = store !== nothing && size(list, 1) >= length(store.dates) &&
            all(Date(list.year[t], list.month[t], list.day[t]) == store.dates[t] for t in eachindex(store.dates))
        store !== nothing && !aligned && push!(errs, "manifest dates differ from the file list: native anomaly and marine extremes disabled")
        (mod = m, store = store, dir = dir, aligned = aligned, error = join(errs, "; "))
    end
    adapter = (mod = OISSTAdapter, data = OISSTAdapter.OISSTAdapterData(; days = days, native = native,
        file_climatology = file_climatology, list = list, gdf = gdf))

    app = build_explorer(; days = days, adapter = adapter, native = native, source = source, input_path = source.input_path,
        output_request = (dir = joinpath(output_dir, "exports"), chosen_by = "define_explorer"),
        protected_dirs = String[d for d in (source.input_path, stats_path, source.zarr_dir) if d !== nothing],
        jld2 = JLD2, version = string(pkgversion(parentmodule(@__MODULE__))), env = Dict("OISST_PATH" => data_path), centre = centre)
    return (figure = app.fig, days = days, source = source, native = native, n_cells = length(kdf), app_handles = app.handles)
end

"""
    explorer_stats(r) -> String

The text the figure itself reports (the *Details* and *Activity* groups of the control column, as plain lines) for the result `r` of
`define_explorer`: the number of days and their dates, the number of 10x10 degree cells, *Details* and *Activity*. The documentation build
prints it and saves it next to the figure, so every build shows what the figure was made from.
"""
function explorer_stats(r)
    h = r.app_handles
    d = r.days
    return join([
        "OISST Explorer",
        "days: $(length(d.dates)), from $(first(d.dates)) to $(last(d.dates))",
        "10x10 degree box cells in the averages table: $(r.n_cells)",
        "",
        "--- Details ---",
        h.details_text[],
        "",
        "--- Activity (newest first) ---",
        join(h.activity_lines_obs[], "\n"),
        "",
    ], "\n")
end

# Without a method (Makie or Zarr not loaded), say what to do instead of only "no method matching".
function _register_hints()
    if isdefined(Base.Experimental, :register_error_hint)
        Base.Experimental.register_error_hint(MethodError) do io, exc, argtypes, kwargs
            if exc.f === build_explorer
                print(io, "\n`build_explorer` needs Makie: load a backend first (`using WGLMakie` or `using CairoMakie`).")
            elseif exc.f === OISSTNative.open_store
                print(io, "\n`open_store` needs Zarr: load it first (`using Zarr`).")
            elseif exc.f === OISSTNative.write_store || exc.f === OISSTNative.verify_store
                print(io, "\n`$(nameof(exc.f))` needs Zarr: load it first (`using Zarr`); reading the daily files also needs NCDatasets (`using NCDatasets`).")
            end
        end
    end
    return nothing
end
