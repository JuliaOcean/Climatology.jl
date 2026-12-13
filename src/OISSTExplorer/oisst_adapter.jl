# OISST dataset adapter for the interactive explorer: the OISST-specific data access, with no Makie, no
# Observables and no status text side effects. `define_explorer` builds one adapter from the days, the statistics and the
# optional store, and the figure calls these functions; the generic layers (explorer_core.jl, explorer_makie.jl) never see it.
#   * map_sources: which map sources exist (Zarr store opened or not)
#   * map_check, map_field: the map of one day (field, colour range, colormap, title) from Zarr or the daily NetCDF files. The source is
#     strict: Zarr means the Zarr store only and NetCDF the daily files only, there is no silent fallback from one to the other.
#     `map_check` says, without reading, whether a source can serve a request; `map_field` throws for a request it cannot serve.
#   * zarr_coverage, newer_file_days, start_index: what the Zarr store covers, how many file days lie after it, and the day the app starts on
#   * zarr_clamp: under Zarr, a day after the end of the store is not refused: the app moves the slider to the last Zarr day instead
#   * point_series_sources, point_series: the daily series at a location (native 0.25 degree cell from Zarr, or the
#     10 degree box mean), with the climatology, anomaly and 90th percentile; plain data and strings, no side effects
#   * region_series_check, region_series: the full-record series of a fixed mask of native cells (a user polygon):
#     area-weighted mean SST, and the anomaly only when the number of valid cells never changes; same result shape
#   * snapshot_meta: the OISST description stored in a data snapshot (dataset, grid, reference period, sources, record span)
# Read only: nothing is downloaded or written.
module OISSTAdapter

using Dates
import ...Climatology.TimeAxes: TimeAxis, Gregorian, decimal_year
import ...Climatology: SST_FILES, SST_coarse_grain, SST_timeseries   # three dots: OISSTAdapter -> OISSTExplorer -> Climatology (the package being loaded)

export OISSTAdapterData, time_axis, map_sources, map_check, map_field, zarr_clamp, zarr_coverage, newer_file_days, start_index, clim_month, clim_weights, clim_field, point_series_sources, point_series,
       region_series_check, region_series, REGION_MAX_CELLS, snapshot_meta

"""
    OISSTAdapterData(; days, native, file_climatology, list = nothing, gdf = nothing, calc, box_series, map_data, step = Day(1))

`days` is the result of `SST_FILES.local_days` (fields `dates` and `files`), `native` is the description
of the Zarr store (`mod`, `store`, `aligned`; `store === nothing` when it could not be opened) and `file_climatology`
the monthly 1992-2011 climatology file. `native.mod` is loaded at run time, so its functions are called through
`Base.invokelatest`. `list` is the file list (`SST_FILES.read_files_list`) and `gdf` the 10 degree coarse-grained
table, both only needed by `point_series`.

The three keyword functions are the Climatology.jl entry points the adapter calls, named so that tests can pass
fakes in (nothing in Climatology is ever redefined): `calc(series_or_key, list; gdf)` (climatology, anomaly, 90th
percentile), `box_series(lon, lat, gdf)` and `map_data(; variable, file, file_climatology)`.

The time axis of the files is built once, here, from `days.dates` (see [`time_axis`](@ref)): a `TimeAxes.TimeAxis` with the declared step `step` (`Day(1)`: OISST is daily; the keyword is there so that a test, or a later dataset, can declare another), so that
days missing from the record are gaps and not an error. The dates must be sorted and unique, as `SST_FILES.local_days` gives them; an `ArgumentError` says so otherwise.
The `preliminary` flags stay in `days`.
"""
struct OISSTAdapterData{D,N}
    days::D
    axis::TimeAxis                       # `Date` stamps for OISST; the type is not narrowed so that a test can build the figure over an hourly (`DateTime`) axis and read its words
    native::N
    file_climatology::String
    clim::Dict{Int,Matrix{Float32}}      # month => climatology, read once per month
    list::Any
    gdf::Any
    calc::Any
    box_series::Any
    map_data::Any
end
OISSTAdapterData(; days, native, file_climatology, list = nothing, gdf = nothing,
                 calc = SST_timeseries.calc, box_series = SST_coarse_grain.point_series, map_data = SST_FILES.map_data, step = Day(1)) =
    OISSTAdapterData(days, files_axis(days.dates, step), native, String(file_climatology), Dict{Int,Matrix{Float32}}(), list, gdf, calc, box_series, map_data)

# The dates come from the file names (`oisst-avhrr-v02r01.YYYYMMDD.nc`), parsed by `SST_FILES.local_days`: not decoded from a time variable (so not `:decoded`) and
# not assumed. `:raw_plus_descriptor` is the closest of the three values: the raw text of the name plus a descriptor (the pattern). The source text says so.
files_axis(dates, step) = TimeAxis(dates; step = step, provenance = :raw_plus_descriptor,
                             source = "dates parsed from the file names oisst-avhrr-v02r01.YYYYMMDD.nc (SST_FILES.local_days)")

"""
    time_axis(a::OISSTAdapterData) -> TimeAxes.TimeAxis

The time axis of the OISST files (the days the slider runs over), built once when `a` was made: the stamps are the sorted `days.dates`, the step is the declared
`Day(1)`, and days missing from the record are `gaps(axis)`. This is not the Zarr axis (`a.native.store.dates`), which is kept apart.
"""
time_axis(a::OISSTAdapterData) = a.axis

# Zarr first (and the start-up default) when the store opened, else the NetCDF files only.
map_sources(a::OISSTAdapterData) = a.native.store === nothing ? [:files] : [:zarr, :files]

"""
    zarr_coverage(a) -> Union{Nothing,Tuple{Date,Date}}

The first and last date of the Zarr time axis (the manifest dates), or `nothing` without an open store.
"""
function zarr_coverage(a::OISSTAdapterData)
    st = a.native.store
    (st === nothing || isempty(st.dates)) && return nothing
    return (first(st.dates), last(st.dates))
end

"""
    newer_file_days(a) -> Int

How many daily files lie after the last day of the Zarr store: days that only a NetCDF map can show. 0 without a store.
"""
function newer_file_days(a::OISSTAdapterData)
    cov = zarr_coverage(a)
    cov === nothing && return 0
    return count(>(cov[2]), a.days.dates)
end

"""
    start_index(a) -> Int

The index in `a.days.dates` of the day the app starts on: the last date of the Zarr store when one is open (at least 1, even if
the store ends before every file), else the newest file day.
"""
function start_index(a::OISSTAdapterData)
    cov = zarr_coverage(a)
    cov === nothing && return length(a.days.dates)
    return max(1, searchsortedlast(a.days.dates, cov[2]))
end

# Monthly climatology (lon, lat) of month `m`, NaN where missing.
function clim_month(a::OISSTAdapterData, m::Integer)
    get!(a.clim, m) do
        ds = SST_FILES.read_Dataset(a.file_climatology)
        try
            x = ds["sst"][:, :, m]
            [ismissing(v) ? NaN32 : Float32(v) for v in x]
        finally
            close(ds)
        end
    end
end

"""
    clim_weights(date) -> (m1, m2, w)

The monthly climatology is a value per month, taken as the value at the middle of the month. On `date` the climatology is
`(1 - w) * clim[m1] + w * clim[m2]`, with `m1` and `m2` the two months whose middles surround the date (December and January wrap),
`w` in `[0, 1)`. Day `d` of a month of `n` days is at `(d - 0.5) / n` of the month, its middle at 0.5. So the climatology changes a little
every day and has no step at the end of a month (a step there would show as a jump in the anomaly map, its contours and the polygon mean).
"""
function clim_weights(date::Date)
    m, n = month(date), daysinmonth(date)
    pos = (day(date) - 0.5) / n
    return pos >= 0.5 ? (m, mod1(m + 1, 12), pos - 0.5) : (mod1(m - 1, 12), m, pos + 0.5)
end

"""
    clim_field(a, date) -> Matrix{Float32}

The monthly climatology (lon, lat) on `date`, interpolated linearly in time between the middles of the months (`clim_weights`). NaN
where either month is missing. Each month is read once (`clim_month`).
"""
function clim_field(a::OISSTAdapterData, date::Date)
    m1, m2, w = clim_weights(date)
    f1 = clim_month(a, m1)
    w == 0 && return copy(f1)
    f2 = clim_month(a, m2)
    wf = Float32(w)
    return @. (1f0 - wf) * f1 + wf * f2
end

# Zarr holds the absolute SST only, so the monthly-climatology anomaly is SST minus the monthly climatology of that day (`clim_field`: the
# monthly values interpolated in time, no step at the end of a month). Colour range and colormap as SST_FILES.map_data gives for the anomaly.
# The app writes its own map title (explorer_core.map_title); this one only matches it.
function zarr_map(a::OISSTAdapterData, i, variable)
    dt = a.days.dates[i]
    t = Base.invokelatest(a.native.mod.time_index, a.native.store, dt)
    t === nothing && error("$(dt) is not on the Zarr time axis")
    z = Base.invokelatest(a.native.mod.map_day, a.native.store, t)
    if variable == "anom_recompute"
        z = z .- clim_field(a, dt)
        (field = z, colorrange = (-4.0, 4.0), colormap = :curl,
         title = "Monthly-climatology anomaly, $(dt)")
    else
        (field = z, colorrange = (-1.0, 31.0), colormap = :thermal, title = "Sea-surface temperature, $(dt)")
    end
end

# The monthly-climatology anomaly from the files is the file's SST minus `clim_field`, the same as under Zarr (not SST_FILES.read_map's
# anomaly, which subtracts the climatology of the month as a whole).
function file_map(a::OISSTAdapterData, i, variable)
    anom = variable == "anom_recompute"
    d = a.map_data(; variable = anom ? "sst" : variable, file = a.days.files[i], file_climatology = "")
    z = Float32[ismissing(v) ? NaN32 : Float32(v) for v in d.field]
    if anom
        dt = a.days.dates[i]
        return (field = z .- clim_field(a, dt), colorrange = (-4.0, 4.0), colormap = :curl, title = "Monthly-climatology anomaly, $(dt)")
    end
    return (field = z, colorrange = d.colorrange, colormap = d.colormap, title = d.title)
end

"""
    zarr_clamp(a, i, variable, source) -> Union{Nothing,NamedTuple}

For `source === :zarr` and a day `i` (index into `a.days.dates`) after the last date of the Zarr store: `(index, message)`, where `index` is the last file
day that is on the Zarr time axis (the day to show instead) and `message` says so for the status line and the activity log. `nothing` in every other case:
another source, no store, a day inside the span of the store, the provided anomaly (`"anom"`, which Zarr cannot serve on any day, so nothing should move:
`map_check` refuses it), or no file day on the axis to move to (then `map_check` refuses the request as before). Nothing is read.
"""
function zarr_clamp(a::OISSTAdapterData, i, variable, source)
    (source === :zarr && variable != "anom") || return nothing
    st = a.native.store
    (st === nothing || isempty(st.dates)) && return nothing
    dt = a.days.dates[i]
    dt > last(st.dates) || return nothing
    k = searchsortedlast(a.days.dates, last(st.dates))
    (k >= 1 && insorted(a.days.dates[k], st.dates)) || return nothing
    return (index = k, message = "Zarr store ends $(last(st.dates)); showing $(a.days.dates[k]) instead of $(dt). Choose NetCDF files for later dates.")
end

"""
    map_check(a, i, variable, source) -> (ok, reason, message)

Whether `source` (`:zarr` or `:files`) can serve the map of day `i` (index into `a.days.dates`) for `variable` (`"anom_recompute"`, `"anom"` or
`"sst"`), decided without reading any data. The sources are strict: nothing is ever read from the other one. `reason` is `:ok`, or why not:

- `:no_store`: `:zarr` was asked for but no Zarr store is open.
- `:anom_not_in_zarr`: the provided OISST anomaly (`"anom"`) is only in the NetCDF files. The monthly-climatology anomaly (`"anom_recompute"`)
  is allowed under Zarr: it is the Zarr SST minus the monthly climatology file.
- `:not_on_axis`: the day is not on the Zarr time axis (the manifest dates), for instance a file day after the end of the store.

`message` is "" when `ok`, else the sentence for the status line and the activity log. An unknown `source` is an `ArgumentError`.
"""
function map_check(a::OISSTAdapterData, i, variable, source)
    source in (:zarr, :files) || throw(ArgumentError("unknown map source $(repr(source)); use :zarr or :files"))
    refuse(reason, message) = (ok = false, reason = reason, message = message)
    source === :files && return (ok = true, reason = :ok, message = "")
    st = a.native.store
    st === nothing && return refuse(:no_store, "No Zarr store is open; choose NetCDF files.")
    variable == "anom" && return refuse(:anom_not_in_zarr,
        "The provided anomaly is only in the NetCDF files; choose NetCDF files or another field.")
    dt = a.days.dates[i]
    insorted(dt, st.dates) && return (ok = true, reason = :ok, message = "")
    return dt > last(st.dates) ?
        refuse(:not_on_axis, "Zarr store ends $(last(st.dates)); no map for $(dt). Choose NetCDF files or an earlier date.") :
        refuse(:not_on_axis, "Zarr store has no map for $(dt) (it covers $(first(st.dates)) to $(last(st.dates))). Choose NetCDF files or another date.")
end

"""
    map_field(a, i, variable, source) -> (field, colorrange, colormap, title, used)

The map of day `i` (index into `a.days.dates`) for `variable` from `source` (`:zarr` or `:files`). The source is strict (see `map_check`):
`used` is always `source`, and a request the source cannot serve (`map_check` is not `ok`) throws an `ErrorException` with the `map_check`
message, without reading anything. A real read error (an unreadable Zarr chunk or NetCDF file) is thrown as it is; the notebook reports it.
"""
function map_field(a::OISSTAdapterData, i, variable, source)
    c = map_check(a, i, variable, source)
    c.ok || error(c.message)
    res = source === :zarr ? zarr_map(a, i, variable) : file_map(a, i, variable)
    return (; res..., used = source)
end

# ---- Point series --------------------------------------------------------------------------------------

# The native 0.25 degree cell first (and the start-up default) when the store opened, else the 10 degree box only.
point_series_sources(a::OISSTAdapterData) = a.native.store === nothing ? [:box] : [:native, :box]

const EMPTY_SERIES = (tx = Float64[], sst = Float64[], an = Float64[], high = Float64[])
const NOBOX = NTuple{2,Float64}[]
_fmt(x) = string(round(x; digits = 3))

# One result shape for every outcome (see point_series).
_result(; ok = false, xy = nothing, box = NOBOX, series = EMPTY_SERIES, place = "", head = "", title = "", message = "") =
    (; ok, xy, box, series, place, head, title, message)

"""
    point_series(a, lon, lat, source) -> NamedTuple

The daily series at `(lon, lat)` (degrees east, then north), from `source` (`:native` or `:box`; `:native` falls back
to the box when no Zarr store is open). Nothing is written anywhere: the notebook decides where each field goes.

- `ok`: a series was found.
- `xy`: where the marker goes, `(lon, lat)` (the centre of the native cell, or the requested point for the box), or
  `nothing` when no location could be resolved. Then nothing but the status `message` should change.
- `box`: outline of the 10 degree box as `(lon, lat)` points (closed), empty for a native cell or when there is no box.
- `series`: `(tx, sst, an, high)`, all `Float64` vectors: time as decimal years, the SST, its anomaly against the
  location's own 1992-2011 calendar-day mean and the day-of-year 90th percentile. `an` and `high` are empty when
  they could not be computed. Empty everywhere when `ok` is false.
- `place`, `head`: when `ok`, the series description (for the title) and the start of the status line.
- `title`, `message`: when not `ok`, the series title and the status text that say why.

Reads the Zarr store or the coarse table only; throws only for programming errors (read failures are results).
"""
function point_series(a::OISSTAdapterData, lon, lat, source)
    source === :native && a.native.store !== nothing ? native_point_series(a, lon, lat) : box_point_series(a, lon, lat)
end

# Native 0.25 degree cell: absolute SST or anomaly (vs the cell's own 1992-2011 calendar-day mean, as for the box
# series). The marine-extremes threshold is the same day-of-year 90th percentile.
function native_point_series(a::OISSTAdapterData, lon, lat0)
    nat = a.native
    c = try
        Base.invokelatest(nat.mod.cell_at, lon, lat0)
    catch e
        return _result(; message = "Native 0.25° series: " * first(sprint(showerror, e), 150))
    end
    req_str = "Requested ($(_fmt(lon))°E, $(_fmt(lat0))°N)"
    cell_str = "native OISST 0.25° cell centre ($(_fmt(c.lon))°E, $(_fmt(c.lat))°N)"
    xy = (Float64(c.lon), Float64(c.lat))
    y = try
        Base.invokelatest(nat.mod.series, nat.store, c)
    catch e
        return _result(; xy = xy, title = "Native 0.25° series could not be read",
            message = "$req_str; $cell_str: could not read the Zarr store: " * first(sprint(showerror, e), 150))
    end
    if all(isnan, y)
        return _result(; xy = xy, title = "No native data at this cell (land or ice-masked)",
            message = "$req_str; $cell_str has no valid SST at any date (land or masked). Choose an ocean location.")
    end
    dts = nat.store.dates
    tx = decimal_year.(dts)
    # SST_timeseries.calc gives the climatology, the anomaly and the 90th-percentile threshold (`high`). It needs a
    # complete series (OISST cells are either all valid or all land) aligned with the file list.
    ts = nat.aligned && !any(isnan, y) ? a.calc(Float64.(y), a.list) : nothing
    head = "$req_str; series is the $cell_str, $(first(dts)) to $(last(dts)): "
    ts === nothing && (head *= "(anomaly and marine extremes could not be computed for this cell) ")
    return _result(; ok = true, xy = xy, place = "Native 0.25° cell at centre ($(_fmt(c.lon))°E, $(_fmt(c.lat))°N)", head = head,
        series = (tx = Float64.(tx), sst = Float64.(y),
                  an = ts === nothing ? Float64[] : Float64.(ts.sst .- ts.clim),
                  high = ts === nothing ? Float64[] : Float64.(ts.high)))
end

# ---- Polygon series (fixed mask) -----------------------------------------------------------------------------------

# Upper limit on the cells of the mask's bounding box. A read of 58,000 cells (90°×40°) takes about 6 s; this allows
# about four times that. Larger polygons are refused with a message instead of reading for minutes.
const REGION_MAX_CELLS = 250_000

_region_fail(message; title = "Polygon series not computed") = _result(; title = title, message = message)

"""
    region_series_check(a, mask) -> NamedTuple

Whether the `(1440, 720)` mask (lon, lat; `true` for the native cells inside the polygon, from
`ExplorerCore.polygon_mask`) can be read, before anything is read: the Zarr store must be open, the mask must have a cell,
and its bounding box must not exceed `REGION_MAX_CELLS`. Returns `(ok, message, cells, bbox_cells)`.
"""
function region_series_check(a::OISSTAdapterData, mask)
    a.native.store === nothing && return (ok = false, message = "Polygon series needs the native Zarr store, which is not open.", cells = 0, bbox_cells = 0)
    n = count(mask)
    n == 0 && return (ok = false, message = "Polygon series: no 0.25° cell centre lies inside the polygon.", cells = 0, bbox_cells = 0)
    I, J = Base.invokelatest(a.native.mod.region_bbox, mask)
    nb = length(I) * length(J)
    nb > REGION_MAX_CELLS && return (ok = false, cells = n, bbox_cells = nb,
        message = "Polygon series: the polygon's bounding box has $nb cells (limit $REGION_MAX_CELLS); draw a smaller polygon.")
    return (ok = true, message = "", cells = n, bbox_cells = nb)
end

"""
    region_series(a, mask; progress = nothing) -> NamedTuple

The full-record series of the native cells in `mask`, in the shape of `point_series`: `ok`, `xy` (`nothing`, so the
selected point does not move), `box`, `series = (tx, sst, an, high)`, `place`, `head`, `title`, `message`, plus
`region = (cells, n_valid, lon, lat, anomaly)`.

The mask is fixed: the same cells for every date, never a threshold. `sst` is the cos(latitude)-weighted mean of the
valid cells of each day. When the number of valid cells is the same on every day, `an` and `high` come from the same
`calc` as for one cell (the anomaly of a mean of cells equals the mean of their anomalies); otherwise they are empty
and the status line says why. Reads the Zarr store only; read failures are results, not exceptions.
"""
function region_series(a::OISSTAdapterData, mask; progress = nothing)
    chk = region_series_check(a, mask)
    chk.ok || return _region_fail(chk.message)
    nat = a.native
    r = try
        Base.invokelatest(nat.mod.region_series, nat.store, mask; progress = progress)
    catch e
        return _region_fail("Polygon series: could not read the Zarr store: " * first(sprint(showerror, e), 150);
            title = "Polygon series could not be read")
    end
    dts = nat.store.dates
    if all(isnan, r.sst)
        return _region_fail("Polygon series: every cell inside the polygon is missing (land or ice) on every day.";
            title = "No native data inside the polygon")
    end
    nvmin, nvmax = extrema(r.n_valid)
    constant = nvmin == nvmax && nvmin > 0
    tx = decimal_year.(dts)
    ts = constant && nat.aligned && !any(isnan, r.sst) ? a.calc(Float64.(r.sst), a.list) : nothing
    why = ts !== nothing ? "" :
          !constant ? "(anomaly not computed: the number of valid cells changes from $nvmin to $nvmax over the record) " :
          "(anomaly and marine extremes could not be computed for this polygon) "
    cnt = constant ? "$nvmax valid cells" : "$nvmin to $nvmax valid cells"
    place = "Polygon mean, $(r.cells) native cells ($(_fmt(r.lon[1]))–$(_fmt(r.lon[2]))°E, $(_fmt(r.lat[1]))–$(_fmt(r.lat[2]))°N)"
    head = "Polygon series: cos(latitude)-weighted mean of the $(r.cells) native 0.25° cells whose centres were inside the polygon when " *
           "the series was made ($cnt), $(first(dts)) to $(last(dts)): " * why
    res = _result(; ok = true, xy = nothing, place = place, head = head,
        series = (tx = Float64.(tx), sst = Float64.(r.sst),
                  an = ts === nothing ? Float64[] : Float64.(ts.sst .- ts.clim),
                  high = ts === nothing ? Float64[] : Float64.(ts.high)))
    return merge(res, (region = (cells = r.cells, n_valid = r.n_valid, lon = r.lon, lat = r.lat, anomaly = ts !== nothing),))
end

"""
    snapshot_meta(a, series_source, map_source, series_kind) -> NamedTuple

The dataset description for a data snapshot (`ExplorerCore.build_snapshot`'s `meta`): plain strings and numbers. `series_kind` is
`:native`, `:box` or `:polygon` (what the series on screen is). `series_source` is the series menu's choice, and `map_source` is the source the map on
screen was read from (`:zarr` or `:files`; the notebook passes `map_used`, not the map menu, which can differ after a refused request).
"""
function snapshot_meta(a::OISSTAdapterData, series_source, map_source, series_kind)
    dts = a.days.dates
    return (data_source = "NOAA daily OISST v2.1", grid = "0.25 degree, lon 0.125:0.25:359.875 degE, lat -89.875:0.25:89.875 degN",
        units_sst = "degC", units_anomaly = "degC", anomaly_reference = "1992-2011 calendar-day mean of the series itself (Daily-climatology anomaly)",
        threshold = "day-of-year 90th percentile of the 1992-2011 anomaly (high)",
        series_kind = string(series_kind), series_source = string(series_source), map_source = string(map_source),
        native_store_open = a.native.store !== nothing,
        record_first_day = isempty(dts) ? "" : string(first(dts)), record_last_day = isempty(dts) ? "" : string(last(dts)),
        series_time = "tx = decimal year, year + (dayofyear - 1) / daysinyear(year)")
end

# 10 degree box mean of the coarse-grained table (anomaly and marine extremes available).
function box_point_series(a::OISSTAdapterData, lon, lat0)
    p = a.box_series(lon, lat0, a.gdf)
    xy = (Float64(lon), Float64(lat0))
    if p === nothing
        return _result(; xy = xy, title = "No series for this location",
            message = "No ocean cell in the 10° table at ($(round(lon; digits = 2))°E, $(round(lat0; digits = 2))°N). No box selected.")
    end
    h = p.metadata.dlon / 2
    box = collect(zip(Float64.(p.lon .+ h .* [-1, 1, 1, -1, -1]), Float64.(p.lat .+ h .* [-1, -1, 1, 1, -1])))
    ts = a.calc(p.cell, a.list; gdf = a.gdf)
    ok = ts !== nothing && length(ts.sst) == length(p.time)
    tx = decimal_year.(p.time)
    return _result(; ok = true, xy = xy, box = box,
        place = "$(p.metadata.dlon)°×$(p.metadata.dlon)° box mean, centre ($(p.lon)°E, $(p.lat)°N)",
        head = "Requested ($(round(lon; digits = 2))°E, $(round(lat0; digits = 2))°N); series is the 10°×10° box mean for the cell centred at ($(p.lon)°E, $(p.lat)°N): ",
        series = (tx = Float64.(tx), sst = Float64.(p.sst),
                  an = ok ? Float64.(ts.sst .- ts.clim) : Float64[],
                  high = ok ? Float64.(ts.high) : Float64[]))
end

end # module
