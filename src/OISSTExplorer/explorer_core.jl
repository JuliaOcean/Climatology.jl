# Generic, dataset-independent logic of the interactive explorers: no Makie, no widgets, no data access.
# The figure (`build_explorer`) keeps the Observables and calls these functions, then writes the result into them.
#   * the display frame: data longitude 0-360 <-> display longitude centre-180...centre+180 (default centre -160), the column order of the
#     displayed grid, wrapped -180...180 labels, and the longitude / latitude ticks
#   * resolve_range: the "Dates:" text -> full record, a day-index range, or an error message
#   * PolyState and poly_*: polygon editing rules (add, close, undo, clear) and the status line text
#   * polygon_*: point in polygon, the mask on a lon/lat grid, the cos(lat)-weighted mean and its label text
#   * map interaction modes: toggle_mode, click_action, propose_point, accept_point
#   * crop_ranges, export_slug: the pixel window of a figure rectangle in a rendered image, and file-name pieces
#   * polygon_geojson, polygon_geojson_name: the drawn polygon as GeoJSON text (checked first) and its file name
#   * build_snapshot, write_snapshot, snapshot_name: the plain, self-describing data snapshot written to a .jld2 file
#   * real_path, validate_output_dir, resolve_output_dir, prepare_output: the output-folder guard: symlink-aware, nothing is created before it passes
#   * contour_xlabel: the map's x label that names the active contour overlays
#   * quantity_name, quantity_definition, map_title, series_quantity, provenance_text: the four quantity names and the provenance line
#   * density_bands, band_outline, density_title, density_note: the density panel's stacked red / blue bands, their polygons and the title
#   * value_density: a Gaussian kernel density estimate of a sample (optionally split in two classes that add up to the whole)
module ExplorerCore

using Dates
import ...Climatology.TimeAxes: decimal_year, unit_words   # three dots, as in oisst_adapter.jl; TimeAxes is included before OISSTExplorer

export FRAME_CENTRE, FRAME_WEST, FRAME_EAST, parse_centre, PLAY_DEFAULT_TEXT, PLAY_MAX_FPS, PLAY_MAX_STEP, parse_play_speed, play_speed_text, play_next, MP4_MAX_FRAMES, video_days, frame_west, frame_east, edge_label, range_label, centre_label, reframe_polygon, data_to_display, display_to_data, display_path, display_order, to_display_order,
       from_display_order, mask_spans, wrap180, lon_label, lat_label, lon_ticks, lat_ticks, year_ticks,
       resolve_range, PolyState, poly_add, poly_close, poly_undo, poly_clear, poly_text,
       point_in_polygon, polygon_simple, polygon_check, polygon_reason, polygon_mask, masked_mean, polygon_stat, polygon_stat_text,
       real_path, tilde_path, validate_output_dir, resolve_output_dir, prepare_output, OUTPUT_ENV, OUTPUT_DIRNAME,
       crop_ranges, export_slug, polygon_geojson, polygon_geojson_name, build_snapshot, write_snapshot, snapshot_name, dashboard_name, details_text, clip_path, clip_paths_in, wrap_lines, window_lines, scroll_hint, activity_lines, TEXT_WIDTH_CHARS, TEXT_PX, TEXT_FS, text_width, wrap_px, activity_lines_px, ylabel_short, ylabel_fit, poly_log_event, missing_days_text, lonlat_label, native_unavailable_text, refusal_transition, cursor_readout, series_title, series_insert, box_centre, ActivityEntry, ACTIVITY_CAP, ACTIVITY_SEVERITIES, activity_add, dates_for_series, SNAPSHOT_SCHEMA, toggle_mode, click_action, propose_point, accept_point, POINT_HINT, fmt_level, contour_xlabel,
       relative_luminance, contrast_ratio, MARK_CANDIDATES, pick_mark_color, colormap_background, mark_colors,
       NAME_SST, NAME_ANOM_PROVIDED, NAME_ANOM_MONTHLY, NAME_ANOM_DAILY, quantity_name, quantity_definition, map_title, series_quantity, provenance_text,
       value_density, density_bands, band_outline, density_title, density_note

# ---- Display frame ----------------------------------------------------------------------------------

# The data are on longitudes 0...360 (OISST: 0.125 ... 359.875 degE). The map shows a window of 360 degrees centred on `centre`
# (default FRAME_CENTRE = -160: the interval -340...20 degE, so the Pacific, the Indian Ocean and the Atlantic are not cut; the edge of
# the map, the "seam", is the meridian 20 degE through Africa). Other centres are chosen with the `centre` keyword (20 gives
# -160...200 degE, the seam in the Pacific; 180 gives 0...360, the seam on Greenwich). Everything the user sees or draws on the map
# (heatmap, contours, marker, polygon vertices, clicks, the Location box, labels) is in this frame; labels are wrapped to -180...180.
# The data keep their own order: only the columns of a field and a mask are rotated (display_order), and a longitude is converted
# with data_to_display / display_to_data. A polygon cannot cross the seam (it is the edge of the drawing area). The data order itself
# breaks at 0 degE, wherever that is on the map (see mask_spans).
const FRAME_CENTRE = -160.0
const FRAME_WEST, FRAME_EAST = FRAME_CENTRE - 180.0, FRAME_CENTRE + 180.0     # -340 and 20 (the default frame)

"`frame_west(centre)`, `frame_east(centre)`: the edges of the display interval `[centre - 180, centre + 180)`."
frame_west(centre = FRAME_CENTRE) = Float64(centre) - 180.0
frame_east(centre = FRAME_CENTRE) = Float64(centre) + 180.0

"""
    data_to_display(lon; centre = FRAME_CENTRE) -> Float64

Longitude (any range, degE) in the display interval `[centre - 180, centre + 180)`. With `centre = 20`:
`data_to_display(205; centre = 20) == -155`, `data_to_display(200; centre = 20) == -160`.
"""
data_to_display(lon; centre = FRAME_CENTRE) = (w = frame_west(centre); mod(Float64(lon) - w, 360.0) + w)

"""
    display_to_data(x) -> Float64

Longitude in `[0, 360)`, the data convention: `display_to_data(-155) == 205`. Inverse of `data_to_display` up to 360.
"""
display_to_data(x) = mod(Float64(x), 360.0)

"""
    wrap180(lon) -> Float64

Longitude in `(-180, 180]`, the convention of the labels and of the Location box (`wrap180(205) == -155`, `wrap180(-180) == 180`).
"""
wrap180(lon) = (w = mod(Float64(lon) + 180.0, 360.0) - 180.0; w == -180.0 ? 180.0 : w)

"""
    display_path(points; centre = FRAME_CENTRE) -> Vector{Tuple{Float64,Float64}}

A path of data `(lon, lat)` points (a box outline, a marker) in the display frame. The points are shifted by one common amount
(that of their mean longitude), so an outline that touches the seam stays in one piece instead of jumping across the map.
A single point is simply converted by `data_to_display`.
"""
function display_path(points; centre = FRAME_CENTRE)
    isempty(points) && return Tuple{Float64,Float64}[]
    cx = sum(p -> Float64(p[1]), points) / length(points)
    sh = data_to_display(cx; centre) - cx
    return [(Float64(p[1]) + sh, Float64(p[2])) for p in points]
end

"""
    display_order(lon; centre = FRAME_CENTRE) -> (perm, lon_display)

For the longitudes `lon` of a data grid (any order): the permutation that puts the columns in display order and the
display longitudes in that order (ascending, from `centre - 180`). For the OISST grid and `centre = 20` the columns 801:1440
(200.125 ... 359.875 degE) come first, as -159.875 ... -0.125, then 1:800.
"""
function display_order(lon; centre = FRAME_CENTRE)
    x = data_to_display.(lon; centre); perm = sortperm(x)
    return perm, x[perm]
end

"`A` (lon, lat, ...) with its columns in display order (`perm` from `display_order`); a copy."
to_display_order(A::AbstractArray, perm) = A[perm, ntuple(_ -> :, ndims(A) - 1)...]

"The inverse of `to_display_order`: an array of the same size in the data order."
function from_display_order(A::AbstractArray, perm)
    B = similar(A); B[perm, ntuple(_ -> :, ndims(A) - 1)...] = A
    return B
end

"""
    mask_spans(mask, lon_display, at = data_to_display(0.0)) -> Bool

`true` when the `(lon, lat)` mask, in display order with the display longitudes `lon_display`, has cells on both sides of the
display longitude `at`. The default `at` is where 0 degE is on the map (`data_to_display(0.0; centre)`: pass it for another
centre): the mask then crosses Greenwich, so it is not one block of the data columns. With a centre of 180 degE, 0 degE is the
west edge, and no mask spans it.
"""
function mask_spans(mask, lon_display, at = data_to_display(0.0))
    k = searchsortedfirst(lon_display, at)
    return any(@view mask[1:k-1, :]) && any(@view mask[k:end, :])
end

_num(x; digits = 2) = (r = round(Float64(x); digits = digits); r == round(r) ? string(Int(round(r))) : string(r))

"""
    centre_label(centre) -> String

The text for a centre (used in the Activity): the centre and where the edge of the map falls, e.g. `"160°W (edge 20°E)"`, `"180° (edge 0°)"`.
"""
centre_label(centre) = string(lon_label(centre), " (edge ", lon_label(frame_east(centre)), ")")

"""
    parse_centre(txt) -> (kind, centre, message)

Interpret the text of the Centre box: a longitude in degrees east, as `-160`, `20`, `180.5`, or with a hemisphere letter and an optional degree sign
(`160W`, `20°E`, `160 °W`). Empty text, `default` or `reset` mean the default centre (`FRAME_CENTRE`). The longitude is wrapped to `(-180, 180]` and rounded
to 3 decimals (`200` becomes `-160`: the same map and the same edge, with display longitudes 360 apart), so a map always has one text. `kind` is `:ok`, or `:error` with `message` saying why
(`centre` is `NaN`).
"""
function parse_centre(txt)
    raw = lowercase(strip(string(txt)))
    (isempty(raw) || raw in ("default", "reset")) && return (kind = :ok, centre = FRAME_CENTRE, message = "")   # judged before the degree signs go: "°" alone is not empty
    t = replace(raw, "°" => "", "º" => "", "," => ".")
    m = match(r"^([+-]?(?:\d+\.?\d*|\.\d+))\s*([ew]?)$", t)
    bad = (kind = :error, centre = NaN,
           message = "Centre must be one longitude in degrees east, e.g. -160, 20, 180, 160W or 20E, or empty for the default (got \"$(strip(string(txt)))\").")
    m === nothing && return bad
    x = tryparse(Float64, m[1])
    (x === nothing || !isfinite(x)) && return bad
    m[2] == "w" && (x = -x)
    return (kind = :ok, centre = round(wrap180(x); digits = 3), message = "")
end

"""
    reframe_polygon(xs, centre) -> (status, shift)

What happens to a polygon whose vertices have the display longitudes `xs` (in the current frame, any range) when the map is re-centred
on `centre`. `:empty`: no vertex. `:shift`: every vertex moves by the same multiple of 360 degrees, `shift`, so the polygon is still one
piece in the new window (add `shift` to each longitude; `0` means they stay where they are). `:straddles`: the new edge of the map
(the seam) cuts the polygon, so its vertices would end up on opposite sides of the window and the drawing could not be kept.
"""
function reframe_polygon(xs, centre)
    isempty(xs) && return (:empty, 0.0)
    sh = [data_to_display(x; centre) - Float64(x) for x in xs]
    all(s -> abs(s - sh[1]) < 1e-3, sh) || return (:straddles, 0.0)
    return (:shift, 360.0 * round(sh[1] / 360.0))      # a whole number of turns: remove the rounding of Float32 vertices
end

# ---- Animation (play the days on the map) -------------------------------------------------------------

"The text of the Speed box at the start: 5 frames per second, 1 day per frame."
const PLAY_DEFAULT_TEXT = "5, 1"
const PLAY_MAX_FPS = 30.0
const PLAY_MAX_STEP = 3650

"""
    parse_play_speed(txt) -> (kind, fps, step, message)

Interpret the text of the Speed box: `fps` or `fps, step`, the number of frames per second (more than 0, at most $(PLAY_MAX_FPS)) and, optionally, the
number of days between two frames (a whole number from 1 to $(PLAY_MAX_STEP); 1 when left out). Empty text or `default` means `$(PLAY_DEFAULT_TEXT)`. Commas, semicolons
and spaces separate the two numbers. `kind` is `:ok`, or `:error` with `message` saying why (`fps` is `NaN` and `step` 0).
"""
function parse_play_speed(txt; words = unit_words(Day(1)))
    t = lowercase(strip(string(txt)))
    bad = (kind = :error, fps = NaN, step = 0,
           message = "Speed must be frames per second (more than 0, at most $(_num(PLAY_MAX_FPS))), then optionally $(words.many) per frame (1 to $(PLAY_MAX_STEP)), e.g. 5 or 5, 7 (got \"$(strip(string(txt)))\").")
    (isempty(t) || t == "default") && return (kind = :ok, fps = 5.0, step = 1, message = "")
    toks = split(t, r"[,;\s]+"; keepempty = false)
    length(toks) in (1, 2) || return bad
    fps = tryparse(Float64, toks[1])
    (fps === nothing || !isfinite(fps) || fps <= 0 || fps > PLAY_MAX_FPS) && return bad
    step = 1
    if length(toks) == 2
        x = tryparse(Float64, toks[2])
        (x === nothing || !isfinite(x) || x != round(x) || x < 1 || x > PLAY_MAX_STEP) && return bad
        step = Int(x)
    end
    return (kind = :ok, fps = fps, step = step, message = "")
end

"""
    play_speed_text(fps, step) -> String

The speed in words, shown under the Speed box so that the two numbers are never a guess: `"5 fps, 1 day per frame"`, `"2.5 fps, 7 days per frame"`.
"""
play_speed_text(fps, step; words = unit_words(Day(1))) = string(_num(fps), " fps, ", step, " ", step == 1 ? words.one : words.many, " per frame")

"""
    play_next(current, step, range) -> (action, target)

What the animation does next, from the committed position `current` (an index into the days) with `step` days per frame, inside the
slider range `range` (a range of day indices). `:finished` when `current` is already the last day of the range (`target` is `current`);
otherwise `:advance` with the next day to show, `current + step` but never beyond the last day, and `current` is first brought into the range
(a day before its start goes to its first day, so the animation starts there).
"""
function play_next(current::Integer, step::Integer, range)
    lo, hi = first(range), last(range)
    current >= hi && return (:finished, current)
    current < lo && return (:advance, lo)
    return (:advance, min(current + step, hi))
end

"The most frames one MP4 may have (each frame is one map read and one render): a full 1982-today range at one day per frame is far beyond it."
const MP4_MAX_FRAMES = 3000

"""
    video_days(lo, hi, step; max_frames = MP4_MAX_FRAMES) -> (ok, days, message)

The days (indices) of the MP4: the animation's own sequence, `lo`, `lo + step`, ... and always `hi` last (as `play_next` does), so a video and a Play show
the same days. `ok` is false, with `message` saying what to change, when there are fewer than two days or more than `max_frames` frames.
"""
function video_days(lo::Integer, hi::Integer, step::Integer; max_frames::Integer = MP4_MAX_FRAMES, words = unit_words(Day(1)))
    hi > lo || return (ok = false, days = Int[], message = "need at least two $(words.many) in the range (the Dates range gives $(lo) to $(hi))")
    days = collect(Int, lo:step:hi)
    last(days) == hi || push!(days, hi)
    n = length(days)
    n <= max_frames || return (ok = false, days = Int[],
        message = "$(n) frames is more than the limit of $(max_frames): shorten the Dates range or raise the $(words.many) per frame in Speed")
    return (ok = true, days = days, message = "")
end

# Wording that names the edge of the map for a centre: "160°W" (the edge, wrapped) and "-160°…200°E" (the interval).
edge_label(centre) = lon_label(frame_east(centre))
range_label(centre) = string(_num(frame_west(centre)), "°…", _num(frame_east(centre)), "°E")

"""
    lon_label(lon; digits = 2) -> String

`"0°"`, `"45°E"`, `"135°W"`, `"180°"`: the longitude wrapped to -180...180 (205 gives `"155°W"`), rounded to `digits` decimals (the ticks use 2;
the series insert and the Location box use 3, so a cell centre such as 205.125 keeps its last digit: `"154.875°W"`).
"""
function lon_label(lon; digits = 2)
    w = wrap180(lon)
    return w == 0 || w == 180 ? string(_num(w; digits), "°") : w > 0 ? string(_num(w; digits), "°E") : string(_num(-w; digits), "°W")
end

"`\"0°\"`, `\"25°N\"`, `\"40°S\"`, rounded to `digits` decimals (2 by default)."
lat_label(lat; digits = 2) = lat == 0 ? "0°" : lat > 0 ? string(_num(lat; digits), "°N") : string(_num(-lat; digits), "°S")

# Ticks at multiples of the smallest of `steps` that gives at most `maxn` ticks over the span (else the largest step).
function _ticks(vmin, vmax, steps, maxn, label)
    span = vmax - vmin
    step = steps[something(findfirst(s -> span / s <= maxn, steps), length(steps))]
    vals = collect(ceil(vmin / step - 1e-9) * step : step : vmax + 1e-9)
    return vals, label.(vals)
end

"""
    lon_ticks(vmin, vmax) -> (values, labels)

Longitude ticks for the view `vmin ... vmax` in display longitude, at multiples of the step: 45° for the whole map (60° is the
next choice, only when 45° would give more than 9 ticks), finer when zoomed (30, 15, 10, 5, 2, 1°). Labels are wrapped to
-180...180 (`lon_label`). The values are the grid lines' positions as well.
"""
lon_ticks(vmin, vmax) = _ticks(vmin, vmax, (0.25, 0.5, 1, 2, 5, 10, 15, 30, 45, 60), 9, lon_label)

"""
    lat_ticks(vmin, vmax; coarse = false) -> (values, labels)

Latitude ticks for the view: 10° for the whole map, never more than 20° apart (`coarse = true` asks for the 20° spacing on a
small map, 2, 5 and 10° steps are used when zoomed).
"""
lat_ticks(vmin, vmax; coarse = false) = _ticks(vmin, vmax, (0.25, 0.5, 1, 2, 5, 10, 20), coarse ? 9 : 19, lat_label)

"""
    year_ticks(vmin, vmax) -> (values, labels)

Ticks of the time series' x axis (decimal years) for the view `vmin ... vmax`, at multiples of the step: 1, 2 or 5 years (the smallest
that gives at most 12 ticks, never more than 5 years apart, so a record of 40 years has a tick every 5 years), and 0.25 or 0.5 year when
less than 3 years are in view. A whole-year tick is labelled with the year (`1995`), a fraction as `2020.5`.
"""
year_ticks(vmin, vmax) = _ticks(vmin, vmax, (0.25, 0.5, 1, 2, 5), 12, y -> _num(y; digits = 2))

# ---- Date range -------------------------------------------------------------------------------------

# One date token: yyyy, yyyy-mm or yyyy-mm-dd. A bare year or month covers its whole period (start or end,
# depending on `is_end`). `nothing` when the token is not a valid date.
function parse_date_token(tok, is_end)
    m = match(r"^(\d{4})(?:-(\d{1,2}))?(?:-(\d{1,2}))?$", tok)
    m === nothing && return nothing
    y = parse(Int, m[1]); mo = m[2] === nothing ? nothing : parse(Int, m[2]); d = m[3] === nothing ? nothing : parse(Int, m[3])
    try
        d !== nothing && return Date(y, mo, d)
        mo !== nothing && return is_end ? lastdayofmonth(Date(y, mo, 1)) : Date(y, mo, 1)
        return is_end ? Date(y, 12, 31) : Date(y, 1, 1)
    catch
        return nothing
    end
end

"""
    resolve_range(txt, days) -> (kind, lo, hi, message)

Interpret the date-range text against the sorted vector `days`. `kind` is `:full` (empty text, "all", "full" or
"off": the whole record), `:range` (`lo:hi` are indices into `days`, `message` is empty) or `:error` (nothing to
change, `message` says why).
"""
function resolve_range(txt, days; words = unit_words(Day(1)))
    t = lowercase(strip(txt))
    if isempty(t) || t in ("all", "full", "off")
        return (kind = :full, lo = 1, hi = length(days), message = "")
    end
    toks = filter(x -> !(x in ("to", "-", "–", "—")), split(t, r"[,;\s]+"; keepempty = false))
    a = length(toks) == 2 ? parse_date_token(toks[1], false) : nothing
    b = length(toks) == 2 ? parse_date_token(toks[2], true) : nothing
    if a === nothing || b === nothing
        return (kind = :error, lo = 0, hi = 0,
            message = "Date range must be two dates, from then to (yyyy, yyyy-mm or yyyy-mm-dd), e.g. 2010, 2020 or 2015-06-01, 2016-05-31; empty = full record (got \"$(txt)\").")
    elseif a > b
        return (kind = :error, lo = 0, hi = 0, message = "The start date must not be after the end date ($a > $b); range not changed.")
    end
    lo = searchsortedfirst(days, a); hi = searchsortedlast(days, b)
    if hi - lo < 1
        return (kind = :error, lo = 0, hi = 0,
            message = "Fewer than two $(words.many) of data between $a and $b (the data run $(first(days)) to $(last(days))); range not changed.")
    end
    return (kind = :range, lo = lo, hi = hi, message = "")
end

# ---- Polygon ----------------------------------------------------------------------------------------

# Vertices (any point type) in map coordinates; the first vertex is never repeated at the end. `note` is a
# short hint for the status line. All operations return a new PolyState and leave the old one untouched.
struct PolyState{T}
    verts::Vector{T}
    closed::Bool
    note::String
end
PolyState{T}() where {T} = PolyState{T}(T[], false, "")

# A closed polygon takes no new vertex until Undo reopens it.
poly_add(s::PolyState{T}, p::T) where {T} =
    s.closed ? PolyState(s.verts, true, "closed: Undo reopens it") : PolyState(vcat(s.verts, [p]), false, "")

# Needs at least 3 vertices; closing twice changes nothing.
function poly_close(s::PolyState)
    s.closed && return PolyState(s.verts, true, "")
    length(s.verts) < 3 && return PolyState(s.verts, false, "need 3+ vertices to close")
    return PolyState(s.verts, true, "")
end

# Removes the last vertex; a closed polygon is reopened by the same step.
poly_undo(s::PolyState) =
    isempty(s.verts) ? PolyState(s.verts, s.closed, "") : PolyState(s.verts[1:end-1], false, "")

poly_clear(s::PolyState{T}) where {T} = PolyState(T[], false, "")

# Status line under the polygon buttons.
function poly_text(s::PolyState; centre = FRAME_CENTRE)
    n = length(s.verts)
    state = n == 0 ? "no vertices" : string(n, n == 1 ? " vertex, " : " vertices, ", s.closed ? "closed" : "open")
    return string(state, isempty(s.note) ? "; no crossing of the $(edge_label(centre)) edge" : "; " * s.note)
end

# ---- Polygon statistic ------------------------------------------------------------------------------
# Geometry in map (display) coordinates (x = longitude °E in the display interval, y = latitude °N). Vertices are the user's vertices
# only (the first one is never repeated at the end). A polygon may cross 0°E but not the edge of the map (the seam), which a
# drawing cannot do; a polygon that crosses itself is rejected, because its inside is then ambiguous.

_xy(verts) = [(Float64(v[1]), Float64(v[2])) for v in verts]
_orient(a, b, c) = sign((b[1] - a[1]) * (c[2] - a[2]) - (b[2] - a[2]) * (c[1] - a[1]))
_in_box(a, b, p) = min(a[1], b[1]) <= p[1] <= max(a[1], b[1]) && min(a[2], b[2]) <= p[2] <= max(a[2], b[2])
_on_segment(a, b, p) = _orient(a, b, p) == 0 && _in_box(a, b, p)
function _segments_meet(a, b, c, d)        # closed segments ab and cd share at least one point
    o1, o2, o3, o4 = _orient(a, b, c), _orient(a, b, d), _orient(c, d, a), _orient(c, d, b)
    (o1 != o2 && o3 != o4) && return true
    return (o1 == 0 && _in_box(a, b, c)) || (o2 == 0 && _in_box(a, b, d)) ||
           (o3 == 0 && _in_box(c, d, a)) || (o4 == 0 && _in_box(c, d, b))
end

"""
    point_in_polygon(x, y, verts) -> Bool

Ray casting. A point on an edge or at a vertex counts as inside. `verts` are the polygon's vertices (not closed).
"""
point_in_polygon(x, y, verts) = _inside(Float64(x), Float64(y), _xy(verts))
function _inside(x, y, v)            # `v` already converted by _xy
    p = (x, y); n = length(v); inside = false
    for i in 1:n
        a = v[i == 1 ? n : i - 1]; b = v[i]
        _on_segment(a, b, p) && return true
        if (b[2] > p[2]) != (a[2] > p[2])
            p[1] < (a[1] - b[1]) * (p[2] - b[2]) / (a[2] - b[2]) + b[1] && (inside = !inside)
        end
    end
    return inside
end

"""
    polygon_simple(verts) -> Bool

`false` when two edges that are not neighbours touch or cross, or when a neighbouring pair folds back on itself.
"""
function polygon_simple(verts)
    v = _xy(verts); n = length(v)
    n < 3 && return false
    edge(i) = (v[i], v[i == n ? 1 : i + 1])
    for i in 1:n, j in i+1:n
        a, b = edge(i); c, d = edge(j)
        if j == i + 1 || (i == 1 && j == n)        # neighbours share a vertex; they must not overlap
            s = j == i + 1 ? (a, b, d) : (c, d, b)  # the three points in order around the shared vertex
            _orient(s[1], s[2], s[3]) == 0 && (s[2][1] - s[1][1]) * (s[3][1] - s[2][1]) + (s[2][2] - s[1][2]) * (s[3][2] - s[2][2]) < 0 && return false
        elseif _segments_meet(a, b, c, d)
            return false
        end
    end
    return true
end

"""
    polygon_check(verts, closed; centre = FRAME_CENTRE) -> Symbol

`:ok`, or why no statistic can be computed: `:no_polygon` (no vertex), `:too_few` (fewer than 3 vertices), `:open`
(not closed yet), `:outside_range` (a vertex outside the map, `centre - 180 ... centre + 180` °E or ±90 °N: no crossing of the edge) or `:self_intersecting`.
"""
function polygon_check(verts, closed; centre = FRAME_CENTRE)
    isempty(verts) && return :no_polygon
    length(verts) < 3 && return :too_few
    closed || return :open
    any(v -> !(frame_west(centre) <= v[1] <= frame_east(centre) && -90 <= v[2] <= 90), verts) && return :outside_range
    return polygon_simple(verts) ? :ok : :self_intersecting
end

"""
    polygon_reason(status; centre = FRAME_CENTRE) -> String

A short phrase for a `polygon_check` status other than `:ok` ("press Close first", ...), for messages that start with the
name of what could not be done.
"""
polygon_reason(s::Symbol; centre = FRAME_CENTRE) = s === :no_polygon ? "no polygon drawn" : s === :too_few ? "needs 3 or more points" :
    s === :open ? "press Close first" : s === :outside_range ? "points beyond the map, $(range_label(centre)) (no crossing of the $(edge_label(centre)) edge)" :
    s === :self_intersecting ? "the polygon crosses itself" : string(s)

"""
    polygon_mask(lon, lat, verts) -> BitMatrix

`size = (length(lon), length(lat))`; `true` where the cell centre `(lon[i], lat[j])` is inside the polygon (edges
included). `lon` and `lat` are ascending. Only the cells in the polygon's bounding box are tested.
"""
function polygon_mask(lon, lat, verts)
    v = _xy(verts); mask = falses(length(lon), length(lat)); isempty(v) && return mask
    xs, ys = first.(v), last.(v)
    for j in searchsortedfirst(lat, minimum(ys)):searchsortedlast(lat, maximum(ys)),
        i in searchsortedfirst(lon, minimum(xs)):searchsortedlast(lon, maximum(xs))
        mask[i, j] = _inside(Float64(lon[i]), Float64(lat[j]), v)
    end
    return mask
end

"""
    masked_mean(mask, lat, field) -> (mean, n_valid, n_inside)

Area-weighted mean of `field` over the cells where `mask` is true: weight `cos(latitude)` per cell (the cell area of a
regular longitude-latitude grid, to a good approximation). Cells whose value is NaN or missing count in neither the sum
nor the weights. `n_inside` counts the masked cells and `n_valid` those that were used; `mean` is NaN when `n_valid == 0`.
"""
function masked_mean(mask, lat, field)
    size(mask) == size(field) && size(mask, 2) == length(lat) || throw(DimensionMismatch("mask, lat and field do not match"))
    w = cosd.(Float64.(lat)); s = 0.0; ws = 0.0; nv = 0; ni = 0
    for j in axes(mask, 2), i in axes(mask, 1)
        mask[i, j] || continue
        ni += 1; x = field[i, j]
        (x === missing || !isfinite(x)) && continue
        s += w[j] * Float64(x); ws += w[j]; nv += 1
    end
    return (mean = nv == 0 ? NaN : s / ws, n_valid = nv, n_inside = ni)
end

"""
    polygon_stat(verts, closed, lon, lat, field; mask = nothing, centre = FRAME_CENTRE) -> (status, mean, n_valid, n_inside)

The area-weighted mean of the plotted `field` (`size = (length(lon), length(lat))`) inside the polygon. `status` is
`:ok`, a `polygon_check` reason, or `:no_valid_cells` (no cell centre inside, or every cell inside is missing).
`mask` may be passed when it was already computed for the same polygon.
"""
function polygon_stat(verts, closed, lon, lat, field; mask = nothing, centre = FRAME_CENTRE)
    status = polygon_check(verts, closed; centre)
    status === :ok || return (status = status, mean = NaN, n_valid = 0, n_inside = 0)
    m = mask === nothing ? polygon_mask(lon, lat, verts) : mask
    r = masked_mean(m, lat, field)
    return (status = r.n_valid == 0 ? :no_valid_cells : :ok, r...)
end

"""
    polygon_stat_text(st, date, field, units; signed = false, centre = FRAME_CENTRE) -> String

Three lines for the label under the polygon controls: the value, the date and field it belongs to, and the cell
count; or the reason there is no value. `signed` writes a `+` before positive values (anomalies).
"""
function polygon_stat_text(st, date, field, units; signed = false, centre = FRAME_CENTRE)
    s = st.status
    s === :no_polygon && return "Polygon mean: no polygon drawn.\nDraw polygon, click the map, then Close."
    s === :too_few && return "Polygon mean: needs 3 or more points."
    s === :open && return "Polygon mean: press Close to compute it."
    s === :outside_range && return "Polygon mean: not computed.\nPoints beyond the map ($(range_label(centre))): no crossing of the $(edge_label(centre)) edge."
    s === :self_intersecting && return "Polygon mean: not computed.\nThe polygon crosses itself."
    s === :no_valid_cells && return st.n_inside == 0 ?
        "Polygon mean: no grid cell centre inside.\n$date, $field" :
        "Polygon mean: no valid cells (land or missing).\n$date, $field"
    v = round(st.mean; digits = 3)
    return string("Polygon mean: ", signed && v > 0 ? "+" : "", v, " ", units, "\n", date, ", ", field, "\n",
        st.n_valid, " of ", st.n_inside, " cells valid, cos(lat) weights")
end

# ---- PNG export helpers -----------------------------------------------------------------------------

"""
    crop_ranges(rect, fig_size, img_size; pad = 0) -> (rows, cols)

The window of a rendered image that holds the figure rectangle `rect = (x0, y0, x1, y1)`, in figure units with the origin
at the bottom left (as Makie's layout reports them), widened by `pad` units on every side and kept inside the figure.
`fig_size = (width, height)` in figure units and `img_size = (rows, cols)` of the image; the image may be rendered at any
scale (a browser can use 1.7 pixels per unit), so the scale is taken from the two sizes. Row 1 of the image is the top.
"""
function crop_ranges(rect, fig_size, img_size; pad = 0.0)
    fw, fh = fig_size; H, W = img_size
    x0 = max(rect[1] - pad, 0); y0 = max(rect[2] - pad, 0); x1 = min(rect[3] + pad, fw); y1 = min(rect[4] + pad, fh)
    (x1 > x0 && y1 > y0) || throw(ArgumentError("the rectangle $(rect) is outside the $(fw)×$(fh) figure"))
    sx = W / fw; sy = H / fh
    cols = clamp(floor(Int, x0 * sx) + 1, 1, W):clamp(ceil(Int, x1 * sx), 1, W)
    rows = clamp(floor(Int, (fh - y1) * sy) + 1, 1, H):clamp(ceil(Int, (fh - y0) * sy), 1, H)
    return rows, cols
end

"""
    export_slug(parts...) -> String

File-name text from the non-empty `parts` joined with `_`; inside each part, runs of characters other than letters,
digits, `.`, `_`, `+` and `-` become a single `-` (no spaces, slashes or degree signs). A part never starts with a `.`
(so `..` cannot appear) and does not end with `-` or `.`; a leading `-` is kept, because it is the sign of a coordinate.
"""
function export_slug(parts...)
    clean(p) = lstrip(rstrip(replace(string(p), r"[^A-Za-z0-9._+\-]+" => "-", r"\.{2,}" => "."), ['-', '.']), '.')
    return join(filter(!isempty, [clean(p) for p in parts]), "_")
end

# ---- Output location guard -----------------------------------------------------------------------
#
# Every file the app writes goes to ONE output folder. The folder is checked before anything is created: it must not be, lie
# inside, or contain a protected (data) folder, compared after resolving symbolic links and `..` component by component, also
# for folders that do not exist yet. `validate_output_dir` only looks (it creates nothing); `prepare_output` validates the
# folder and the target file name and only then creates the folder.

const OUTPUT_ENV = "OISST_EXPLORER_OUTPUT"
const OUTPUT_DIRNAME = "OISST_explorer_output"

"""
    real_path(p) -> String

Absolute path without symbolic links or `.` / `..`, also when `p` (or its tail) does not exist: each component is resolved
in turn (a link is replaced by its target, `..` goes to the parent of the folder reached so far), so a link cannot hide
where a path really leads. A link that does not point anywhere is followed too.
"""
function real_path(p::AbstractString)
    comps = splitpath(isabspath(p) ? String(p) : joinpath(pwd(), p))
    cur = comps[1]
    queue = comps[2:end]
    hops = 0
    while !isempty(queue)
        c = popfirst!(queue)
        if isempty(c) || c == "."
            continue
        elseif c == ".."
            cur = dirname(cur)                     # `cur` has no links left, so this is the physical parent
        else
            nxt = joinpath(cur, c)
            if islink(nxt)
                (hops += 1) > 40 && throw(ArgumentError("too many symbolic links in $(p)"))
                t = readlink(nxt)
                if isabspath(t)
                    tc = splitpath(t)
                    cur = tc[1]
                    queue = vcat(tc[2:end], queue)
                else
                    queue = vcat(splitpath(t), queue)    # relative to the folder that holds the link
                end
            else
                cur = nxt
            end
        end
    end
    return cur
end

_ancestors(p) = (out = String[p]; while (d = dirname(out[end])) != out[end]; push!(out, d); end; out)
_same_path(a, b) = ispath(a) && ispath(b) && samefile(a, b)      # same file system object (also if the spelling differs in case)

# :inside (equal or below), :contains (above), or nothing; both arguments are real paths
function _overlap(out, prot)
    o, q = splitpath(out), splitpath(prot)
    n = min(length(o), length(q))
    if o[1:n] == q[1:n]
        return length(o) >= length(q) ? :inside : :contains
    end
    any(a -> _same_path(a, prot), _ancestors(out)) && return :inside
    any(a -> _same_path(a, out), _ancestors(prot)) && return :contains
    return nothing
end

"The path with the home folder written as `~` (for messages)."
function tilde_path(p)
    h = homedir(); s = String(p)
    s == h && return "~"
    return startswith(s, h * "/") ? "~" * s[length(h)+1:end] : s
end

"""
    validate_output_dir(dir; protected = ()) -> (ok, message, dir)

Checks `dir` against the protected folders without creating anything. `ok = false` (with a readable `message`, `dir = ""`)
when `dir` is empty, is or lies below an existing file, or is the same as, inside, or above any protected folder (compared
as real paths, see `real_path`). `ok = true` returns the real path of `dir`, which is the one to write to.
"""
function validate_output_dir(dir; protected = ())
    refuse(msg) = (ok = false, message = msg, dir = "")
    (dir === nothing || isempty(strip(String(dir)))) && return refuse("no output folder is set")
    try
        d = expanduser(String(dir))
        occursin('\0', d) && return refuse("the output folder name is not valid")
        out = real_path(d)
        a = out
        while !ispath(a) && dirname(a) != a; a = dirname(a); end
        isdir(a) || return refuse("$(tilde_path(a)) is a file, so $(tilde_path(out)) cannot be a folder")
        for p in protected
            (p === nothing || isempty(strip(String(p)))) && continue
            pr = real_path(expanduser(String(p)))
            rel = _overlap(out, pr)
            rel === nothing && continue
            where = out == pr ? "is the data folder" : rel === :inside ? "is inside the data folder" : "contains the data folder"
            return refuse("the output folder $(tilde_path(out)) $(where) $(tilde_path(pr)); nothing was written")
        end
        return (ok = true, message = "", dir = out)
    catch e
        return refuse("the output folder could not be checked: " * first(sprint(showerror, e), 200))
    end
end

"""
    resolve_output_dir(; env = ENV, home = homedir()) -> (dir, chosen_by)

The requested output folder: `ENV["OISST_EXPLORER_OUTPUT"]` when set and not empty, otherwise `~/OISST_explorer_output`.
It is not validated here (see `validate_output_dir`), and an invalid value is never replaced by the default.
"""
function resolve_output_dir(; env = ENV, home = homedir())
    v = get(env, OUTPUT_ENV, "")
    isempty(strip(String(v))) || return (String(v), "ENV $(OUTPUT_ENV)")
    return (joinpath(home, OUTPUT_DIRNAME), "default")
end

"""
    prepare_output(dir, name; protected = ()) -> (ok, message, dir, file)

For one file `name` (a plain file name, no folders): validates `dir` as in `validate_output_dir`, refuses a `name` that would
leave the folder or that is already a folder, a symbolic link or a hard-linked file, and only then creates the folder.
Nothing exists on disk when `ok` is false. The caller writes `file`.
"""
function prepare_output(dir, name; protected = ())
    refuse(msg) = (ok = false, message = msg, dir = "", file = "")
    v = validate_output_dir(dir; protected = protected)
    v.ok || return refuse(v.message)
    n = String(name)
    (isempty(n) || n in (".", "..") || occursin(r"[/\\\0]", n)) && return refuse("the file name $(repr(n)) is not valid")
    file = joinpath(v.dir, n)
    islink(file) && return refuse("$(tilde_path(file)) is a symbolic link; it was not overwritten")
    isdir(file) && return refuse("$(tilde_path(file)) is a folder")
    isfile(file) && stat(file).nlink > 1 && return refuse("$(tilde_path(file)) has other hard links; it was not overwritten")
    try
        mkpath(v.dir)
    catch e
        return refuse("the output folder $(tilde_path(v.dir)) could not be created: " * first(sprint(showerror, e), 150))
    end
    return (ok = true, message = "", dir = v.dir, file = file)
end

# ---- GeoJSON polygon --------------------------------------------------------------------------------

_json_num(x) = string(round(Float64(x); digits = 4))   # about 10 m; the clicks are Float32 anyway
_json_str(s) = "\"" * replace(String(s), "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n") * "\""

"""
    polygon_geojson(verts, closed; centre = FRAME_CENTRE, name = "") -> (ok, message, text, ring)

The drawn polygon (`verts`: display `(lon, lat)` vertices, the first one not repeated) as a GeoJSON `FeatureCollection` text with one
`Polygon` feature. It is refused (`ok = false`, `message` in words, empty `text`) unless `polygon_check` says `:ok`, so an open,
too small, self-crossing or out-of-map polygon is never written. Longitudes are wrapped to (-180, 180] with ONE shift for the whole
polygon (so a polygon across 0°E stays in one piece; one that straddles ±180 has some longitudes beyond 180, which keeps its edges
continuous). The ring is closed (first point repeated) and counter-clockwise (RFC 7946). `ring` is the list of `(lon, lat)` written.
"""
function polygon_geojson(verts, closed; centre = FRAME_CENTRE, name = "")
    s = polygon_check(verts, closed; centre)
    s === :ok || return (ok = false, message = polygon_reason(s; centre), text = "", ring = Tuple{Float64,Float64}[])
    pts = _xy(verts)
    mx = sum(first, pts) / length(pts)
    sh = 360.0 * round((wrap180(mx) - mx) / 360.0)       # one common shift, an exact multiple of 360
    pts = [(x + sh, y) for (x, y) in pts]
    area2 = sum(i -> pts[i][1] * pts[mod1(i + 1, end)][2] - pts[mod1(i + 1, end)][1] * pts[i][2], eachindex(pts))
    area2 < 0 && reverse!(pts)                               # counter-clockwise
    ring = vcat(pts, [pts[1]])
    coords = join(("[" * _json_num(x) * "," * _json_num(y) * "]" for (x, y) in ring), ",")
    props = "{\"name\":" * _json_str(isempty(name) ? "OISST Explorer polygon" : name) * ",\"n_vertices\":" * string(length(pts)) *
            ",\"crs\":\"WGS84 longitude and latitude in degrees\"}"
    text = "{\"type\":\"FeatureCollection\",\"features\":[{\"type\":\"Feature\",\"properties\":" * props *
           ",\"geometry\":{\"type\":\"Polygon\",\"coordinates\":[[" * coords * "]]}}]}\n"
    return (ok = true, message = "", text = text, ring = ring)
end

"""
    polygon_geojson_name(verts) -> String

File name `oisst_polygon_<n>pts_<lon range>E_<lat range>N.geojson` from the vertices (display longitudes wrapped to -180...180).
"""
function polygon_geojson_name(verts)
    isempty(verts) && return export_slug("oisst_polygon") * ".geojson"
    lo = [wrap180(v[1]) for v in verts]; la = [Float64(v[2]) for v in verts]
    rd(x) = round(x; digits = 2)
    return export_slug("oisst_polygon", "$(length(verts))pts", "$(rd(minimum(lo)))to$(rd(maximum(lo)))E",
                       "$(rd(minimum(la)))to$(rd(maximum(la)))N") * ".geojson"
end

# ---- JLD2 data snapshot -----------------------------------------------------------------------------

const SNAPSHOT_SCHEMA = 2     # 2: the series time `tx` is year + (dayofyear - 1) / daysinyear(year) (schema 1 divided by 365.25)

# Copies `x` into plain data: numbers, strings, dates, arrays of those, and dictionaries of them (a NamedTuple or a
# Dict becomes a Dict{String,Any}; a Symbol becomes a String; `nothing` entries are left out). Anything else (an
# Observable, a figure, a function, ...) is refused, so no live object can reach the file.
_plain(x::Union{Number,Bool,AbstractString,Date,DateTime}) = x isa AbstractString ? String(x) : x
_plain(x::Symbol) = String(x)
function _plain(x::AbstractArray)
    T = eltype(x)
    T <: Union{Number,Bool,Date,DateTime} && return Array(x)                   # a copy, also of a range or a view
    T <: Union{AbstractString,Symbol} && return String.(x)
    return Any[_plain(e) for e in x]                                           # mixed contents: each element must be plain
end
function _plain(x::Tuple)             # (lon, lat) or (first, last): a typed vector when the entries are alike
    T = isempty(x) ? Any : promote_type(map(typeof, x)...)
    return T <: Union{Number,Date,DateTime} ? collect(T, x) : Any[_plain(e) for e in x]
end
function _plain(x::Union{NamedTuple,AbstractDict})
    d = Dict{String,Any}()
    for (k, v) in pairs(x)
        v === nothing || (d[string(k)] = _plain(v))
    end
    return d
end
_plain(x) = throw(ArgumentError("cannot store a $(typeof(x)) in a snapshot (only plain data)"))

_need(c, msg) = c || throw(ArgumentError(msg))

"""
    build_snapshot(; meta, series = nothing, map = nothing, selection = nothing, polygon = nothing,
                   cursor = nothing, display = nothing, created = Dates.now()) -> Dict{String,Any}

The content of one self-describing data snapshot, as plain data copied from the arguments (a later change of the
arguments does not reach it). Each section is a NamedTuple or Dict, or `nothing` when there is nothing to save; at least one
of `series` and `map` is needed.

- `meta`: free descriptive entries (data source, units, ...); the builder adds `schema_version`, `created`, `contents`.
- `series`: `tx` (decimal years), `sst`, and `an`, `high`, `dates` (each empty or as long as `tx`), plus any description.
  The whole record, not the zoomed part; the displayed range goes in `display`.
- `map`: `field` (`length(lon)` × `length(lat)`), `lon`, `lat`, `colorrange` (two numbers), plus its date, variable, source, units.
- `selection`: the requested location and the native cell centre, as `(lon, lat)` pairs.
- `polygon`: `verts` (a vector of `(lon, lat)` pairs, exactly as the user entered them: no repeated first vertex is added) and `closed`.
- `cursor`: `day_commit`, the day of the committed map, kept apart from `day_live`, the day under the slider handle.
- `display`: the settings (date range, running mean, series mode, classification, ...).
"""
function build_snapshot(; meta, series = nothing, map = nothing, selection = nothing, polygon = nothing,
                        cursor = nothing, display = nothing, created = Dates.now())
    secs = Dict{String,Any}()
    if series !== nothing
        s = _plain(series)
        for k in ("tx", "sst"); _need(haskey(s, k), "the series needs `$k`"); end
        n = length(s["tx"])
        _need(length(s["sst"]) == n, "series: `sst` has $(length(s["sst"])) values, `tx` has $n")
        for k in ("an", "high", "dates")
            haskey(s, k) || (s[k] = k == "dates" ? Date[] : Float64[])
            _need(isempty(s[k]) || length(s[k]) == n, "series: `$k` has $(length(s[k])) values, `tx` has $n")
        end
        n == 0 || (secs["series"] = s)
    end
    if map !== nothing
        m = _plain(map)
        for k in ("field", "lon", "lat", "colorrange"); _need(haskey(m, k), "the map needs `$k`"); end
        _need(ndims(m["field"]) == 2, "map: `field` must be a matrix")
        _need(size(m["field"]) == (length(m["lon"]), length(m["lat"])), "map: `field` is $(size(m["field"])), the grid is $(length(m["lon"])) × $(length(m["lat"]))")
        _need(length(m["colorrange"]) == 2 && all(isfinite, m["colorrange"]), "map: `colorrange` must be two finite numbers")
        secs["map"] = m
    end
    _need(haskey(secs, "series") || haskey(secs, "map"), "nothing to export: there is neither a series nor a map yet")
    if selection !== nothing
        sel = _plain(selection); isempty(sel) || (secs["selection"] = sel)
    end
    if polygon !== nothing
        p = _plain(polygon)
        _need(haskey(p, "verts") && haskey(p, "closed"), "the polygon needs `verts` and `closed`")
        v = p["verts"]
        _need(all(e -> length(e) == 2 && all(isfinite, e), v), "polygon: the vertices must be finite (lon, lat) pairs")
        _need(!p["closed"] || length(v) >= 3, "polygon: a closed polygon needs 3 or more vertices")
        p["verts"] = Float64[v[i][j] for i in eachindex(v), j in 1:2]       # n × 2: lon, lat
        isempty(v) || (secs["polygon"] = p)
    end
    cursor === nothing || (secs["cursor"] = _plain(cursor))
    display === nothing || (secs["display"] = _plain(display))
    md = _plain(meta)
    md["schema_version"] = SNAPSHOT_SCHEMA
    md["created"] = string(created)
    md["contents"] = sort!(collect(keys(secs)))
    secs["meta"] = md
    return secs
end

"""
    write_snapshot(file, snap, jld2) -> file

Writes `snap` (from `build_snapshot`) with `jld2` (the JLD2 module, passed in so this layer has no dependency on it): one
top-level entry per section. The data go to a temporary file next to `file` and are moved into place when complete, so a
failed write leaves no partial file and an older file of the same name stays as it was.
"""
function write_snapshot(file, snap::AbstractDict, jld2)
    dir = dirname(abspath(file))
    isdir(dir) || throw(ArgumentError("the folder $(dir) does not exist"))
    tmp = joinpath(dir, ".tmp_" * basename(file))
    try
        jld2.jldsave(tmp; (Symbol(k) => v for (k, v) in snap)...)
        mv(tmp, file; force = true)
    catch
        rm(tmp; force = true)
        rethrow()
    end
    return file
end

"""
    snapshot_name(series_tag, map_variable, map_date) -> String

The file name `oisst_data_<series>_<field>_<date>.jld2`; empty parts are left out (see `export_slug`).
"""
snapshot_name(series_tag, map_variable, map_date) = export_slug("oisst_data", series_tag, map_variable, map_date) * ".jld2"

"""
    dashboard_name(map_variable, map_date, series_tag; clean = false) -> String

The file name of a dashboard PNG: `oisst_dashboard_<field>_<date>_<series>.png` as displayed (controls included), and
`oisst_dashboard_clean_<field>_<date>_<series>.png` for the clean one (controls hidden). The two never collide. Empty parts are
left out (see `export_slug`).
"""
dashboard_name(map_variable, map_date, series_tag; clean = false) =
    export_slug("oisst_dashboard", clean ? "clean" : "", map_variable, map_date, series_tag) * ".png"

# ---- Activity log ----------------------------------------------------------------------------------
#
# What happened in this session, newest first: exports (done or failed), warnings, refusals, data and source changes. Plain
# values only, kept in memory by the caller. It is NOT part of a data snapshot: `build_snapshot` takes named sections only and
# refuses anything that is not plain data, so an entry cannot reach a file by accident (tested).

const ACTIVITY_CAP = 50                                  # the oldest entry is dropped beyond this
const ACTIVITY_SEVERITIES = (:info, :warning, :refusal)
const ACTIVITY_MAX_CHARS = 300

struct ActivityEntry
    time::DateTime
    severity::Symbol
    message::String
end

# One line, no trailing "  |  " separator (status messages end with one), at most ACTIVITY_MAX_CHARS characters.
function _activity_clean(message)
    s = replace(strip(string(message)), r"\s+" => " ")
    s = replace(s, r"\s*\|\s*$" => "")
    return length(s) > ACTIVITY_MAX_CHARS ? first(s, ACTIVITY_MAX_CHARS - 1) * "…" : String(s)
end

"""
    activity_add(log, severity, message; time = Dates.now(), cap = ACTIVITY_CAP, dedupe = false) -> Vector{ActivityEntry}

A new log with the entry in front (newest first) and at most `cap` entries (the oldest are dropped); `log` is not changed, so an
Observable holding it notifies. `severity` is `:info`, `:warning` or `:refusal`. An empty message adds nothing, and with
`dedupe = true` neither does a message equal (same severity, same cleaned text) to the newest entry, so a failure that repeats on
every try does not fill the log.
"""
function activity_add(log::AbstractVector{ActivityEntry}, severity::Symbol, message; time = Dates.now(), cap = ACTIVITY_CAP, dedupe = false)
    severity in ACTIVITY_SEVERITIES || throw(ArgumentError("unknown activity severity $(repr(severity)); use one of $(ACTIVITY_SEVERITIES)"))
    cap >= 1 || throw(ArgumentError("the cap must be at least 1"))
    msg = _activity_clean(message)
    (isempty(msg) || (dedupe && !isempty(log) && first(log).severity === severity && first(log).message == msg)) &&
        return collect(ActivityEntry, Iterators.take(log, cap))
    out = ActivityEntry[ActivityEntry(time, severity, msg)]
    append!(out, Iterators.take(log, cap - 1))
    return out
end

# ---- Activity events ----------------------------------------------------------------------------------

"""
    poly_log_event(prev_closed, closed, nverts) -> Union{Nothing,String}

What to write to the activity log when the polygon's `closed` flag is written: `"Polygon closed: N vertices"` when it goes from open to closed,
`"Polygon reopened or cleared"` when it goes from closed to open, and `nothing` when the value did not change (the polygon editing code writes the flag on every
edit, and an Observable notifies on equal values, so adding a vertex, a refused Close, or clearing an unclosed polygon must say nothing). `nverts` is the number of vertices at that moment.
"""
poly_log_event(prev_closed::Bool, closed::Bool, nverts::Integer) =
    closed == prev_closed ? nothing : closed ? "Polygon closed: $nverts vertices" : "Polygon reopened or cleared"

"""
    missing_days_text(n) -> String

The count of missing days for the series sentence: `""` for none, `" (1 missing day)"`, `" (N missing days)"`.
"""
missing_days_text(n::Integer; words = unit_words(Day(1))) = n <= 0 ? "" : n == 1 ? " (1 missing $(words.one))" : " ($n missing $(words.many))"

"""
    native_unavailable_text(mode, reason; path_chars = 40) -> String

The startup activity entry (info) for a session without the native Zarr series. In demo mode (`mode == "demo"`: there is never a store) it is
`"Native series: not used in demo mode"`, with no temporary folder in it. Otherwise `"Native series unavailable: <reason>"` with every long path in the reason
clipped (`clip_paths_in`), or `"no Zarr store"` when there is no reason.
"""
native_unavailable_text(mode, reason; path_chars::Integer = 40) = string(mode) == "demo" ? "Native series: not used in demo mode" :
    "Native series unavailable: " * (isempty(strip(String(reason))) ? "no Zarr store" : clip_paths_in(reason, path_chars))

# ---- Text windows: the Details and Activity groups ---------------------------------------------------------------
#
# A group body shows a fixed number of lines and an offset into the full text (the ▲ ▼ buttons change the offset). The text is wrapped here, to a number of
# characters, so that the number of lines is known and no label wraps by itself. All plain functions; the widget is `add_scroll_text!` in explorer_makie.jl.

"Characters per line of a text window: 44 fits the 258 px label at font size 9 for prose (4.1 px per character), digits (5.0) and capitals (5.5); only a line of `W` overflows."
const TEXT_WIDTH_CHARS = 44

"""
    clip_path(path, maxchars) -> String

`path` unchanged when it has at most `maxchars` characters, else exactly `maxchars` characters: the start, `…`, and the end (twice as much of the end as of the
start, since the file or folder name is at the end). Apply `tilde_path` first.
"""
function clip_path(path, maxchars::Integer)
    maxchars >= 1 || throw(ArgumentError("maxchars must be at least 1"))
    s = String(path)
    length(s) <= maxchars && return s
    keep = maxchars - 1; head = keep ÷ 3
    return first(s, head) * "…" * last(s, keep - head)
end

"`text` with every word that contains a `/` and is longer than `maxchars` clipped by `clip_path`: a message that mentions a folder never carries it whole."
clip_paths_in(text, maxchars::Integer) = replace(String(text), r"\S+" => w -> occursin('/', w) && length(w) > maxchars ? clip_path(w, maxchars) : String(w))

"""
    wrap_lines(text, width) -> Vector{String}

`text` as lines of at most `width` characters. Existing line breaks stay (an empty line stays an empty line); inside a paragraph the line is broken at
spaces (runs of spaces become one), and a word longer than `width` is cut into pieces of `width` characters (the rest goes on with the next words).
"""
function wrap_lines(text, width::Integer)
    width >= 1 || throw(ArgumentError("width must be at least 1"))
    out = String[]
    for par in split(String(text), '\n')
        line = ""
        for word in split(par, ' '; keepempty = false)
            chars = collect(word)
            while length(chars) > width
                isempty(line) || (push!(out, line); line = "")
                push!(out, String(chars[1:width])); chars = chars[width+1:end]
            end
            w = String(chars)
            if isempty(line)
                line = w
            elseif length(line) + 1 + length(w) <= width
                line = line * " " * w
            else
                push!(out, line); line = w
            end
        end
        (isempty(line) && !isempty(strip(par))) || push!(out, line)
    end
    return out
end

"""
    window_lines(lines, offset, n) -> (; visible, offset, above, below)

The `n` lines of `lines` that start `offset` lines from the top, with `offset` clamped to `0:max(0, length(lines) - n)` (so a stale offset after the text got
shorter is harmless). `above` and `below` count the lines hidden above and below the window.
"""
function window_lines(lines::AbstractVector, offset::Integer, n::Integer)
    n >= 1 || throw(ArgumentError("the window needs at least one line"))
    off = clamp(offset, 0, max(0, length(lines) - n))
    vis = String[String(l) for l in lines[off+1:min(length(lines), off + n)]]
    return (visible = vis, offset = off, above = off, below = max(0, length(lines) - off - n))
end

"The hint next to the ▲ ▼ buttons: how many lines are hidden above and below the window (`\"\"` when nothing is hidden)."
scroll_hint(above::Integer, below::Integer) =
    above > 0 && below > 0 ? "$above above, $below below" : above > 0 ? "$above more above" : below > 0 ? "$below more below" : ""

const _ACTIVITY_TAG = Dict(:info => "info", :warning => "warn", :refusal => "refused")

"""
    activity_lines(log; width = TEXT_WIDTH_CHARS, maxlines = 3) -> Vector{String}

The whole activity log as lines for a text window, newest first (all entries, at most `ACTIVITY_CAP`). Each entry is `HH:MM info|warn|refused message`,
wrapped to `width` characters (continuation lines are indented by two spaces) and cut to `maxlines` lines, the last one ending with `…`. An empty log says so.
"""
function activity_lines(log::AbstractVector{ActivityEntry}; width::Integer = TEXT_WIDTH_CHARS, maxlines::Integer = 3)
    isempty(log) && return ["No events yet."]
    out = String[]
    for e in log
        w = wrap_lines(string(Dates.format(e.time, "HH:MM"), " ", _ACTIVITY_TAG[e.severity], " ", e.message), width - 2)
        if length(w) > maxlines
            w = w[1:maxlines]; l = w[end]
            w[end] = (length(l) > width - 3 ? first(l, width - 3) : l) * "…"
        end
        append!(out, [i == 1 ? l : "  " * l for (i, l) in enumerate(w)])
    end
    return out
end

# ---- Text measured in pixels ----------------------------------------------------------------------------------------
#
# The character counts above (44 per line) are an estimate for the worst case, so ordinary text used only two thirds of the window. These functions use the
# advance widths of Helvetica (the default font of Makie, TeX Gyre Heros, has the same ones; a browser's Helvetica or Arial too), in 1/1000 em, so a line can be
# filled to the pixel width of its label. An unlisted character counts 600. The width is raised by 3 percent, so a font a little wider than Helvetica still fits.

const _HELV = let d = Dict{Char,Int}()
    for (w, cs) in ((278, " !,./:;[\\]ift"), (222, "ijl"), (191, "'"), (260, "|"), (333, "()-`r"), (334, "{}"), (355, "\""), (389, "*"), (400, "°"),
                    (469, "^"), (500, "Jckvxyzs"), (556, "#\$?_0123456789abdeghnopquL–é"), (584, "+<=>~"), (611, "FTZ"), (667, "ABEKPSVXY&"),
                    (722, "CDHNRUw"), (778, "GOQ"), (833, "Mm"), (889, "%"), (944, "W"), (1000, "…"), (1015, "@"))
        for c in cs; d[c] = w; end
    end
    d
end
const _WIDTH_MARGIN = 1.03

"Width in pixels of the text of a label of font size `fs` (about 3 percent more than Helvetica's, so a slightly wider font still fits)."
text_width(s, fs) = Float64(fs) * sum((get(_HELV, c, 600) for c in String(s)); init = 0) / 1000 * _WIDTH_MARGIN

"Pixel width of the text lines of the Details and Activity windows (the label is 258 px wide, 6 px are kept free) and their font size."
const TEXT_PX = 252
const TEXT_FS = 9

"""
    wrap_px(text, maxpx, fs = TEXT_FS) -> Vector{String}

Like `wrap_lines`, but a line is as long as `maxpx` pixels allow (`text_width`, font size `fs`) instead of a number of characters: existing line breaks stay, a line is
broken at spaces, and a word wider than `maxpx` is cut into the longest pieces that fit (one character at least).
"""
function wrap_px(text, maxpx::Real, fs::Real = TEXT_FS)
    maxpx > 0 || throw(ArgumentError("maxpx must be positive"))
    out = String[]
    for par in split(String(text), '\n')
        line = ""
        for word in split(par, ' '; keepempty = false)
            chars = collect(word)
            while length(chars) > 1 && text_width(String(chars), fs) > maxpx
                isempty(line) || (push!(out, line); line = "")
                k = 1
                while k < length(chars) && text_width(String(chars[1:k+1]), fs) <= maxpx; k += 1; end
                push!(out, String(chars[1:k])); chars = chars[k+1:end]
            end
            w = String(chars)
            if isempty(line)
                line = w
            elseif text_width(line * " " * w, fs) <= maxpx
                line = line * " " * w
            else
                push!(out, line); line = w
            end
        end
        (isempty(line) && !isempty(strip(par))) || push!(out, line)
    end
    return out
end

"""
    activity_lines_px(log; maxpx = TEXT_PX, fs = TEXT_FS, maxlines = 3) -> Vector{String}

`activity_lines` with the line length in pixels: the same lines (time, tag, message; the next lines of an entry indented by two spaces; at most `maxlines` per
entry, the last one ending in "…" when the message is longer), each as wide as `maxpx` allows.
"""
function activity_lines_px(log::AbstractVector{ActivityEntry}; maxpx::Real = TEXT_PX, fs::Real = TEXT_FS, maxlines::Integer = 3)
    isempty(log) && return ["No events yet."]
    indent = text_width("  ", fs)
    out = String[]
    for e in log
        w = wrap_px(string(Dates.format(e.time, "HH:MM"), " ", _ACTIVITY_TAG[e.severity], " ", e.message), maxpx - indent, fs)
        if length(w) > maxlines
            w = w[1:maxlines]; l = w[end]
            while !isempty(l) && text_width(l * "…", fs) > maxpx - indent; l = l[1:prevind(l, lastindex(l))]; end
            w[end] = l * "…"
        end
        append!(out, [i == 1 ? l : "  " * l for (i, l) in enumerate(w)])
    end
    return out
end

"""
    ylabel_short(text) -> String

The abbreviated form of a y label, for a panel too short for the whole name: "Daily-clim." for "Daily-climatology" and the word "mean" left out of the reference
period. The names `NAME_*` stay whole everywhere else (the series title, Details, the files); this is only for the one line beside the axis. A text with nothing to
abbreviate is returned as it is.
"""
ylabel_short(text) = replace(String(text), "Daily-climatology" => "Daily-clim.", "1992–2011 mean" => "1992–2011")

"""
    ylabel_fit(text, avail; fs_max = 16, fs_min = 10) -> (text, fontsize)

The y label of a panel `avail` pixels high. `text` has its two rows separated by a line break. The label goes on ONE line (the break turned into a space) at the
largest font size from `fs_max` down to `fs_min` that fits; if the whole name does not fit even at `fs_min`, the abbreviated form (`ylabel_short`) is tried the same way;
if that does not fit either, the two rows are kept and the largest size at which the wider row fits is used (`fs_min` when even that is too wide).
"""
function ylabel_fit(text, avail::Real; fs_max::Integer = 16, fs_min::Integer = 10)
    two = String(text); one = replace(two, "\n" => " ")
    for cand in unique((one, ylabel_short(one))), fs in fs_max:-1:fs_min
        text_width(cand, fs) <= avail && return (text = cand, fontsize = fs)
    end
    rows = split(two, '\n')
    for fs in fs_max:-1:fs_min
        maximum(text_width(r, fs) for r in rows) <= avail && return (text = two, fontsize = fs)
    end
    return (text = two, fontsize = fs_min)
end

"""
    refusal_transition(prev_reason, reason) -> (log::Bool, new_reason)

Decides when a refused request is written to the activity log: once per reason, not once per request. `prev_reason` is the reason of the refusal in
force (`nothing` = none) and `reason` the one of the request just made (`nothing` = the request was served, which ends the refusal state). Returns
whether to log, and the reason to keep. The status line is a separate matter: it follows every request.
"""
refusal_transition(prev_reason, reason) = reason === nothing ? (false, nothing) : (prev_reason !== reason, reason)

"""
    cursor_readout(cursor_date, map_date) -> String

The text of the "Cursor:" box in the series panel: the date under the slider handle, and, whenever the map on screen is of another day (while the
handle is dragged, after a refusal, after a failed read), "(map shows <date>)". With no map yet it says "(no map yet)".
"""
cursor_readout(cursor_date, map_date) = map_date === nothing ? "Cursor: $(cursor_date)  (no map yet)" :
    cursor_date == map_date ? "Cursor: $(cursor_date)" : "Cursor: $(cursor_date)  (map shows $(map_date))"

# ---- Series title and in-plot insert ---------------------------------------------------------------------------

"""
    series_title(shown, kind) -> String

The title of the series panel: the quantity it draws (`series_quantity(shown)`, the four fixed names, never shortened) and, in parentheses, the source of
the numbers: `(Zarr)` for a native cell and for a polygon (both read from the Zarr store), `(box table)` for the 10°×10° box mean of the coarse table.
`shown` is `:anom`, `:sst` or `:both`; `kind` is `:native`, `:polygon`, `:box`, or `:none` (no series: the quantity alone). The place is not in the title
but in the insert (`series_insert`).
"""
function series_title(shown, kind)
    q = series_quantity(shown)
    kind === :none && return q
    tag = kind in (:native, :polygon) ? "Zarr" : kind === :box ? "box table" :
          throw(ArgumentError("unknown series kind $(repr(kind)); use :native, :polygon, :box or :none"))
    return string(q, " (", tag, ")")
end

"""
    lonlat_label(lon, lat; digits = 3) -> String

`154.875°W, 25.125°N`: the longitude wrapped to -180...180, both with `digits` decimals. The one formatter of the series insert and of the "Point selected" activity entry.
"""
lonlat_label(lon, lat; digits = 3) = string(lon_label(lon; digits), ", ", lat_label(lat; digits))

# "a–b°E" for two labels with the same hemisphere letter, else "a–b" with both letters; one label when they are equal.
function _range_label(a, b, label; digits = 3)
    la, lb = label(a; digits), label(b; digits)
    la == lb && return la
    return last(la) == last(lb) && last(la) in ('E', 'W', 'N', 'S') ? string(chop(la; tail = 2), "–", lb) : string(la, "–", lb)
end

"""
    series_insert(kind, info) -> String

The one-line description of where the series is, for the small text box inside the series panel (under the "Cursor:" box). Longitudes are wrapped to
-180...180 with three decimals, as in the Location box. `kind` and `info`:

- `:native`: `info = (lon, lat)`, the cell centre → `Cell 154.875°W, 25.125°N`.
- `:polygon`: `info = (cells, lon = (first, last), lat = (first, last))`, the extremes of the cell centres → `Polygon area, 6 cells, 159.875–158.875°W, 20.125–21.125°N`.
- `:box`: `info = (lon, lat)`, the centre of the box (see `box_centre`) → `10×10° box near selected point, centre 155°W, 25°N`.
- `:none`: `""` (the box is hidden).
"""
function series_insert(kind, info)
    ll = lonlat_label
    kind === :none && return ""
    kind === :native && return string("Cell ", ll(info.lon, info.lat))
    kind === :box && return string("10×10° box near selected point, centre ", ll(info.lon, info.lat))
    kind === :polygon && return string("Polygon area, ", info.cells, info.cells == 1 ? " cell, " : " cells, ",
        _range_label(info.lon[1], info.lon[2], lon_label), ", ", _range_label(info.lat[1], info.lat[2], lat_label))
    throw(ArgumentError("unknown series kind $(repr(kind)); use :native, :polygon, :box or :none"))
end

"""
    box_centre(box) -> Union{Nothing,NamedTuple}

`(lon, lat)` of the centre of a 10° box outline as the adapter returns it (a closed path of `(lon, lat)` points, the corners 1 and 3 opposite), or
`nothing` for an empty outline. For a box series the adapter's `xy` is the requested point, not the centre.
"""
box_centre(box) = length(box) >= 3 ? (lon = (box[1][1] + box[3][1]) / 2, lat = (box[1][2] + box[3][2]) / 2) : nothing


# ---- Details panel text ----------------------------------------------------------------------------

"""
    details_text(; mode, oisst_path_env, input_path, zarr_dir, zarr_coverage, map_source, series_source, series_range, nday, map_variable,
                 map_date, polygon_vertices, polygon_closed, series, output_dir, output_note, last_export, provenance, path_chars = 40) -> String

The text of the *Details* group (wrapped and shown in a scrolling window by the figure): the current provenance and settings, one fact per line
(`Label: value`), built only from plain values so that it can be tested without a figure. It describes the state now, not what happened (that is the activity
log). Nothing in it comes from, or goes to, a snapshot. Every path is written with `~` and clipped to `path_chars` characters in the middle (`clip_path`), also
inside the message `output_note`.

- `mode`: `"local"` or `"demo"` (`oisst_source.mode`); `oisst_path_env`: `ENV["OISST_PATH"]` ("" when not set); `input_path`: the folder in use.
- `zarr_dir`: the native Zarr folder, or `nothing`; both folders are read only, and the text says so. `zarr_coverage`: `(first, last)` dates of the store's time
  axis, or `nothing`; it is written after the folder ("covers <first> to <last>"). The reason why there is no store is in the startup entry of the activity log, not here.
- `map_source`: the source the map on screen was read from, `"Zarr store"`, `"NetCDF files"` or `""` (no map yet, the line is left out). The sources
  are strict, so this is the only one that was read. Under Zarr, and only while the map shows the monthly-climatology anomaly (`map_variable == "anom_recompute"`), the line adds
  that this anomaly is the Zarr SST minus the monthly climatology file, and that the provided anomaly is only in the NetCDF files.
- `series_source`: `"native 0.25° cell"`, `"10° box mean"`, ... or `""`; `series_range`: `nothing` (full record) or `(first, last)`; `nday`: running mean.
- `map_variable`, `map_date`: the field and day on the map (the selected date); `polygon_vertices` / `polygon_closed`: the polygon being drawn.
- `series`: the short sentence that says what the series panel draws (quantity, place, running mean, missing days); `output_dir` / `output_note`
  ("ENV OISST_EXPLORER_OUTPUT", "default", or a refusal); `last_export`: the path of the last successful export, of which only the file name is shown, or `""`.
"""
function details_text(; mode = "", oisst_path_env = "", input_path = "", zarr_dir = nothing, zarr_coverage = nothing, map_source = "",
                      series_source = "", series_range = nothing,
                      nday = 1, map_variable = "", map_date = nothing, polygon_vertices = 0, polygon_closed = false, series = "",
                      output_dir = "", output_note = "", last_export = "", provenance = "", path_chars = 40, words = unit_words(Day(1)))
    P(p) = clip_path(tilde_path(p), path_chars)
    L = String[]
    src = mode == "local" ? "local OISST files (read only)" : mode == "demo" ? "temporary demo files, short_demo (a few recent days)" : "none"
    push!(L, "Data source: " * src)
    push!(L, "OISST_PATH: " * (isempty(oisst_path_env) ? "not set" : "set, " * P(oisst_path_env) * " (read only)") *
             (!isempty(input_path) && input_path != oisst_path_env ? "; in use: " * P(input_path) : ""))
    push!(L, "Native Zarr store: " * (zarr_dir === nothing || isempty(zarr_dir) ?
             "not available" : P(zarr_dir) * " (read only)") *
             (zarr_coverage === nothing ? "" : "; covers " * string(zarr_coverage[1]) * " to " * string(zarr_coverage[2])))
    rng = series_range === nothing ? "full record" : string(series_range[1], " to ", series_range[2])
    push!(L, "Time series: " * (isempty(series_source) ? "none yet" : series_source) * "; " * rng)
    push!(L, "Running mean: " * (nday > 1 ? "$nday $(words.many)" : "off ($(words.adjective) values)"))
    push!(L, "Map date: " * (map_date === nothing ? "no map yet" : string(map_date)) *
             (isempty(map_variable) ? "" : ", " * quantity_name(map_variable)))
    isempty(map_source) || push!(L, "Map: " * map_source *
             (map_source == "Zarr store" && map_variable == "anom_recompute" ? " (monthly-climatology anomaly = Zarr SST minus the monthly climatology file; the provided anomaly is NetCDF only)" : ""))
    push!(L, "Polygon: " * (polygon_vertices == 0 ? "none" : (polygon_closed ? "closed" : "open") * ", $polygon_vertices " *
             (polygon_vertices == 1 ? "vertex" : "vertices")))
    push!(L, "Output folder: " * (isempty(output_dir) ? "not set" : P(output_dir)) * (isempty(output_note) ? "" : " (" * clip_paths_in(output_note, path_chars) * ")"))
    push!(L, "Last export: " * (isempty(last_export) ? "none yet" : clip_path(basename(last_export), path_chars)))
    isempty(series) || push!(L, "Series: " * series)
    isempty(provenance) || push!(L, "Provenance: " * provenance)
    return join(L, "\n")
end

"""
    dates_for_series(tx, candidates) -> Vector{Date}

The dates of a series given only as decimal years `tx` (year + (dayofyear - 1) / daysinyear(year)): the first of the `candidates` (vectors
of dates) that has the same length and reproduces every `tx` value, else an empty vector. A guess is never made.
"""
function dates_for_series(tx, candidates)
    for c in candidates
        length(c) == length(tx) && all(i -> abs(decimal_year(c[i]) - tx[i]) < 1e-9, eachindex(tx)) && return collect(Date, c)
    end
    return Date[]
end

# ---- Map interaction modes --------------------------------------------------------------------------

# One mode at a time: `:none`, `:point` (Select point) or `:polygon` (Draw polygon). Each mode button toggles its
# own mode, and switching to one switches the other off. Outside a mode a map click does nothing.
toggle_mode(current::Symbol, which::Symbol) = current === which ? :none : which

# What a left click on the map means in the current mode: `:add_vertex`, `:propose_point` or `:nothing`.
click_action(mode::Symbol) = mode === :polygon ? :add_vertex : mode === :point ? :propose_point : :nothing

# A clicked map position (x = display longitude, any range; y = latitude) becomes the proposed location, in the display
# frame: longitude in [centre - 180, centre + 180), latitude kept inside ±89 (the OISST grid has no cells at the poles). The ring is drawn
# there, and selecting the location converts it to the data longitude (display_to_data).
propose_point(p; centre = FRAME_CENTRE) = (data_to_display(p[1]; centre), clamp(p[2], -89.0, 89.0))

const POINT_HINT = "Select point: click the map first, then Accept (or type a location and press Go)."

# Accept with the pending proposals (empty or one point): `(:select, lon, lat)` or `(:hint, message)`.
accept_point(pending) =
    isempty(pending) ? (:hint, POINT_HINT) : (:select, pending[1][1], pending[1][2])

# ---- Contour overlay label --------------------------------------------------------------------------

fmt_level(v) = string(round(v; digits = 3))

"""
    contour_xlabel(entries; base = "longitude")

`entries` is an iterable of `(name, level, color, info)`; `level === nothing` means the overlay is off. The label is
`base` alone when every overlay is off, else `base | contours: name level °C (color)info, ...`, so the picture
explains itself. `info` is "" or a short note such as " – outside this day's range".
"""
function contour_xlabel(entries; base = "longitude")
    parts = String[]
    for (name, level, color, info) in entries
        level === nothing || push!(parts, "$name $(fmt_level(level)) °C ($color)$info")
    end
    return isempty(parts) ? base : base * "   |   contours: " * join(parts, ", ")
end

# ---- Colours of the marks drawn on the map ---------------------------------------------------------------
#
# The contour lines and the polygon outline are drawn over a colormap, so one fixed colour cannot be read on every part of every colormap.
# The colour is chosen from a short list of named colours by its contrast (WCAG: (L1 + 0.05) / (L2 + 0.05), L the relative luminance) with
# the colours the mark lies over: the colormap near the contour's level when the map shows that same field, else the whole colormap. The
# score of a colour is a low quantile of the contrasts (a few extreme colours of the colormap do not decide), and the best one wins.

_srgb_lin(c) = c <= 0.03928 ? c / 12.92 : ((c + 0.055) / 1.055)^2.4

"""
    relative_luminance(r, g, b) -> Float64

WCAG relative luminance of an sRGB colour (components 0...1): 0 for black, 1 for white.
"""
relative_luminance(r, g, b) = 0.2126 * _srgb_lin(Float64(r)) + 0.7152 * _srgb_lin(Float64(g)) + 0.0722 * _srgb_lin(Float64(b))

"    contrast_ratio(l1, l2) -> Float64\n\nWCAG contrast ratio of two relative luminances, 1 (same) to 21 (black on white)."
contrast_ratio(l1, l2) = (max(l1, l2) + 0.05) / (min(l1, l2) + 0.05)

"The colours a mark may take, as `(name, relative luminance)`; the name is a plain colour name, so it can be said in a label."
const MARK_CANDIDATES = ((:black, 0.0), (:white, 1.0), (:yellow, 0.9278), (:cyan, 0.7874), (:magenta, 0.2848))

"""
    pick_mark_color(background; candidates = MARK_CANDIDATES, exclude = (), q = 0.2) -> Symbol

The candidate whose contrast with the `background` luminances is best, scored by the quantile `q` of its contrasts (the lowest values
count most, but the few extreme ones do not). The first of equal scores wins. Names in `exclude` are not used (so two marks can differ);
if that leaves nothing, the list is used whole. An empty `background` gives the first candidate.
"""
function pick_mark_color(background; candidates = MARK_CANDIDATES, exclude = (), q = 0.2)
    c = filter(x -> !(x[1] in exclude), collect(candidates))
    isempty(c) && (c = collect(candidates))
    isempty(background) && return c[1][1]
    score(l) = (r = sort!([contrast_ratio(l, b) for b in background]); r[clamp(ceil(Int, q * length(r)), 1, length(r))])
    best = argmax([score(x[2]) for x in c])
    return c[best][1]
end

"""
    colormap_background(lums, colorrange, level; width = 0.15) -> Vector{Float64}

The luminances (`lums`: one per colormap entry, in colormap order) a contour at `level` lies over, when the map shows the same field: the entries
within `width` (a fraction of the colormap) of the position of `level` in `colorrange`. When the level is `nothing`, outside the range, or the range
is empty, the whole colormap (the mark may lie anywhere on it).
"""
function colormap_background(lums, colorrange, level; width = 0.15)
    n = length(lums)
    (level === nothing || n < 2) && return collect(Float64, lums)
    lo, hi = Float64(colorrange[1]), Float64(colorrange[2])
    t = (Float64(level) - lo) / (hi - lo)
    (isfinite(t) && 0 <= t <= 1) || return collect(Float64, lums)
    sel = [Float64(lums[i]) for i in 1:n if abs((i - 1) / (n - 1) - t) <= width]
    return isempty(sel) ? collect(Float64, lums) : sel
end

"""
    mark_colors(lums, colorrange; anom_level = nothing, anom_same = false, sst_level = nothing, sst_same = false) -> (anom, sst, polygon)

The colours (names from `MARK_CANDIDATES`) of the anomaly contour, the SST contour and the polygon outline for a colormap with luminances `lums` and the
map's `colorrange`. A contour is judged over the colormap near its level when the map shows the same kind of field (`anom_same`, `sst_same`), else over the
whole colormap. The SST contour never takes the anomaly contour's colour (both are drawn together), whether or not the anomaly contour is on, so a colour
does not change when the other contour is switched. The polygon is judged over the whole colormap.
"""
function mark_colors(lums, colorrange; anom_level = nothing, anom_same = false, sst_level = nothing, sst_same = false)
    anom = pick_mark_color(anom_same ? colormap_background(lums, colorrange, anom_level) : lums)
    sst = pick_mark_color(sst_same ? colormap_background(lums, colorrange, sst_level) : lums; exclude = (anom,))
    return (anom = anom, sst = sst, polygon = pick_mark_color(lums))
end

# ---- Names of the plotted quantities, and the provenance line -----------------------------------------
#
# Four distinct quantities, four fixed names: no label may use one ambiguous "SST anomaly" for two of them.
#   map variable "sst"            -> NAME_SST
#   map variable "anom"           -> NAME_ANOM_PROVIDED   (the anomaly variable stored in the NOAA OISST file)
#   map variable "anom_recompute" -> NAME_ANOM_MONTHLY    (SST minus the monthly 1992-2011 climatology, computed by the app)
#   series anomaly                -> NAME_ANOM_DAILY      (SST minus the 1992-2011 calendar-day mean of the cell or polygon)

const NAME_SST = "Sea-surface temperature"
const NAME_ANOM_PROVIDED = "OISST anomaly (provided)"
const NAME_ANOM_MONTHLY = "Monthly-climatology anomaly"
const NAME_ANOM_DAILY = "Daily-climatology anomaly"

"""
    quantity_name(variable) -> String

The name of the map field `variable` (`"sst"`, `"anom"` or `"anom_recompute"`).
"""
quantity_name(variable) = variable == "sst" ? NAME_SST : variable == "anom" ? NAME_ANOM_PROVIDED :
    variable == "anom_recompute" ? NAME_ANOM_MONTHLY : throw(ArgumentError("unknown map variable \"$variable\""))

"""
    quantity_definition(variable) -> String

One short phrase that says how the quantity is made. `variable` is a map variable (as for `quantity_name`) or `"series_anomaly"`
(the anomaly of the time series, `NAME_ANOM_DAILY`).
"""
quantity_definition(variable) = variable == "sst" ? "daily SST" :
    variable == "anom" ? "the anomaly variable stored in the OISST file" :
    variable == "anom_recompute" ? "SST minus the 1992–2011 monthly climatology (interpolated in time between the middles of the months)" :
    variable == "series_anomaly" ? "SST minus the 1992–2011 calendar-day mean of the same cell or polygon" :
    throw(ArgumentError("unknown quantity \"$variable\""))

"""
    map_title(variable, date) -> String

The map title: the quantity name and the day, nothing else ("Monthly-climatology anomaly, 2026-12-04"). The source and the
definition are in the provenance line.
"""
map_title(variable, date) = quantity_name(variable) * ", " * string(date)

"""
    series_quantity(shown) -> String

The name of what the series panel draws: `shown` is `:anom` (`NAME_ANOM_DAILY`), `:sst` (`NAME_SST`) or `:both`.
"""
series_quantity(shown) = shown === :anom ? NAME_ANOM_DAILY : shown === :sst ? NAME_SST :
    shown === :both ? NAME_ANOM_DAILY * " and " * lowercase(NAME_SST[1:1]) * NAME_SST[2:end] :
    throw(ArgumentError("unknown series display $shown"))

"""
    provenance_text(; mode = "", map_variable = "", map_source = "", map_date = nothing, series = "", series_shown = nothing,
                    reference = "1992–2011", version = "", centre = FRAME_CENTRE) -> String

The provenance text (the Details group, the snapshot's `meta`): where the data come from and how each plotted quantity is made, as short facts
joined by "  |  ". Empty facts are left out. `mode` is "local" or "demo" (or ""), `map_source` and `series` are plain
descriptions ("Zarr store", "native 0.25° cell"), `series_shown` is `:anom`, `:sst`, `:both` or `nothing` (no series yet),
`version` the Climatology.jl version text. The display frame (centre and edge) is always named.
"""
function provenance_text(; mode = "", map_variable = "", map_source = "", map_date = nothing, series = "", series_shown = nothing,
                         reference = "1992–2011", version = "", centre = FRAME_CENTRE)
    parts = String[]
    mode == "local" && push!(parts, "Data: local OISST files (read only)")
    mode == "demo" && push!(parts, "Data: temporary demo files (a few recent days)")
    if !isempty(map_variable)
        m = "Map: " * quantity_name(map_variable) * " = " * quantity_definition(map_variable)
        isempty(map_source) || (m *= ", from " * map_source)
        push!(parts, m)
    end
    if series_shown !== nothing
        s = series_shown === :sst ? "Series: " * NAME_SST :
            "Series: " * NAME_ANOM_DAILY * " = " * quantity_definition("series_anomaly") *
            (series_shown === :both ? ", and " * lowercase(NAME_SST) : "")
        isempty(series) || (s *= "; " * series)
        push!(parts, s)
    end
    isempty(reference) || push!(parts, "Reference period $reference")
    push!(parts, "Map centred on $(lon_label(centre)), edge at $(edge_label(centre))")
    isempty(version) || push!(parts, version)
    return join(parts, "  |  ")
end

# ---- Probability density of a sample ---------------------------------------------------------------------

"""
    value_density(x; classes = nothing, bandwidth = nothing, min_bandwidth = 0.01, pad = 4, maxgrid = 4000)
        -> (; y, density, parts, n, bandwidth, status)

Gaussian kernel density estimate of the finite values of `x` (NaN, missing and Inf are dropped, with their class flag).
`density` is a probability density in 1/(unit of `x`) on the regular grid `y`: its integral over `y` is 1 (up to the
kernel tails beyond 5 bandwidths). It is not a probability, a count or a frequency.

- **Bandwidth.** `bandwidth` if given, else Silverman's rule `0.9 * min(sd, IQR / 1.34) * n^(-1/5)` (the standard
  deviation alone when the IQR is 0), never below `min_bandwidth` (same unit as `x`). A constant or one-value sample
  therefore gives a narrow peak of that width and not an error.
- **Grid.** From `min - pad*h` to `max + pad*h`, with a step of at most `h/4` (at most `maxgrid` points). The kernel
  is applied to values spread linearly over the two neighbouring grid points (linear binning), truncated at 5 `h`.
- **Classes.** `classes` is a Bool vector like `x` (true = red / at or above the threshold). Then `parts` is
  `(high = ..., low = ...)` (true and false): each class's kernel sum divided by the *total* count, so the two parts add up to
  `density` exactly (each is weighted by its share of the valid samples, with one common bandwidth). `parts` is
  `nothing` without `classes`.
- **No data.** `status` is `:empty` (no finite value): `y`, `density` are empty, `n` is 0. Otherwise `:ok`.
"""
function value_density(x::AbstractVector; classes = nothing, bandwidth = nothing, min_bandwidth = 0.01, pad = 4, maxgrid = 4000)
    classes === nothing || length(classes) == length(x) || throw(ArgumentError("classes must have the length of x"))
    keep = [v !== missing && v !== nothing && isfinite(v) for v in x]
    xs = Float64[Float64(v) for v in x[keep]]
    cs = classes === nothing ? nothing : Bool[Bool(c) for c in classes[keep]]
    n = length(xs)
    n == 0 && return (; y = Float64[], density = Float64[], parts = nothing, n = 0, bandwidth = NaN, status = :empty)
    h = if bandwidth !== nothing
        Float64(bandwidth)
    elseif n == 1
        0.0
    else
        srt = sort(xs); mu = sum(xs) / n; sd = sqrt(sum(abs2, xs .- mu) / (n - 1))
        q(p) = (t = 1 + p * (n - 1); i = floor(Int, t); i >= n ? srt[n] : srt[i] + (t - i) * (srt[i+1] - srt[i]))   # linear interpolation
        iqr = q(0.75) - q(0.25)
        0.9 * (iqr > 0 ? min(sd, iqr / 1.34) : sd) * n^(-0.2)
    end
    (isfinite(h) && h > 0) || (h = 0.0)
    h = max(h, Float64(min_bandwidth))
    lo, hi = extrema(xs); lo -= pad * h; hi += pad * h
    ng = clamp(ceil(Int, (hi - lo) / (h / 4)) + 1, 16, maxgrid)
    dy = (hi - lo) / (ng - 1); y = collect(range(lo, hi; length = ng))
    # counts per class (linear binning), then the truncated Gaussian kernel
    cnt = [zeros(ng), zeros(ng)]   # [class true, class false] (everything goes to the second without classes)
    for (k, v) in enumerate(xs)
        t = (v - lo) / dy; i = min(floor(Int, t), ng - 2); f = t - i
        c = cs !== nothing && cs[k] ? cnt[1] : cnt[2]
        c[i+1] += 1 - f; c[i+2] += f
    end
    m = ceil(Int, 5h / dy); w = [exp(-0.5 * (j * dy / h)^2) / (h * sqrt(2pi)) for j in -m:m]
    function smooth(c)
        d = zeros(ng)
        for i in 1:ng
            c[i] == 0 && continue
            for j in max(1, i - m):min(ng, i + m); d[j] += c[i] * w[j-i+m+1]; end
        end
        d ./ n
    end
    dt, df = smooth(cnt[1]), smooth(cnt[2])
    density = dt .+ df
    return (; y, density, parts = cs === nothing ? nothing : (; high = dt, low = df), n, bandwidth = h, status = :ok)
end

"""
    density_bands(vals, hot = nothing; kw...) -> (; status, n, y, total, low, classed, share_high, xmax, bandwidth)

The density panel's data for the values `vals` (raw daily values, NaN allowed) and, optionally, the per-day class `hot`
(true = red, at or above the threshold). `total` is the density of all valid values (`value_density`), `low` the blue part
of it, so the red part lies between `low` and `total` and the two add up to `total`. Without `hot`, `classed` is false and
`low` is zero (one neutral curve). `share_high` is the fraction of valid values that are red (NaN without `hot`), `xmax` the
largest density. No valid value: `status === :empty`, `n == 0` and empty vectors. Extra keywords go to `value_density`.
"""
function density_bands(vals, hot = nothing; maxgrid = 600, kw...)
    d = value_density(vals; classes = hot, maxgrid = maxgrid, kw...)
    d.status === :empty && return (; status = :empty, n = 0, y = Float64[], total = Float64[], low = Float64[], classed = false,
                                   share_high = NaN, xmax = 0.0, bandwidth = NaN)
    classed = d.parts !== nothing
    ok = [v !== missing && v !== nothing && isfinite(v) for v in vals]
    share = classed ? count(hot[ok]) / d.n : NaN
    return (; status = :ok, n = d.n, y = d.y, total = d.density, low = classed ? d.parts.low : zeros(length(d.y)),
            classed, share_high = share, xmax = maximum(d.density), bandwidth = d.bandwidth)
end

"""
    band_outline(y, lower, upper) -> Vector{NTuple{2,Float64}}

The closed polygon of the area between the curves `x = lower(y)` and `x = upper(y)` (points `(x, y)`): up along `lower`, back
along `upper`. For a horizontal density, `y` is the value axis and the curves are densities.
"""
band_outline(y, lower, upper) = vcat([(Float64(lower[i]), Float64(y[i])) for i in eachindex(y)],
                                     [(Float64(upper[i]), Float64(y[i])) for i in reverse(eachindex(y))])

"""
    density_title(field = "") -> String

One short line for the narrow density panel: "Density" alone, or "Density: <field>" when `field` is not empty. The panel is
too narrow for a long quantity name (e.g. `NAME_ANOM_DAILY`); that name goes first in `density_note`'s `extra` instead.
"""
density_title(field = "") = isempty(field) ? "Density" : "Density: " * field

"""
    density_note(smooth_text, range_text, n; share = nothing, extra = "") -> String

The details of the density panel, one short line per fact: `extra` (e.g. "left axis"), `smooth_text` ("daily values" or "120-day
running mean"), the date range, then the number of valid values and, when classes are shown, the share of red days. Empty parts are left
out; `n == 0` says "no valid data".
"""
function density_note(smooth_text, range_text, n; share = nothing, extra = "", words = unit_words(Day(1)))
    cnt = n == 0 ? "no valid data" : "$n valid $(words.many)" * (share === nothing || isnan(share) ? "" : "; red " * string(round(100 * share; digits = 1)) * " %")
    return join(filter(!isempty, [extra, smooth_text, range_text, cnt]), "\n")
end

end # module
