# Makie-facing helpers shared by the interactive explorers: no data access, no dataset knowledge.
# Needs a Makie backend loaded in the caller (WGLMakie or CairoMakie); Makie itself is taken from the including module (`..Makie`).
module ExplorerMakie

import ..Makie   # the caller's `using WGLMakie` / `using CairoMakie` brings Makie into scope; neither backend is imported here
using ..Makie
using ..ExplorerCore   # the rules (modes, polygon); explorer_core.jl must be included before this file

export blocks_of, block_visible, set_block_visible!, with_controls_hidden, save_dashboard, block_rect, save_cropped, save_video,
       add_contour_overlays!, OverlayFields, update_overlay!, reorder_overlays!, add_selection_tools!, in_container, add_geo_frame!, add_inset_text!, add_scroll_text!, log_polygon_events!, commit_on_blur!

# A Label has its own `visible`; every other block only has `blockscene`.
set_block_visible!(b, v) = b isa Makie.Label ? (b.visible[] = v) : (b.blockscene.visible[] = v)
block_visible(b) = b isa Makie.Label ? b.visible[] : b.blockscene.visible[]

# All blocks in a GridLayout, nested layouts included. A single block (not a layout) gives a list of itself, so a block placed
# straight in the figure can be passed wherever a control grid is.
function blocks_of(gl::Makie.GridLayout)
    out = Any[]
    for e in gl.content
        c = e.content
        c isa Makie.GridLayout ? append!(out, blocks_of(c)) : push!(out, c)
    end
    out
end
blocks_of(b) = Any[b]

"""
    with_controls_hidden(f, fig, grids; cols = ())

Call `f()` with every block of the control `grids` (a tuple of GridLayouts) hidden and the figure columns `cols`
set to `Fixed(0)`, so the rest of the figure takes the space. Whatever `f` does, even if it throws, each block gets
back exactly the visibility it had and the columns their previous sizes. Returns the value of `f()`.
"""
function with_controls_hidden(f, fig, grids; cols = ())
    blocks = reduce(vcat, (blocks_of(g) for g in grids); init = Any[])
    before = [(b, block_visible(b)) for b in blocks]
    sizes = [fig.layout.colsizes[c] for c in cols]
    try
        foreach(b -> set_block_visible!(b, false), blocks)
        foreach(c -> Makie.colsize!(fig.layout, c, Makie.Fixed(0)), cols)
        return f()
    finally
        for (c, w) in zip(cols, sizes); Makie.colsize!(fig.layout, c, w); end
        for (b, v) in before; set_block_visible!(b, v); end
    end
end

"""
    save_dashboard(file, fig; clean = false, grids = (), cols = (), saver = Makie.save) -> file

Save the whole figure. By default it is saved as displayed, controls included, and nothing is hidden or moved, so there is
nothing to restore. With `clean = true` the blocks of the control `grids` are hidden and the figure columns `cols` set to
zero width while `saver` runs (see `with_controls_hidden`, which puts everything back, also when `saver` throws). `saver(file, fig)` can be
replaced in tests.
"""
function save_dashboard(file, fig; clean = false, grids = (), cols = (), saver = Makie.save)
    clean ? with_controls_hidden(() -> saver(file, fig), fig, grids; cols = cols) : saver(file, fig)
    return file
end

"""
    block_rect(blocks) -> (x0, y0, x1, y1)

The smallest rectangle, in figure units with the origin at the bottom left, that holds every block of `blocks` with
its tick labels, axis labels and title (the layout's protrusions). A block that is hidden still has a rectangle.
"""
function block_rect(blocks)
    x0 = y0 = Inf; x1 = y1 = -Inf
    for b in blocks
        bb = b.layoutobservables.computedbbox[]; p = b.layoutobservables.protrusions[]
        x0 = min(x0, bb.origin[1] - p.left); x1 = max(x1, bb.origin[1] + bb.widths[1] + p.right)
        y0 = min(y0, bb.origin[2] - p.bottom); y1 = max(y1, bb.origin[2] + bb.widths[2] + p.top)
    end
    return (x0, y0, x1, y1)
end

"""
    save_cropped(file, fig, blocks; pad = 6, renderer = Makie.colorbuffer, saver = Makie.save) -> file

Render `fig` once and save only the part of the image that holds `blocks` (see `block_rect`), widened by `pad` figure
units. Nothing in the figure is hidden, moved or resized, so there is nothing to restore if rendering or saving fails
(the error is passed on). The image is cut with its own scale (a WGLMakie render is larger than the figure, about 1.7
pixels per unit in a browser), never with the figure's size in units. This only works for blocks that do not overlap
what should be left out; the notebook's map and series areas do not. `renderer(fig)` must return a matrix of pixels and
`saver(file, pixels)` writes it; both can be replaced in tests.
"""
function save_cropped(file, fig, blocks; pad = 6, renderer = Makie.colorbuffer, saver = Makie.save)
    img = renderer(fig)
    rows, cols = ExplorerCore.crop_ranges(block_rect(blocks), Tuple(size(fig.scene)), size(img); pad = pad)
    saver(file, img[rows, cols])
    return file
end

"""
    save_video(file, fig, blocks, nframes, set_frame!; framerate = 5, pad = 6, crf = 20, renderer = Makie.colorbuffer, ffmpeg = Makie.FFMPEG_jll.ffmpeg()) -> file

An MP4 (H.264, yuv420p, no sound) of the part of `fig` that holds `blocks` (see `save_cropped`), one frame per call of `set_frame!(k)` for `k = 1:nframes`:
`set_frame!` changes the figure (the day on the map), then the figure is rendered with `renderer(fig)` and the frame cut as in `save_cropped`. The crop is
decided on the first frame; a later frame of another size is an error. Odd widths and heights lose their last pixel (yuv420p needs even sizes). The frames are
piped to ffmpeg (the one in Makie's `FFMPEG_jll`, no other dependency) and nothing is kept in memory but the current frame. Any error, also ffmpeg's, removes
the partial file and is passed on; the figure is only changed by `set_frame!`.
"""
function save_video(file, fig, blocks, nframes, set_frame!; framerate = 5, pad = 6, crf = 20, renderer = Makie.colorbuffer, ffmpeg = Makie.FFMPEG_jll.ffmpeg())
    nframes >= 1 || throw(ArgumentError("a video needs at least one frame"))
    proc = nothing; rows = cols = nothing; buf = nothing
    try
        for k in 1:nframes
            set_frame!(k)
            img = renderer(fig)
            if rows === nothing
                r, c = ExplorerCore.crop_ranges(block_rect(blocks), Tuple(size(fig.scene)), size(img); pad = pad)
                rows = first(r):(first(r) + 2 * (length(r) ÷ 2) - 1); cols = first(c):(first(c) + 2 * (length(c) ÷ 2) - 1)
                (isempty(rows) || isempty(cols)) && error("the part of the figure to record is empty")
                buf = Array{UInt8}(undef, 3, length(cols), length(rows))
                cmd = `$ffmpeg -y -loglevel error -f rawvideo -pixel_format rgb24 -s:v $(length(cols))x$(length(rows)) -framerate $(framerate) -i pipe:0
                       -c:v libx264 -pix_fmt yuv420p -crf $(crf) -preset medium -an $file`
                proc = open(pipeline(cmd; stdout = devnull, stderr = devnull), "w")
            end
            (size(img, 1) >= last(rows) && size(img, 2) >= last(cols)) || error("frame $(k) has another size than the first one")
            for (j, y) in enumerate(rows), (i, x) in enumerate(cols)
                p = img[y, x]
                buf[1, i, j] = reinterpret(UInt8, Makie.N0f8(Makie.red(p))); buf[2, i, j] = reinterpret(UInt8, Makie.N0f8(Makie.green(p))); buf[3, i, j] = reinterpret(UInt8, Makie.N0f8(Makie.blue(p)))
            end
            write(proc, buf)        # rows from the top: the order of rgb24 raw video
        end
        close(proc.in); wait(proc)
        success(proc) || error("ffmpeg failed (exit code $(proc.exitcode))")
        return file
    catch
        try; proc === nothing || (close(proc.in); wait(proc)); catch; end
        rm(file; force = true)
        rethrow()
    end
end

# ---- The figure in a container of its own -------------------------------------------------------------

"""
    in_container(fig; width = "100%", min_width = "650px", height = size(fig.scene)[2]) -> Bonito.App (WGLMakie) or `fig` itself (CairoMakie)

The figure inside a block `div` with an explicit CSS `width` (and the figure's own height), for display in a notebook. Only this
figure follows the width of that `div` (`resize_to = (:parent, nothing)`; the height stays), the global WGLMakie settings are not
touched. `min_width` is the narrowest the layout stays clean at (the notebook figure overlaps below about 650 px); a narrower column then scrolls
sideways instead of squeezing it. The `div` has an explicit width because a canvas that follows its parent gets no size when the parent has none (the
notebook output cell showed nothing with the global setting). `fig` is not copied: the App renders the same figure, so everything
that updates it keeps working. Bonito is reached through WGLMakie, not imported, so the notebook environment does not change.
"""
function in_container(fig; width = "100%", min_width = "650px", height = size(fig.scene)[2])
    backend = Makie.current_backend()
    (backend isa Module && nameof(backend) === :WGLMakie) || return fig   # static backends (CairoMakie) have no container
    B = backend.Bonito
    return B.App() do session
        wc = backend.WithConfig(fig; resize_to = (:parent, nothing))
        B.DOM.div(wc; style = "display: block; box-sizing: border-box; width: $(width); min-width: $(min_width); height: $(height)px;")
    end
end

# ---- Small text boxes inside a plot -------------------------------------------------------------------

"""
    add_inset_text!(ax, text; row = 1, after = nothing, gap = 6, fs = 10, char_w = 6.0, empty_hides = true, margin = 8) -> (box, text, shown, background, label)

A one-line text box in the top left corner of the axis `ax`, on a translucent light background, drawn over the data (the pixel-space plots are lifted
in z, which is the "translation trick": a plot in `ax.scene` would otherwise be hidden by the lines). `text` is an Observable{String}; the box follows
it in place and follows the axis size, so nothing is rebuilt. `row` is the line: 1 is the first line under the top edge, 2 the one below it, and so on
(20 px apart). With `after` (the result of an earlier call) the box sits on the same line, `gap` pixels to the right of that box, and moves when its
text changes (an empty text there takes no room). The box is `char_w` pixels per character plus 12; the glyphs are not measured (the estimate is conservative, and
the same under every backend). The text is clipped to the room the axis leaves: at most `(axis width - box left edge - margin - 12) / char_w` characters, the longer
ones cut in the middle with `…` (`ExplorerCore.clip_path`: a third of the budget from the start, the rest from the end), so a box never passes the right edge of the
axis, whatever the text or the axis width. `shown` is the Observable of what is drawn (`text` itself when it fits). With `empty_hides` an empty text hides the box. `min_chars` keeps the box at least that wide, so a box whose text changes length does not move the boxes after it.
Used for the "Cursor:" readout and the series insert of the notebook.
"""
function add_inset_text!(ax, text; row = 1, after = nothing, gap = 6, fs = 10, char_w = 6.0, empty_hides = true, margin = 8, min_chars = 0)
    x0 = after === nothing ? Observable(8.0f0) :
         lift((b, t) -> isempty(t) ? b.origin[1] : b.origin[1] + b.widths[1] + Float32(gap), after.box, after.text)
    shown = lift(text, ax.scene.viewport, x0) do t, vp, x
        budget = floor(Int, (vp.widths[1] - x - margin - 12) / char_w)
        length(t) <= max(budget, 1) ? t : ExplorerCore.clip_path(t, max(budget, 1))
    end
    box = lift(shown, ax.scene.viewport, x0) do t, vp, x
        w = Float32(char_w) * max(length(t), min_chars) + 12; Rect2f(x, vp.widths[2] - 6 - 20 * row, w, 18)
    end
    pos = lift(r -> Point2f(r.origin[1] + 6, r.origin[2] + 9), box)
    vis = empty_hides ? lift(!isempty, text) : Observable(true)
    bg = Makie.poly!(ax.scene, box; color = (:white, 0.85), strokecolor = :gray70, strokewidth = 0.5, space = :pixel, inspectable = false, visible = vis)
    label = Makie.text!(ax.scene, pos; text = shown, fontsize = fs, color = :black, align = (:left, :center), space = :pixel, inspectable = false, visible = vis)
    Makie.translate!(bg, 0, 0, 100); Makie.translate!(label, 0, 0, 101)
    return (box = box, text = text, shown = shown, background = bg, label = label)
end

# ---- Text boxes: Enter or leaving the box commits -----------------------------------------------------------------

"""
    commit_on_blur!(fig, tb, apply!)

Makes a `Textbox` commit when it is left. Enter already commits (the `stored_string` listener of the caller); a click elsewhere only defocuses the box and leaves the
typed text where it is. Here, when the box loses the focus with a `displayed_string` that is not its `stored_string`, `apply!(text)` is called with that text. Escape
puts the stored text back first, so leaving by Escape cancels. `apply!` is the same function Enter uses; it decides whether the text is valid and writes the box
back (`displayed_string` and `stored_string` both) to the value in use, so a bad text never stays in the box. After Enter the two strings are equal, so nothing is applied twice.
"""
function commit_on_blur!(fig, tb, apply!)
    Makie.on(Makie.events(fig).keyboardbutton, priority = 80) do ev
        if tb.focused[] && ev.action == Makie.Keyboard.press && ev.key == Makie.Keyboard.escape
            tb.displayed_string[] = something(tb.stored_string[], "")
        end
        return Makie.Consume(false)
    end
    Makie.on(tb.focused) do f
        f && return nothing
        d = tb.displayed_string[]
        (d === nothing || d == something(tb.stored_string[], "")) || apply!(d)
        return nothing
    end
    return tb
end

# ---- Scrolling text window (the Details and Activity groups) -------------------------------------------------

"""
    add_scroll_text!(grid, lines; row = 1, nlines = 18, width = 258, fs = 9, line_h = 10.5, step = nlines ÷ 2, offset = Observable(0)) -> NamedTuple

A window of `nlines` lines of text in `grid[row, 1:3]` and, under it in row `row + 1`, a 16 px strip with the buttons ▲ ▼ and a hint of how many lines are hidden
(`ExplorerCore.scroll_hint`). `lines` is an Observable of the whole text, already wrapped (`wrap_lines`, so that the number of lines is known and the label does not
wrap by itself: `word_wrap` is off); the window shows `nlines` of them from `offset` (an Observable{Int}, the line at the top, counted from 0). The buttons move the
offset by `step` lines; a new text keeps the offset, clamped to what the text allows (`window_lines`), so a shorter text never leaves the window empty. Everything
updates in place, nothing is rebuilt. The caller sets the row heights (`rowsize!`): `height` below for the text row and 16 for the strip. Wheel scrolling is not
added (it would compete with the page scroll and the map zoom). Returns `(label, up, down, hint, offset, window, height)` where `window` is the Observable of the
`window_lines` result and `height` the pixel height of the text row.
"""
function add_scroll_text!(grid, lines::Makie.Observable; row = 1, nlines = 18, width = 258, fs = 9, line_h = 10.5, step = nlines ÷ 2, offset = Makie.Observable(0))
    height = ceil(Int, nlines * line_h)
    win = Makie.lift((l, o) -> ExplorerCore.window_lines(l, o, nlines), lines, offset)
    Makie.on(w -> (w.offset == offset[] || (offset[] = w.offset); nothing), win)
    # The text is padded with empty lines to the window height: a Label with `valign = :top` still draws a short text at the bottom of a taller box.
    label = Makie.Label(grid[row, 1:3], Makie.lift(w -> join(vcat(w.visible, fill("", max(0, nlines - length(w.visible)))), "\n"), win); fontsize = fs, halign = :left, valign = :top, justification = :left,
        word_wrap = false, tellwidth = false, tellheight = false, width = width, height = height)
    strip = Makie.GridLayout(grid[row + 1, 1:3]; halign = :left, tellwidth = false)
    up = Makie.Button(strip[1, 1]; label = "▲", fontsize = fs, height = 16, width = 24, padding = (2, 2, 0, 0))
    down = Makie.Button(strip[1, 2]; label = "▼", fontsize = fs, height = 16, width = 24, padding = (2, 2, 0, 0))
    hint = Makie.Label(strip[1, 3], Makie.lift(w -> ExplorerCore.scroll_hint(w.above, w.below), win); fontsize = fs, halign = :left, valign = :center,
        tellwidth = false, tellheight = false, width = 200, height = 16, color = :gray40)
    Makie.colgap!(strip, 4)
    Makie.on(_ -> (offset[] = ExplorerCore.window_lines(lines[], offset[] - step, nlines).offset), up.clicks)
    Makie.on(_ -> (offset[] = ExplorerCore.window_lines(lines[], offset[] + step, nlines).offset), down.clicks)
    return (label = label, up = up, down = down, hint = hint, offset = offset, window = win, height = height)
end

"""
    log_polygon_events!(poly_closed, poly_verts, log) -> Ref{Bool}

Writes the polygon's close and reopen events to the activity log: `log(:info, text)` with the text of `ExplorerCore.poly_log_event`. Only `poly_closed` is observed,
not `poly_verts`, and the previous value is kept in the returned `Ref`, so vertices added, a refused Close, and clearing an unclosed polygon log nothing. (Undo of a closed
polygon writes `poly_closed` before `poly_verts`, so the vertex count in a "closed" entry is the one at the moment of closing.)
"""
function log_polygon_events!(poly_closed, poly_verts, log)
    prev = Ref(poly_closed[])
    Makie.on(poly_closed) do c
        ev = ExplorerCore.poly_log_event(prev[], c, length(poly_verts[]))
        prev[] = c
        ev === nothing || log(:info, ev)
        return nothing
    end
    return prev
end

# ---- Geographic frame: ticks and grid lines ---------------------------------------------------------

"""
    add_geo_frame!(ax; grid_color = (:black, 0.25), grid_width = 0.6) -> plot

Longitude and latitude ticks for a map axis in the display frame (ExplorerCore: `lon_ticks`, `lat_ticks`, labels wrapped to
-180...180), recomputed from the visible limits, so they follow zoom and pan. The axis' own grid lines are drawn under the
map and so are hidden by it; instead the grid is a line plot over the map at exactly the tick positions. The plot ignores
mouse picking, and the caller's own plots (marker, polygon) are added after it, so they stay on top.
"""
function add_geo_frame!(ax; grid_color = (:black, 0.25), grid_width = 0.6)
    ax.xticks = ExplorerCore.lon_ticks
    ax.yticks = ExplorerCore.lat_ticks
    ax.xgridvisible = false; ax.ygridvisible = false
    segs = lift(ax.finallimits) do r
        x0, y0 = r.origin; x1, y1 = r.origin .+ r.widths
        xs = ExplorerCore.lon_ticks(x0, x1)[1]; ys = ExplorerCore.lat_ticks(y0, y1)[1]
        pts = Point2f[]
        for x in xs; push!(pts, Point2f(x, y0), Point2f(x, y1)); end
        for y in ys; push!(pts, Point2f(x0, y), Point2f(x1, y)); end
        pts
    end
    return Makie.linesegments!(ax, segs; color = grid_color, linewidth = grid_width, inspectable = false)
end

# ---- Fixed-value contour overlays --------------------------------------------------------------------

"""
    add_contour_overlays!(ax, lon, lat, specs) -> Vector

One contour plot per `(kind, color)` in `specs`, drawn on `ax` over the grid `lon` x `lat` (`lon` may be an Observable: the
columns then follow it when the map is re-centred, see `reorder_overlays!`). `color` is a colour or an Observable of one (the app changes it with
the colormap, see `ExplorerCore.pick_mark_color`); the halo follows it. Each
overlay is a NamedTuple `(kind, z, levels, visible, color)` of Observables. The data starts as an all-NaN grid and the plot
starts hidden; both change only through `update_overlay!`.

Each line has a wider, translucent halo of the opposite colour (`halo_color`) drawn under it, so it stays readable on a
dark and on a light part of any colormap (a plain black or white line disappears on part of every colormap).
"""
function add_contour_overlays!(ax, lon, lat, specs)
    return map(specs) do (kind, col)
        color = col isa Makie.Observable ? col : Observable{Any}(col)
        o = (kind = kind, z = Observable(fill(NaN32, length(Makie.to_value(lon)), length(lat))), levels = Observable([0.0f0]),
             visible = Observable(false), color = color)
        halo = Makie.lift(c -> (halo_color(c), 0.55), color)
        Makie.contour!(ax, lon, lat, o.z; levels = o.levels, color = halo, linewidth = 3.5, visible = o.visible,
                       inspectable = false)
        Makie.contour!(ax, lon, lat, o.z; levels = o.levels, color = color, linewidth = 1.5, visible = o.visible, inspectable = false)
        o
    end
end

"The halo colour for a contour colour: white under a dark line, black under a light one."
halo_color(col) = (c = Makie.to_color(col); 0.299 * c.r + 0.587 * c.g + 0.114 * c.b > 0.5 ? :black : :white)

"""
    OverlayFields(kinds; maxfields = 8)

Small cache of the fields behind the overlays (so changing a level, or revisiting a key, reads nothing again) and a
record of which key each overlay's `z` currently holds. At most `maxfields` fields are kept (the cache is emptied
when it is full).
"""
struct OverlayFields
    cache::Dict{Any,Matrix{Float32}}
    loaded::Dict{Symbol,Any}
    maxfields::Int
end
OverlayFields(kinds; maxfields = 8) = OverlayFields(Dict{Any,Matrix{Float32}}(), Dict{Symbol,Any}(k => nothing for k in kinds), maxfields)

"""
    reorder_overlays!(of, overlays, f)

Apply `f` to the field of every overlay (`overlays` from `add_contour_overlays!`) and empty the cache of `of`: the columns of the plotted
fields change order when the map is re-centred. Which key each overlay shows is kept (it is the same day and source), so nothing is read again;
the cached fields are in the old order and are dropped.
"""
function reorder_overlays!(of::OverlayFields, overlays, f)
    empty!(of.cache)
    for o in overlays
        o.z[] = f(o.z[])
    end
    return of
end

"""
    update_overlay!(of, o, level, info, key, fetch) -> Union{Nothing,Exception}

Bring overlay `o` (from `add_contour_overlays!`) to `level` for the data identified by `key` (any comparable value,
for example `(day, source)`). `fetch(kind, key)` reads a field and is called only when needed. `info` is an
Observable that receives "" or a short note. Level `nothing` hides the overlay and releases its field. A level change
alone reuses the data already held. Returns `nothing`, or the exception when `fetch` failed (the overlay is then
hidden and the caller decides what to tell the user).
"""
function update_overlay!(of::OverlayFields, o, level, info, key, fetch)
    if level === nothing
        o.visible[] = false; info[] = ""
        if of.loaded[o.kind] !== nothing   # release the field when the overlay is switched Off
            o.z[] = fill(NaN32, size(o.z[])); of.loaded[o.kind] = nothing
        end
        return nothing
    end
    try
        if of.loaded[o.kind] != key        # a new key; a level change alone reuses the data
            o.z[] = get!(of.cache, (key, o.kind)) do
                length(of.cache) >= of.maxfields && empty!(of.cache)
                fetch(o.kind, key)
            end
            of.loaded[o.kind] = key
        end
        o.levels[] = Float32[level]
        v = filter(!isnan, o.z[])
        info[] = isempty(v) || !(minimum(v) <= level <= maximum(v)) ? " – outside this day's range" : ""
        o.visible[] = true
    catch e
        o.visible[] = false; of.loaded[o.kind] = nothing
        info[] = " – could not be read"
        return e
    end
    return nothing
end

# ---- Point selection and polygon drawing ------------------------------------------------------------

const POLY_COLOR = :magenta

"""
    add_selection_tools!(fig, ax, grid; status, on_accept, fs = 10, hgt = 18) -> NamedTuple

Map selection tools on the axis `ax` of `fig`, with their controls in rows 1-3 of the GridLayout `grid` (row 1:
Select point + Accept; row 2: Draw polygon + Close + Undo + Clear; row 3: a small polygon note). The caller sets the
row heights.

One mode is active at a time (`:none`, `:point`, `:polygon`; the rules are in ExplorerCore). A left click on the map
does nothing outside a mode. In point mode a click only *proposes* a location (a ring on the map, `pending_xy`);
Accept calls `on_accept(lon, lat)` and clears the proposal, or writes a hint to the Observable `status` when
nothing is proposed. In polygon mode a click adds a vertex (map = display coordinates, `centre - 180 ... centre + 180` degE, see ExplorerCore's display frame;
`centre` is a number or an Observable, so the tools follow a map that is re-centred).

Returns `(mode, pending_xy, poly_verts, poly_closed, poly_note, grid)`: the first five are Observables, `grid` is the 3 x 3 grid of the buttons (its column 3 is free for the caller's own controls). Reacting to a proposal (for
instance showing it in a location box) is up to the caller: listen to `pending_xy`, where empty means "no
proposal" (also after Accept or when the mode is left).
"""
function add_selection_tools!(fig, ax, grid; status, on_accept, fs = 10, hgt = 18, centre = ExplorerCore.FRAME_CENTRE, show = Observable(true), color = POLY_COLOR)
    centre_obs = centre isa Makie.Observable ? centre : Observable(Float64(centre))   # the centre of the map: a number, or an Observable that can change
    mode = Observable(:none)
    pending_xy = Observable(Point2f[])
    poly_verts = Observable(Point2f[]); poly_closed = Observable(false); poly_note = Observable("")
    poly_state() = ExplorerCore.PolyState(poly_verts[], poly_closed[], poly_note[])
    function poly_set!(st)   # write only what changed, so listeners (the lines and markers) fire as before
        poly_note[] = st.note; poly_closed[] = st.closed
        st.verts == poly_verts[] || (poly_verts[] = st.verts)
        return nothing
    end
    # Plots: the polygon (the closed path repeats the first vertex for display only), its vertices, the pending ring
    poly_path = lift(poly_verts, poly_closed) do v, c
        c && length(v) >= 3 ? vcat(v, v[1:1]) : copy(v)
    end
    # The outline is dashed, in `color` (a colour or an Observable of one: the app picks it from the colormap), over a wider solid halo of the opposite
    # light or dark colour, so it reads on every part of the map. The marks follow `show` (an Observable{Bool}), except while a drawing mode is
    # on: the polygon and the proposed point are then always shown, so nobody draws blind.
    pcolor = color isa Makie.Observable ? color : Observable{Any}(color)
    marks = Makie.lift((sh, m) -> sh || m !== :none, show, mode)
    Makie.lines!(ax, poly_path; color = Makie.lift(c -> (halo_color(c), 0.7), pcolor), linewidth = 4.5, visible = marks, inspectable = false)
    Makie.lines!(ax, poly_path; color = pcolor, linewidth = 2, linestyle = :dash, visible = marks, inspectable = false)
    Makie.scatter!(ax, poly_verts; marker = :rect, color = pcolor, markersize = 7, strokecolor = Makie.lift(halo_color, pcolor), strokewidth = 1, visible = marks, inspectable = false)
    Makie.scatter!(ax, pending_xy; marker = :circle, color = :transparent, strokecolor = :black, strokewidth = 2, markersize = 14, visible = marks, inspectable = false)
    # Controls, in one grid of 3 rows and 3 columns (84, 56 and 110 px wide, 18 px high, 260 px in all; the third column is left free for the caller, which puts the
    # Location box at [1, 3] and the Polygon series button at [2, 3]):   Select point | Accept | (Location)
    #                                                                     Draw polygon | Close  | (Polygon series)
    #                                                                     Undo         | Clear  |
    btn(g, label, w) = Makie.Button(g; label = label, fontsize = fs, height = hgt, width = w, padding = (2, 2, 2, 2))
    tg = Makie.GridLayout(grid[1, 1:3]; halign = :left, tellwidth = false)
    pt_btn = btn(tg[1, 1], "Select point", 84); pt_accept_btn = btn(tg[1, 2], "Accept", 56)
    poly_btn = btn(tg[2, 1], "Draw polygon", 84); poly_close_btn = btn(tg[2, 2], "Close", 56)
    poly_undo_btn = btn(tg[3, 1], "Undo", 84); poly_clear_btn = btn(tg[3, 2], "Clear", 56)
    for (c, w) in enumerate((84, 56)); Makie.colsize!(tg, c, Makie.Fixed(w)); end    # (column 3 is sized by the caller, when it puts something there)
    for r in 1:3; Makie.rowsize!(tg, r, Makie.Fixed(hgt)); end
    Makie.colgap!(tg, 5); Makie.rowgap!(tg, 2)
    note_text = lift((v, c, n, ce) -> ExplorerCore.poly_text(ExplorerCore.PolyState(v, c, n); centre = ce), poly_verts, poly_closed, poly_note, centre_obs)
    Makie.Label(grid[2, 1:3], note_text; fontsize = 9, halign = :left, justification = :left, tellwidth = false)
    # Modes: the buttons toggle; the active mode's button reads "Click map…" and is coloured
    on(_ -> (mode[] = ExplorerCore.toggle_mode(mode[], :polygon)), poly_btn.clicks)
    on(_ -> (mode[] = ExplorerCore.toggle_mode(mode[], :point)), pt_btn.clicks)
    on(mode) do m
        poly_btn.label[] = m === :polygon ? "Click map…" : "Draw polygon"
        poly_btn.buttoncolor[] = m === :polygon ? RGBf(1.0, 0.8, 0.9) : RGBf(0.94, 0.94, 0.94)
        pt_btn.label[] = m === :point ? "Click map…" : "Select point"
        pt_btn.buttoncolor[] = m === :point ? RGBf(0.8, 0.9, 1.0) : RGBf(0.94, 0.94, 0.94)
        m !== :point && !isempty(pending_xy[]) && (pending_xy[] = Point2f[])   # leaving point mode drops a proposal
    end
    # Polygon editing and point acceptance
    on(_ -> poly_set!(ExplorerCore.poly_close(poly_state())), poly_close_btn.clicks)
    on(_ -> poly_set!(ExplorerCore.poly_undo(poly_state())), poly_undo_btn.clicks)
    on(_ -> poly_set!(ExplorerCore.poly_clear(poly_state())), poly_clear_btn.clicks)
    on(pt_accept_btn.clicks) do _
        r = ExplorerCore.accept_point(pending_xy[])
        if r[1] === :hint
            status[] = r[2]
        else
            pending_xy[] = Point2f[]
            on_accept(r[2], r[3])
        end
        return nothing
    end
    # Left clicks on the map; other buttons (the caller's right-click reset, ...) are not touched
    on(Makie.events(fig).mousebutton, priority = 2) do event
        if event.button == Makie.Mouse.left && event.action == Makie.Mouse.press && Makie.is_mouseinside(ax.scene)
            p = Makie.mouseposition(ax)   # data coordinates
            act = ExplorerCore.click_action(mode[])
            if act === :add_vertex
                poly_set!(ExplorerCore.poly_add(poly_state(), Point2f(p[1], p[2])))
            elseif act === :propose_point
                lon, lat = ExplorerCore.propose_point(p; centre = centre_obs[])
                pending_xy[] = [Point2f(lon, lat)]
            end
        end
        return nothing
    end
    return (mode = mode, pending_xy = pending_xy, poly_verts = poly_verts, poly_closed = poly_closed, poly_note = poly_note, grid = tg)
end

end # module
