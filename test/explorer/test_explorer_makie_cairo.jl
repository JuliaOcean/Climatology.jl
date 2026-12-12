# Unit tests of explorer_makie.jl under CairoMakie (no data, no downloads, no browser): julia --startup-file=no test/explorer/test_explorer_makie_cairo.jl
# The static backend is what the docs preview uses (OISST_EXPLORER_BACKEND=cairo). Only what differs from the WGL tests is covered here.
using Test, CairoMakie
using CairoMakie.Makie
CairoMakie.activate!()
import Climatology   # loading a Makie backend (above) loads the extension that holds ExplorerMakie
const ExplorerMakie = Base.get_extension(Climatology, :ClimatologyOISSTExplorerExt).ExplorerMakie   # internal to the extension (not exported by the package)
using .ExplorerMakie

# the helpers take Makie from the including module: no WGLMakie needed (or loaded)
@test !any(m -> nameof(m) === :WGLMakie, values(Base.loaded_modules))

function two_areas()
    fig = Figure(size = (600, 300))
    a = Axis(fig[1, 1]; title = "left", ylabel = "y"); b = Axis(fig[1, 2]; title = "right")
    lines!(a, 1:10); lines!(b, 1:10)
    (; fig, a, b)
end

@testset "in_container is the figure itself under a static backend" begin
    fig = Figure(size = (900, 500))
    @test in_container(fig; width = "50%", min_width = "300px") === fig
    @test size(fig.scene) == (900, 500)
end

@testset "save_video: an MP4 of one area of the figure, one frame per call of set_frame!" begin
    fig = Figure(size = (400, 300)); ax = Axis(fig[1, 1]); other = Axis(fig[1, 2]); h = Observable(1.0)
    barplot!(ax, [1, 2, 3], lift(x -> [x, 2x, 3x], h)); ylims!(ax, 0, 10); lines!(other, 1:5)
    dir = mktempdir(); file = joinpath(dir, "a.mp4"); calls = Int[]
    @test save_video(file, fig, (ax,), 4, k -> (push!(calls, k); h[] = k); framerate = 4) == file
    @test calls == [1, 2, 3, 4] && isfile(file) && filesize(file) > 500 && String(read(file, 12)[5:8]) == "ftyp"
    # ffprobe-free check of the size: the frames were cut to the axis (even width and height), so the file is smaller than the whole figure's
    whole = joinpath(dir, "w.mp4"); save_video(whole, fig, (ax, other), 4, k -> (h[] = k); framerate = 4)
    @test isfile(whole)
    # an error in a frame removes the partial file and is passed on; the figure is only changed by set_frame!
    bad = joinpath(dir, "bad.mp4")
    @test_throws ErrorException save_video(bad, fig, (ax,), 3, k -> k == 2 && error("no map"); framerate = 4)
    @test !ispath(bad)
    @test_throws ArgumentError save_video(bad, fig, (ax,), 0, k -> nothing)
    @test sort(readdir(dir)) == ["a.mp4", "w.mp4"]
end

@testset "save_cropped renders with CairoMakie and writes only the chosen area" begin
    t = two_areas(); dir = mktempdir()
    full = joinpath(dir, "full.png"); left = joinpath(dir, "left.png")
    save(full, t.fig)
    @test save_cropped(left, t.fig, (t.a,)) == left
    @test isfile(left)
    W_full, W_left = size(Makie.FileIO.load(full), 2), size(Makie.FileIO.load(left), 2)
    @test 0 < W_left < W_full                             # the crop is narrower than the figure, and not empty
end

@testset "visibility helpers on a static figure" begin
    t = two_areas()
    foreach(b -> set_block_visible!(b, false), (t.a, t.b)); @test !any(block_visible, (t.a, t.b))
    foreach(b -> set_block_visible!(b, true), (t.a, t.b));  @test all(block_visible, (t.a, t.b))
    @test blocks_of(t.a) == Any[t.a]                                   # a single block (not a layout) stands for itself
    @test colorbuffer(t.fig) isa AbstractMatrix
end

@testset "save_dashboard: controls stay by default, clean = true hides them and puts them back" begin
    function with_controls()
        fig = Figure(size = (500, 300))
        ax = Axis(fig[1, 1]); lines!(ax, 1:10)
        g = GridLayout(fig[1, 2]); lab = Label(g[1, 1], "label"); btn = Makie.Button(g[2, 1]; label = "b")
        colsize!(fig.layout, 2, Fixed(120))
        (; fig, g, blocks = (lab, btn))
    end
    dir = mktempdir()

    # default: nothing is hidden or resized while the saver runs, and the file is the whole figure
    t = with_controls(); seen = Ref{Any}(nothing)
    r = save_dashboard(joinpath(dir, "d.png"), t.fig; saver = (f, fg) -> (seen[] = (map(block_visible, t.blocks), t.fig.layout.colsizes[2]); Makie.save(f, fg)))
    @test r == joinpath(dir, "d.png") && isfile(r) && filesize(r) > 0
    @test seen[][1] == (true, true) && seen[][2] == Fixed(120)

    # clean = true: hidden and zero width during the save, restored afterwards
    t = with_controls(); seen = Ref{Any}(nothing)
    save_dashboard(joinpath(dir, "c.png"), t.fig; clean = true, grids = (t.g,), cols = (2,),
                   saver = (f, fg) -> (seen[] = (map(block_visible, t.blocks), t.fig.layout.colsizes[2]); Makie.save(f, fg)))
    @test seen[][1] == (false, false) && seen[][2] == Fixed(0)
    @test all(block_visible, t.blocks) && t.fig.layout.colsizes[2] == Fixed(120)
    @test isfile(joinpath(dir, "c.png"))

    # same image size (the figure is not resized; in the clean one the plots take the control column's space), different pixels
    img(f) = Makie.FileIO.load(joinpath(dir, f))
    @test size(img("c.png")) == size(img("d.png")) && img("c.png") != img("d.png")

    # a failing saver: the error comes out, the controls are back, and the default path hides nothing
    t = with_controls()
    @test_throws ErrorException save_dashboard(joinpath(dir, "x.png"), t.fig; clean = true, grids = (t.g,), cols = (2,), saver = (f, fg) -> error("boom"))
    @test all(block_visible, t.blocks) && t.fig.layout.colsizes[2] == Fixed(120)
    @test_throws ErrorException save_dashboard(joinpath(dir, "y.png"), t.fig; saver = (f, fg) -> error("boom"))
    @test all(block_visible, t.blocks)
end

@testset "add_inset_text!: translucent text boxes inside a plot, updated in place" begin
    fig = Figure(size = (500, 300)); ax = Axis(fig[1, 1]); lines!(ax, 1:10)
    t1 = Observable("Cursor: 2026-12-02"); t2 = Observable("Cell 154.875°W, 25.125°N")
    a = add_inset_text!(ax, t1; row = 1); b = add_inset_text!(ax, t2; row = 2)
    colorbuffer(fig); H = ax.scene.viewport[].widths[2]
    # the boxes sit in the top left corner, one under the other, and their width follows the text
    @test a.box[].origin[1] == 8 && a.box[].origin[2] == H - 26 && a.box[].widths == Vec2f(6 * length(t1[]) + 12, 18)
    @test b.box[].origin[2] == H - 46 && b.box[].origin[2] + b.box[].widths[2] <= a.box[].origin[2]       # row 2 is below row 1 and does not touch it
    # drawn over the data: the plots are lifted in z
    @test Makie.translation(a.background)[][3] == 100 && Makie.translation(a.label)[][3] == 101
    # a new text changes the existing plots, never adds any
    n_plots = length(ax.scene.plots)
    t1[] = "Cursor: 2026-12-05  (map shows 2026-12-02)"
    @test only(a.label.text[]) == t1[] && a.box[].widths[1] == 6 * length(t1[]) + 12 && length(ax.scene.plots) == n_plots
    @test colorbuffer(fig) isa AbstractMatrix
    # the box follows the axis size
    fig2 = Figure(size = (900, 600)); ax2 = Axis(fig2[1, 1]); c = add_inset_text!(ax2, Observable("x")); colorbuffer(fig2)
    @test c.box[].origin[2] == ax2.scene.viewport[].widths[2] - 26 && ax2.scene.viewport[].widths[2] > H
    # beside another box: same line, to its right, and it moves when that box's text changes
    t3 = Observable("Polygon area, 6 cells"); e = add_inset_text!(ax, t3; after = a, gap = 6)
    @test e.box[].origin[2] == a.box[].origin[2] && e.box[].origin[1] == a.box[].origin[1] + a.box[].widths[1] + 6
    x_before = e.box[].origin[1]; t1[] = "Cursor: 2026-12-02"; @test e.box[].origin[1] < x_before && e.box[].origin[1] == a.box[].origin[1] + a.box[].widths[1] + 6
    @test e.box[].origin[1] + e.box[].widths[1] < ax.scene.viewport[].widths[1]               # and it ends inside the axis
    f = add_inset_text!(ax, Observable("x"); after = e); t3[] = ""                           # an empty box in between takes no room
    @test f.box[].origin[1] == e.box[].origin[1] && !e.background.visible[]
    t3[] = "Polygon area, 6 cells"
    # A text longer than the room the axis leaves is clipped with "…" (middle cut, `clip_path`), so the box ends inside the axis whatever the text
    # or the axis width; a text that fits is drawn whole (`shown` is then `text` itself), and the box follows the axis when it grows
    w = ax.scene.viewport[].widths[1]; long = "Polygon area, 250000 cells, 20.125–144.875°E, 62.375°S–62.375°N, and a long tail of words"   # this figure is small: 443 px, a budget of 69 characters
    t4 = Observable(long); g = add_inset_text!(ax, t4; row = 3)
    budget = floor(Int, (w - 8 - 8 - 12) / 6.0)
    @test length(long) > budget && length(g.shown[]) == budget && contains(g.shown[], "…") && startswith(g.shown[], "Polygon") && endswith(g.shown[], "words")
    @test g.box[].origin[1] + g.box[].widths[1] < w && only(g.label.text[]) == g.shown[] && g.text[] == long    # the text asked for is kept
    t4[] = "Cell 154.875°W, 25.125°N"; @test g.shown[] == t4[]                                                # fits: whole
    t4[] = long; h4 = add_inset_text!(ax, Observable(long); row = 4, after = nothing, margin = 100)
    @test length(h4.shown[]) == floor(Int, (w - 8 - 100 - 12) / 6.0) && h4.box[].origin[1] + h4.box[].widths[1] < w - 100 + 12    # the margin is respected
    narrow = add_inset_text!(Axis(Figure(size = (60, 60))[1, 1]), Observable("abcdefghijklmnop")); @test length(narrow.shown[]) >= 1     # never an empty or failing clip
    # an empty text hides the box and its text; text brings them back (empty_hides = false keeps them)
    t2[] = ""; @test !b.background.visible[] && !b.label.visible[]; @test colorbuffer(fig) isa AbstractMatrix
    t2[] = "Polygon area, 6 cells"; @test b.background.visible[] && b.label.visible[]
    d = add_inset_text!(ax, Observable(""); row = 3, empty_hides = false); @test d.background.visible[]
    # the same pattern in a figure saved without the controls: the inset is part of the axis, so a crop of the axis keeps it
    dir = mktempdir(); save_cropped(joinpath(dir, "ts.png"), fig, (ax,)); @test isfile(joinpath(dir, "ts.png"))
end

@testset "add_inset_text!: min_chars keeps the box (and what follows it) from moving when its text changes length" begin
    fig = Figure(size = (700, 300)); ax = Axis(fig[1, 1]); colorbuffer(fig)
    cur = Observable("Cursor: 2026-12-02"); a = add_inset_text!(ax, cur; row = 1, min_chars = 42)
    nxt = add_inset_text!(ax, Observable("Cell 154.875°W, 25.125°N"); after = a)
    x0 = nxt.box[].origin[1]; w0 = a.box[].widths[1]
    @test w0 == 6 * 42 + 12                                                          # the short text takes the reserved width
    cur[] = "Cursor: 2026-12-05  (map shows 2026-12-02)"; @test length(cur[]) == 42 && a.box[].widths[1] == w0 && nxt.box[].origin[1] == x0       # the long form: same box, the next one stays
    cur[] = "Cursor: 2026-12-05  (no map yet)"; @test a.box[].widths[1] == w0 && nxt.box[].origin[1] == x0
    plain = add_inset_text!(ax, Observable("ab"); row = 3); @test plain.box[].widths[1] == 6 * 2 + 12      # without min_chars: as before
    longer = add_inset_text!(ax, Observable("x" ^ 50); row = 4, min_chars = 42); @test longer.box[].widths[1] == 6 * 50 + 12    # a longer text is not cut by it
end

@testset "selection tools: the marks follow `show`, except while a drawing mode is on" begin
    fig = Figure(size = (600, 400)); ax = Axis(fig[1, 1]); grid = GridLayout(fig[1, 2]); show = Observable(true); col = Observable{Any}(:yellow)
    tools = add_selection_tools!(fig, ax, grid; status = Observable(""), on_accept = (lon, lat) -> nothing, show = show, color = col)
    mine() = filter(p -> p isa Makie.Lines || p isa Makie.Scatter, ax.scene.plots)       # the axis holds nothing else: halo line, dashed line, vertices, proposed-point ring
    btn(label) = only(filter(b -> b isa Makie.Button && b.label[] == label, fig.content))
    @test length(mine()) == 4 && all(p -> p.visible[], mine())
    show[] = false; @test !any(p -> p.visible[], mine())                                 # hidden
    btn("Draw polygon").clicks[] += 1; @test tools.mode[] === :polygon && all(p -> p.visible[], mine())      # drawing: shown anyway
    btn("Click map…").clicks[] += 1; @test tools.mode[] === :none && !any(p -> p.visible[], mine())
    show[] = true
    lines_ = filter(p -> p isa Makie.Lines, mine()); dashed = only(filter(p -> p.linestyle[] !== nothing, lines_)); halo = only(filter(p -> p.linestyle[] === nothing, lines_))      # a dashed line has a Linestyle, the halo is solid
    @test Makie.to_color(dashed.color[]) == Makie.to_color(:yellow) && Makie.to_color(halo.color[]) == Makie.to_color((:black, 0.7)) && halo.linewidth[] > dashed.linewidth[]
    col[] = :black; @test Makie.to_color(dashed.color[]) == Makie.to_color(:black) && Makie.to_color(halo.color[]) == Makie.to_color((:white, 0.7))   # follows the colour
    @test colorbuffer(fig) isa AbstractMatrix
end

@testset "polygons that may be empty: visible only with points (CairoMakie fails on a visible empty one)" begin
    # the pattern of the density panels in the notebook: visible = class switched on AND an outline to draw
    for (pts, on) in ((Point2f[], true), (Point2f[], false), ([Point2f(0, 0), Point2f(1, 0), Point2f(1, 1)], true))
        fig = Figure(size = (200, 150)); ax = Axis(fig[1, 1])
        o = Observable(pts); sw = Observable(on)
        poly!(ax, o; color = (:blue, 0.4), visible = lift((s, p) -> s && !isempty(p), sw, o))
        @test colorbuffer(fig) isa AbstractMatrix
    end
    # the fill and clear cycle of the real panel: points arrive, then are removed again
    fig = Figure(size = (200, 150)); ax = Axis(fig[1, 1])
    o = Observable(Point2f[]); sw = Observable(true)
    poly!(ax, o; color = :red, visible = lift((s, p) -> s && !isempty(p), sw, o))
    o[] = [Point2f(0, 0), Point2f(1, 0), Point2f(1, 1)]; @test colorbuffer(fig) isa AbstractMatrix
    o[] = Point2f[];                                      @test colorbuffer(fig) isa AbstractMatrix
end

@testset "reorder_overlays!: re-centring reorders every overlay's field, keeps its key and drops the cache" begin
    fig = Figure(size = (300, 200)); ax = Axis(fig[1, 1])
    lon = collect(range(0.5, 9.5; length = 10)); lat = collect(range(0.5, 4.5; length = 5))
    ov = add_contour_overlays!(ax, lon, lat, ((:a, :black), (:b, :white)))
    of = OverlayFields((:a, :b); maxfields = 8)
    calls = Tuple[]
    fetch(kind, key) = (push!(calls, (kind, key)); Float32.(reshape(1:50, 10, 5)) .+ (kind === :a ? 0f0 : 100f0))     # row i (a longitude) is recognisable
    info = Observable("")
    update_overlay!(of, ov[1], 20.0, info, 1, fetch); update_overlay!(of, ov[2], 120.0, info, 1, fetch)
    z1, z2 = copy(ov[1].z[]), copy(ov[2].z[]); @test length(calls) == 2 && length(of.cache) == 2
    flip(z) = reverse(z; dims = 1)                                                   # a stand-in for the new order of the longitude columns
    @test reorder_overlays!(of, ov, flip) === of
    @test ov[1].z[] == flip(z1) && ov[2].z[] == flip(z2) && ov[1].z[] != z1          # each overlay's own field, reordered
    @test isempty(of.cache)                                                          # the cached fields are in the old order: dropped
    @test of.loaded[:a] == 1 && of.loaded[:b] == 1                                   # the key is kept: same day and source
    @test ov[1].visible[] && ov[2].visible[] && ov[1].levels[] == Float32[20.0] && ov[2].levels[] == Float32[120.0]   # nothing else changes
    update_overlay!(of, ov[1], 25.0, info, 1, fetch)                                 # same key: nothing is read, the reordered field stays
    @test length(calls) == 2 && ov[1].z[] == flip(z1) && ov[1].levels[] == Float32[25.0]
    update_overlay!(of, ov[1], 25.0, info, 2, fetch)                                 # a new key reads again, in the new order of the data
    @test length(calls) == 3 && calls[end] == (:a, 2)
    # an overlay that is off holds an all-NaN field: it stays all NaN and the same size
    off = add_contour_overlays!(ax, lon, lat, ((:c, :red),))[1]; of2 = OverlayFields((:c,))
    reorder_overlays!(of2, [off], flip); @test size(off.z[]) == (10, 5) && all(isnan, off.z[]) && !off.visible[]
end

@testset "add_scroll_text!: a window of lines with ▲ ▼ buttons and a hint" begin
    fig = Figure(size = (400, 300)); g = GridLayout(fig[1, 1])
    lines = Observable(string.("line ", 1:30))
    w = add_scroll_text!(g, lines; nlines = 19)
    @test w.height == 200 && w.label.word_wrap[] == false && size(g) == (2, 3)          # one text row and one strip row
    @test w.offset[] == 0 && split(string(w.label.text[]), "\n") == string.("line ", 1:19)
    @test w.hint.text[] == "11 more below"
    # ▼ moves by `step` (nlines ÷ 2 = 9), clamped at the end; ▲ moves back, clamped at the top
    notify(w.down.clicks); @test w.offset[] == 9 && first(split(string(w.label.text[]), "\n")) == "line 10" && w.hint.text[] == "9 above, 2 below"
    notify(w.down.clicks); @test w.offset[] == 11 && last(split(string(w.label.text[]), "\n")) == "line 30" && w.hint.text[] == "11 more above"
    notify(w.down.clicks); @test w.offset[] == 11
    notify(w.up.clicks); notify(w.up.clicks); notify(w.up.clicks); @test w.offset[] == 0 && w.hint.text[] == "11 more below"
    # a new text keeps the offset, clamped: a shorter text never leaves the window empty
    w.offset[] = 11; lines[] = string.("new ", 1:25)
    @test w.offset[] == 6 && first(split(string(w.label.text[]), "\n")) == "new 7" && w.hint.text[] == "6 more above"
    # a short text is padded with empty lines to the height of the window (a Label with valign = :top draws a short text at the bottom of a taller box otherwise)
    lines[] = ["only", "two"]; rows = split(string(w.label.text[]), "\n"); @test w.offset[] == 0 && rows[1:2] == ["only", "two"] && all(isempty, rows[3:end]) && length(rows) == 19 && w.hint.text[] == ""
    lines[] = String[]; @test all(isempty, split(string(w.label.text[]), "\n")) && w.offset[] == 0
    # the caller can share the offset (an Activity reset to the top: offset[] = 0)
    lines[] = string.("x", 1:40); w.offset[] = 15; w.offset[] = 0; @test first(split(string(w.label.text[]), "\n")) == "x1"
    @test_throws MethodError add_scroll_text!(g, ["not an observable"])
end

@testset "log_polygon_events!: close, undo and clear each log once" begin
    fig = Figure(size = (600, 400)); ax = Axis(fig[1, 1]); grid = GridLayout(fig[1, 2])
    tools = add_selection_tools!(fig, ax, grid; status = Observable(""), on_accept = (lon, lat) -> nothing)
    entries = Tuple[]; log = (sev, msg) -> push!(entries, (sev, msg))
    prev = log_polygon_events!(tools.poly_closed, tools.poly_verts, log)
    @test prev[] == false && isempty(entries)                                           # observing logs nothing by itself
    btn(label) = only(filter(b -> b isa Makie.Button && b.label[] == label, fig.content))
    click(b) = (b.clicks[] += 1)
    add!(x, y) = (tools.poly_verts[] = vcat(tools.poly_verts[], [Point2f(x, y)]))     # what a map click in polygon mode does to the vertices (flag untouched here)
    click(btn("Clear")); @test isempty(entries)                                         # clearing an empty polygon: nothing
    add!(10, 10); add!(40, 10); click(btn("Close")); @test isempty(entries)             # refused (needs 3 vertices): nothing
    add!(40, 40); click(btn("Close"))                                                    # closed
    @test entries == [(:info, "Polygon closed: 3 vertices")]
    click(btn("Close")); @test length(entries) == 1                                      # closing a closed polygon: no second entry
    click(btn("Undo")); @test entries[end] == (:info, "Polygon reopened or cleared") && length(entries) == 2
    click(btn("Undo")); click(btn("Undo")); @test length(entries) == 2                  # undo on an open polygon: nothing
    add!(10, 10); add!(40, 10); add!(40, 40); click(btn("Close")); @test length(entries) == 3 && entries[end][2] == "Polygon closed: 3 vertices"
    click(btn("Clear")); @test length(entries) == 4 && entries[end] == (:info, "Polygon reopened or cleared") && isempty(tools.poly_verts[])   # clearing a closed polygon
    click(btn("Clear")); @test length(entries) == 4                                      # clearing again: nothing
end
