# Unit tests of explorer_makie.jl on a tiny figure (no data, no downloads, no browser; needs WGLMakie): julia --startup-file=no test/explorer/test_explorer_makie.jl
using Test, WGLMakie
using WGLMakie.Makie
import Climatology   # loading a Makie backend (above) loads the extension that holds ExplorerMakie
const ExplorerMakie = Base.get_extension(Climatology, :ClimatologyOISSTExplorerExt).ExplorerMakie   # internal to the extension (not exported by the package)
using .ExplorerMakie

function tiny()
    fig = Figure(size = (400, 300))
    ax = Axis(fig[1, 1])
    g1 = GridLayout(fig[1, 2]); g2 = GridLayout(fig[1, 3])
    lab = Label(g1[1, 1], "label"); btn = Makie.Button(g1[2, 1]; label = "b")
    inner = GridLayout(g2[1, 1]); tb = Textbox(inner[1, 1]); sl = Makie.Slider(g2[2, 1])
    colsize!(fig.layout, 2, Fixed(100)); colsize!(fig.layout, 3, Auto())
    (; fig, ax, g1, g2, blocks = (lab, btn, tb, sl))
end

@testset "blocks_of and visibility" begin
    t = tiny()
    @test Set(objectid.(blocks_of(t.g1))) == Set(objectid.(t.blocks[1:2]))
    @test Set(objectid.(blocks_of(t.g2))) == Set(objectid.(t.blocks[3:4]))   # the nested layout is searched
    @test all(block_visible, t.blocks)
    foreach(b -> set_block_visible!(b, false), t.blocks); @test !any(block_visible, t.blocks)
    foreach(b -> set_block_visible!(b, true), t.blocks);  @test all(block_visible, t.blocks)
end

@testset "with_controls_hidden" begin
    t = tiny(); seen = Ref{Any}(nothing)
    r = with_controls_hidden(t.fig, (t.g1, t.g2); cols = (2, 3)) do
        seen[] = (map(block_visible, t.blocks), t.fig.layout.colsizes[2], t.fig.layout.colsizes[3]); :value
    end
    @test r === :value                                                       # the value of f() comes back
    @test seen[][1] == (false, false, false, false); @test seen[][2] == Fixed(0); @test seen[][3] == Fixed(0)
    @test all(block_visible, t.blocks)                                       # restored
    @test t.fig.layout.colsizes[2] == Fixed(100); @test t.fig.layout.colsizes[3] == Auto()

    # a block that was hidden before stays hidden afterwards
    t = tiny(); set_block_visible!(t.blocks[2], false)
    with_controls_hidden(() -> nothing, t.fig, (t.g1, t.g2); cols = (2, 3))
    @test block_visible(t.blocks[1]) && !block_visible(t.blocks[2]) && block_visible(t.blocks[3]) && block_visible(t.blocks[4])

    # an error in f restores everything and is rethrown
    t = tiny()
    @test_throws ErrorException with_controls_hidden(() -> error("boom"), t.fig, (t.g1, t.g2); cols = (2, 3))
    @test all(block_visible, t.blocks); @test t.fig.layout.colsizes[2] == Fixed(100); @test t.fig.layout.colsizes[3] == Auto()

    # no columns: only the blocks are hidden
    t = tiny(); w = t.fig.layout.colsizes[2]
    with_controls_hidden(() -> (@test t.fig.layout.colsizes[2] == w; @test !any(block_visible, t.blocks)), t.fig, (t.g1, t.g2))
    @test all(block_visible, t.blocks)

    # a real save: the controls are not drawn, then drawn again
    t = tiny(); out = tempname() * ".png"
    with_controls_hidden(() -> save(out, t.fig), t.fig, (t.g1, t.g2); cols = (2, 3))
    @test isfile(out) && filesize(out) > 0; @test all(block_visible, t.blocks)
end

@testset "contour overlays" begin
    fig = Figure(size = (300, 200)); ax = Axis(fig[1, 1])
    lon = collect(range(0.5, 9.5; length = 10)); lat = collect(range(0.5, 4.5; length = 5))
    ov = add_contour_overlays!(ax, lon, lat, ((:a, :black), (:b, :white)))
    @test length(ov) == 2; @test ov[1].kind === :a && ov[2].kind === :b
    cs = filter(p -> p isa Makie.Contour, ax.scene.plots); @test length(cs) == 4          # per overlay: a halo, then the line
    @test all(o -> !o.visible[] && all(isnan, o.z[]) && size(o.z[]) == (10, 5), ov)    # hidden, all NaN at start
    @test Makie.to_color(cs[2].color[]) == Makie.to_color(:black); @test Makie.to_color(cs[4].color[]) == Makie.to_color(:white)
    @test Makie.to_color(cs[1].color[]) == Makie.to_color((:white, 0.55)); @test Makie.to_color(cs[3].color[]) == Makie.to_color((:black, 0.55))   # halo: opposite colour, translucent
    # the colour may be an Observable: the line and its halo follow it
    col = Observable{Any}(:yellow); o3 = add_contour_overlays!(ax, lon, lat, ((:c, col),))[1]; cs3 = filter(p -> p isa Makie.Contour, ax.scene.plots)[end-1:end]
    @test o3.color === col && Makie.to_color(cs3[2].color[]) == Makie.to_color(:yellow) && Makie.to_color(cs3[1].color[]) == Makie.to_color((:black, 0.55))
    col[] = :black; @test Makie.to_color(cs3[2].color[]) == Makie.to_color(:black) && Makie.to_color(cs3[1].color[]) == Makie.to_color((:white, 0.55))

    of = OverlayFields((:a, :b); maxfields = 2)
    calls = Tuple[]
    fetch(kind, key) = (push!(calls, (kind, key)); fill(Float32(key) + (kind === :a ? 0 : 100), 10, 5) .+ Float32.(reshape(1:50, 10, 5)) ./ 100)
    info = Observable("x")
    # Off: nothing is fetched, nothing shown
    @test update_overlay!(of, ov[1], nothing, info, 1, fetch) === nothing
    @test isempty(calls) && !ov[1].visible[] && info[] == ""
    # On: fetches once, shows, level set; level inside this field's range, so no note
    @test update_overlay!(of, ov[1], 1.2, info, 1, fetch) === nothing
    @test calls == [(:a, 1)]; @test ov[1].visible[]; @test ov[1].levels[] == Float32[1.2]; @test info[] == ""
    # level change alone reuses the data
    update_overlay!(of, ov[1], 1.4, info, 1, fetch); @test length(calls) == 1; @test ov[1].levels[] == Float32[1.4]
    # level outside the data range: a note, still visible
    update_overlay!(of, ov[1], 50.0, info, 1, fetch); @test info[] == " – outside this day's range"; @test ov[1].visible[]
    # a new key fetches again; going back to a cached key does not
    update_overlay!(of, ov[1], 2.2, info, 2, fetch); @test length(calls) == 2; @test ov[1].z[][1, 1] ≈ 2.01f0
    update_overlay!(of, ov[1], 1.2, info, 1, fetch); @test length(calls) == 2; @test ov[1].z[][1, 1] ≈ 1.01f0
    # the cache is emptied when full (maxfields = 2): a third key evicts, so key 1 is read again afterwards
    update_overlay!(of, ov[2], 100.5, Observable(""), 3, fetch); @test length(calls) == 3
    update_overlay!(of, ov[1], 1.2, info, 2, fetch); @test length(calls) == 4          # evicted by the clear on the third field
    # Off releases the field and hides the overlay
    update_overlay!(of, ov[1], nothing, info, 2, fetch); @test !ov[1].visible[] && all(isnan, ov[1].z[]) && info[] == ""
    # the other overlay is independent
    @test ov[2].visible[]
    # a failing fetch hides the overlay, notes it, returns the exception and recovers on the next call
    bad(kind, key) = error("no file")
    of2 = OverlayFields((:a,)); o = add_contour_overlays!(ax, lon, lat, ((:a, :red),))[1]; inf2 = Observable("")
    err = update_overlay!(of2, o, 1.0, inf2, 7, bad)
    @test err isa ErrorException && occursin("no file", err.msg); @test !o.visible[] && inf2[] == " – could not be read"
    @test update_overlay!(of2, o, 1.0, inf2, 7, fetch) === nothing; @test o.visible[]
end

@testset "selection tools" begin
    fig = Figure(size = (600, 400)); ax = Axis(fig[1, 1]; aspect = DataAspect()); limits!(ax, 0, 360, -90, 90)
    grid = GridLayout(fig[1, 2])
    status = Observable(""); accepted = Tuple[]
    tools = add_selection_tools!(fig, ax, grid; status = status, on_accept = (lon, lat) -> push!(accepted, (lon, lat)), centre = 20.0)   # the axis shows 0...360; centre 20 is the frame these clicks were written for
    display(fig); sleep(0.5)
    btn(label) = only(filter(b -> b isa Makie.Button && b.label[] == label, fig.content))
    click(b) = (b.clicks[] += 1; sleep(0.05))
    # a left click at a data position, injected as real press + release events
    function mclick(lon, lat; button = Makie.Mouse.left)
        px = Makie.project(ax.scene, Makie.Point2f(lon, lat))   # data -> scene pixels
        o = Makie.pixelarea(ax.scene)[].origin
        ev = Makie.events(fig); ev.mouseposition[] = Tuple(Float64.(o .+ px))
        ev.mousebutton[] = Makie.MouseButtonEvent(button, Makie.Mouse.press)
        ev.mousebutton[] = Makie.MouseButtonEvent(button, Makie.Mouse.release)
    end
    pending() = tools.pending_xy[]; verts() = tools.poly_verts[]
    # layout and initial state
    @test tools.mode[] === :none; @test isempty(pending()); @test isempty(verts()); @test !tools.poly_closed[]
    # outside a mode a click does nothing
    mclick(100, 20); @test isempty(pending()) && isempty(verts())
    # point mode: a click proposes (and a second one replaces), nothing is accepted yet
    click(btn("Select point")); @test tools.mode[] === :point; @test btn("Click map…").label[] == "Click map…"
    mclick(100, 20); @test length(pending()) == 1; @test pending()[1][1] ≈ 100 atol = 1.5; @test pending()[1][2] ≈ 20 atol = 1.5
    mclick(190, -30); @test length(pending()) == 1; @test pending()[1][1] ≈ 190 atol = 1.5   # (200 is the seam: it belongs to the west edge, -160)
    @test isempty(accepted) && isempty(verts())
    # Accept calls on_accept with the proposal and clears it
    click(btn("Accept")); @test length(accepted) == 1; @test accepted[1][1] ≈ 190 atol = 1.5; @test isempty(pending())
    # Accept with nothing proposed: a hint, no selection
    click(btn("Accept")); @test length(accepted) == 1; @test occursin("click the map first", status[])
    # a proposal is dropped when the mode is left
    mclick(50, 50); @test length(pending()) == 1; click(btn("Click map…")); @test tools.mode[] === :none; @test isempty(pending())
    # polygon mode: clicks add vertices only; switching modes switches the other off
    click(btn("Draw polygon")); @test tools.mode[] === :polygon
    mclick(10, 10); mclick(40, 10); @test length(verts()) == 2; @test isempty(pending())
    click(btn("Close")); @test !tools.poly_closed[]; @test occursin("need 3+", tools.poly_note[])
    mclick(40, 40); click(btn("Close")); @test tools.poly_closed[]; @test length(verts()) == 3
    mclick(5, 5); @test length(verts()) == 3; @test occursin("Undo reopens", tools.poly_note[])      # a closed polygon takes no vertex
    click(btn("Select point")); @test tools.mode[] === :point; @test btn("Draw polygon").label[] == "Draw polygon"
    @test length(verts()) == 3 && tools.poly_closed[]                       # switching modes keeps the polygon
    mclick(60, 60); @test length(pending()) == 1; @test length(verts()) == 3
    click(btn("Undo")); @test !tools.poly_closed[]; @test length(verts()) == 2
    click(btn("Clear")); @test isempty(verts()) && !tools.poly_closed[] && tools.poly_note[] == ""
    click(btn("Click map…")); @test tools.mode[] === :none; @test isempty(pending())
    # the right button is not handled here
    click(btn("Draw polygon")); nv = length(verts()); mclick(10, 10; button = Makie.Mouse.right); @test length(verts()) == nv
    # plots: polygon line and vertices (magenta), pending ring (transparent fill)
    mclick(10, 10); mclick(40, 10); mclick(40, 40); click(btn("Close"))
    magenta = filter(p -> (p isa Makie.Lines || p isa Makie.Scatter) && Makie.to_color(p.color[]) == Makie.to_color(:magenta), ax.scene.plots)
    @test length(magenta) == 2                                                          # the dashed line and the vertices; under the line, a wider halo of the opposite colour
    ln = only(filter(p -> p isa Makie.Lines, magenta)); @test length(ln[1][]) == 4; @test ln[1][][1] == ln[1][][end]   # closed path
    @test ln.linestyle[] !== nothing && ln.visible[]                                  # dashed
    halo = filter(p -> p isa Makie.Lines && p.linewidth[] > ln.linewidth[] && p[1][] == ln[1][] && p.linestyle[] === nothing, ax.scene.plots); @test length(halo) == 1 && Makie.to_color(only(halo).color[]) == Makie.to_color((:white, 0.7))   # magenta is a dark colour (luminance 0.41), so the halo is white; a light colour gets black
    click(btn("Clear")); click(btn("Click map…"))
    @test isempty(verts()) && tools.mode[] === :none
end

# A figure with two separate areas (left: axis a, right: axis b) and a control column, for the cropped exports.
function two_areas()
    fig = Figure(size = (400, 300))
    a = Axis(fig[1, 1]; title = "left", xlabel = "x", ylabel = "y"); b = Axis(fig[1, 2]; title = "right", ylabel = "z")
    ctrl = GridLayout(fig[1, 3]); lab = Label(ctrl[1, 1], "ctrl"); btn = Makie.Button(ctrl[2, 1]; label = "b")
    colsize!(fig.layout, 3, Fixed(80))
    (; fig, a, b, ctrl, blocks = (lab, btn))
end

@testset "block_rect and save_cropped" begin
    t = two_areas()
    Makie.update_state_before_display!(t.fig)
    ra, rb = block_rect((t.a,)), block_rect((t.b,))
    @test ra[1] < ra[3] && ra[2] < ra[4]; @test ra[3] <= rb[1] + 1                       # the areas sit side by side
    bba = t.a.layoutobservables.computedbbox[]
    @test ra[1] < bba.origin[1] && ra[3] >= bba.origin[1] + bba.widths[1]                 # protrusions (y label, ticks) are included on the left
    @test ra[4] > bba.origin[2] + bba.widths[2]                                           # and the title
    both = block_rect((t.a, t.b)); @test both[1] == ra[1] && both[3] == rb[3]
    # an image rendered at scale 2 whose pixels hold their own (row, col): the crop must be exactly the area
    W, H = size(t.fig.scene)
    fake(f) = [(r, c) for r in 1:2H, c in 1:2W]
    got = Ref{Any}(nothing); outfile = Ref("")
    spy = (file, px) -> (got[] = px; outfile[] = file)
    vis_before = map(block_visible, t.blocks); cols_before = copy(t.fig.layout.colsizes); n_plots = length(t.a.scene.plots)
    r = save_cropped("x.png", t.fig, (t.a,); renderer = fake, saver = spy, pad = 0)
    @test r == "x.png" && outfile[] == "x.png"
    px = got[]; x0, y0, x1, y1 = ra
    @test px[1, 1][2] == floor(Int, x0 * 2) + 1                                           # first column = left edge * scale
    @test px[1, 1][1] == floor(Int, (H - y1) * 2) + 1                                     # first row = top edge (rows count from the top)
    @test px[end, end][2] == ceil(Int, x1 * 2) && px[end, end][1] == ceil(Int, (H - y0) * 2)
    @test size(px, 2) in (ceil(Int, (x1 - x0) * 2), ceil(Int, (x1 - x0) * 2) + 1)
    @test size(px, 2) < 2W / 2 + 4 && size(px, 1) < 2H                                      # smaller than the figure: only the area
    # padding widens the window by pad units on each side
    save_cropped("x.png", t.fig, (t.a,); renderer = fake, saver = spy, pad = 10); p2 = got[]
    @test p2[1, 1][2] == max(floor(Int, (x0 - 10) * 2) + 1, 1) && size(p2, 2) > size(px, 2)
    # the right area and the control column are not in the left area's crop
    @test px[end, end][2] < floor(Int, rb[1] * 2) + 2 * 12
    # nothing in the figure changed
    @test map(block_visible, t.blocks) == vis_before; @test t.fig.layout.colsizes == cols_before; @test length(t.a.scene.plots) == n_plots
    # a renderer or a saver that fails: the error comes out, and the figure is as it was
    @test_throws ErrorException save_cropped("x.png", t.fig, (t.a,); renderer = f -> error("render boom"), saver = spy)
    @test_throws ErrorException save_cropped("x.png", t.fig, (t.a,); renderer = fake, saver = (f, p) -> error("disk full"))
    @test map(block_visible, t.blocks) == vis_before; @test t.fig.layout.colsizes == cols_before
    # an image whose size does not fit the figure at all still gives a window inside it
    save_cropped("x.png", t.fig, (t.b,); renderer = f -> [(r, c) for r in 1:30, c in 1:40], saver = spy); @test all(size(got[]) .>= 1)
end

@testset "in_container: the figure follows an explicit container width" begin
    B = WGLMakie.Bonito
    function shown(make; size = (1200, 750))
        fig = Figure(size = size); ax = Axis(fig[1, 1]); lines!(ax, 1:10)
        display(make(fig)); t0 = time()
        while Makie.size(fig.scene)[1] == size[1] && time() - t0 < 15; sleep(0.3); end
        sleep(0.5); return fig
    end
    # an explicit container width: the scene takes it, the height stays, and the figure still renders
    f1 = shown(f -> in_container(f; width = "700px")); @test size(f1.scene) == (700, 750); @test size(Makie.colorbuffer(f1), 1) > 0
    # a width in percent of an outer element that has one: the scene takes the outer width
    f2 = shown(f -> B.App() do s
        B.DOM.div(B.DOM.div(WGLMakie.WithConfig(f; resize_to = (:parent, nothing)); style = "width: 100%; height: 750px"); style = "width: 650px")
    end)
    @test size(f2.scene) == (650, 750)
    # the app wraps the same figure (no copy), takes the height from the figure and does not change the global screen settings
    fig = Figure(size = (900, 500)); app = in_container(fig; width = "50%", min_width = "300px")
    @test app isa B.App; @test size(fig.scene) == (900, 500)
    @test WGLMakie.Makie.merge_screen_config(WGLMakie.ScreenConfig, Dict{Symbol,Any}()).resize_to === nothing
end
