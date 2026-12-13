# Tests of the ECCO figure `build_ecco_explorer` (ext/ECCOExplorer/ecco_app.jl) under CairoMakie, with the fake adapter of test_ecco_fixtures.jl (no data, no downloads, no browser):
#   julia --startup-file=no --project=<env with Climatology, CairoMakie> test/explorer/test_ecco_app.jl
# The grid is 6 x 4 with signed longitudes -150 ... 150 and latitudes -45 ... 45, two land cells (grid points (2, 3) and (5, 1)); the map of "mean" is 100, of "std" 200 and of month m
# 300 + m; the seasonal cycle at a cell of column i is 10 + k + i for slot k. What only a browser can show (clicks, pixel widths) is not here.
using Test, Dates, CairoMakie
using CairoMakie.Makie
CairoMakie.activate!()
import Climatology
using Climatology.ECCOExplorer.ECCOAdapter
import Climatology.ECCOExplorer: build_ecco_explorer, define_ecco_explorer, ECCOText
const TA = Climatology.TimeAxes
include(joinpath(@__DIR__, "test_ecco_fixtures.jl"))

nanfree(z) = filter(!isnan, vec(z))
near(a, b; atol = 1e-3) = length(a) == length(b) && all(isapprox(x[1], y[1]; atol = atol) && isapprox(x[2], y[2]; atol = atol) for (x, y) in zip(a, b))   # a click goes through pixels: Float32 rounding
const EM = Base.get_extension(Climatology, :ClimatologyOISSTExplorerExt).ExplorerMakie      # block_visible: what is drawn
blur!(tb) = (tb.focused[] = true; tb.focused[] = false)          # click in the box, then elsewhere
function click_map!(app, lon, lat)                               # a left click on the map at display (lon, lat), through the figure's own mouse events
    ev = Makie.events(app.fig); px = Makie.shift_project(app.ax_map.scene, Point2f(lon, lat))
    ev.mouseposition[] = (Float64(px[1]), Float64(px[2]))
    ev.mousebutton[] = Makie.MouseButtonEvent(Makie.Mouse.left, Makie.Mouse.press)
    ev.mousebutton[] = Makie.MouseButtonEvent(Makie.Mouse.left, Makie.Mouse.release)
end
function in_canvas(fig, blocks)                                   # every block, with its decorations, lies inside the canvas
    W, H = size(fig.scene)
    return all(blocks) do b
        bb = b.layoutobservables.computedbbox[]; x0, y0 = bb.origin; w, hh = bb.widths
        x0 >= -0.5 && y0 >= -0.5 && x0 + w <= W + 0.5 && y0 + hh <= H + 0.5
    end
end
explorer_default_centre() = Climatology.OISSTExplorer.ExplorerCore.FRAME_CENTRE
mkday(dir) = ECCOAdapterData(dir; solution = "x", P = fake_P(), axis = TA.CyclicAxis(:day), map_data = fake_map_data, point_series = fake_series(366), nearest = fake_nearest)

@testset "ECCO figure" begin
    dir = mktempdir()

    @testset "the stub, and the entry point that never downloads" begin
        @test hasmethod(build_ecco_explorer, Tuple{}, (:adapter,))
        gone = joinpath(dir, "no_such_folder")
        e = try define_ecco_explorer(; folder = gone); nothing catch err err end
        @test e isa ErrorException && occursin("not found", e.msg) && !ispath(gone)
    end

    @testset "a first build: map, seasonal panel, controls, nothing rebuilt by what follows" begin
        CALLS[] = NamedTuple[]
        app = build_ecco_explorer(; adapter = mk(dir))
        h = app.handles; fig = app.fig
        @test fig isa Figure && app.ax_map isa Axis && app.ax_season isa Axis
        # the map: the start product, the mean, the real colour range, land as NaN; the title and the colorbar label come from the product
        z = h.map_obs.z[]
        @test size(z) == (6, 4) && all(==(100.0), nanfree(z)) && count(isnan, z) == 2
        @test h.map_obs.colorrange[] == (-2.0, 30.0) && h.map_obs.units[] == "degree C"
        @test h.map_obs.title[] == "Potential Temperature (degree C) at level 01, climatological mean"
        # the start point (-30, 40): the nearest ocean cell is the grid point (3, 4), at -30, 45
        p = h.point_obs[]
        @test p.cell.i == 3 && p.cell.lon == -30.0 && p.cell.lat == 45.0 && p.values == [10.0 + k + 3 for k in 1:12]
        @test h.season_y[] == p.values && h.mean_y[] == [p.mean] && h.season_x[] == collect(1.0:12.0)
        @test isempty(h.month_mark[]) && isempty(h.land_msg[]) == true
        @test app.ax_season.title[] == ECCOText.point_title(p) && occursin("seasonal cycle at", app.ax_season.title[])
        @test occursin("not a time series", app.ax_season.xlabel[]) && occursin("month", app.ax_season.xlabel[])
        @test app.ax_season.ylabel[] == "degree C"
        # the marks: the request (the point asked for) and the resolved cell, in the display frame (the default centre -160 leaves -30 where it is)
        @test h.req_xy[] == Point2f[(-30, 40)] && h.cell_xy[] == Point2f[(-30, 45)]
        # the axis: the slots, their names, the words
        @test length(h.names_short) == 12 && h.names_short[[1, 7, 12]] == ["J", "J", "D"] && h.names_long[1] == "Jan" && h.axis.kind === :month && length(h.axis) == 12
        @test app.ax_season.xticks[] == (1:12, h.names_short)
        # the figure is built once: what follows changes Observables, never the figure, the axes or the plots
        nblocks = length(fig.content); nplots_map = length(app.ax_map.scene.plots); nplots_season = length(app.ax_season.scene.plots); id = objectid(fig)
        h.select_at!(150.0, -15.0)
        h.stat_menu.i_selected[] = 2; h.stat_menu.i_selected[] = 3; h.month_menu.i_selected[] = 5
        h.product_menu.i_selected[] = 2; h.set_centre!(20.0); h.select_at!(-90.0, 15.0); h.select_at!(-30.0, 45.0)
        @test objectid(fig) == id && length(fig.content) == nblocks && length(app.ax_map.scene.plots) == nplots_map && length(app.ax_season.scene.plots) == nplots_season
        img = colorbuffer(fig)                                                                        # it still draws, at the figure size (pixels per unit may be 1 or 2)
        @test size(img, 1) in (760, 1520) && size(img, 2) in (1200, 2400)
    end

    @testset "the whole figure lies inside its canvas (nothing clipped at the top or bottom)" begin
        app = build_ecco_explorer(; adapter = mk(dir)); fig = app.fig
        colorbuffer(fig)                                                     # forces the layout
        W, H = size(fig.scene)
        function inside(b)
            bb = b.layoutobservables.computedbbox[]
            x0, y0 = bb.origin; w, hh = bb.widths
            return x0 >= -0.5 && y0 >= -0.5 && x0 + w <= W + 0.5 && y0 + hh <= H + 0.5
        end
        blocks = [app.ax_map, app.ax_season, app.handles.cbar, app.handles.product_menu, app.handles.stat_menu, app.handles.cmap_menu, app.handles.centre_box]
        @test all(inside, blocks)
        # the decorations count too: the top of a title, the bottom of an x label (the protrusions), not only the inside of an axis
        for ax in (app.ax_map, app.ax_season)
            bb = ax.layoutobservables.computedbbox[]; pr = ax.layoutobservables.protrusions[]
            @test bb.origin[2] - pr.bottom >= -0.5 && bb.origin[2] + bb.widths[2] + pr.top <= H + 0.5
        end
        # the controls column starts level with the map, and the two plot rows do not overlap
        @test app.handles.controls.layoutobservables.computedbbox[].origin[2] + app.handles.controls.layoutobservables.computedbbox[].widths[2] <= H
        mb = app.ax_map.layoutobservables.computedbbox[]; sb = app.ax_season.layoutobservables.computedbbox[]
        @test sb.origin[2] + sb.widths[2] + app.ax_season.layoutobservables.protrusions[].top <= mb.origin[2] - app.ax_map.layoutobservables.protrusions[].bottom + 0.5
    end

    @testset "the start product: THETA_k01 when the folder has it, else the first" begin
        a = ECCOAdapterData(dir; solution = "x", P = fake_P(order = [2, 3, 1]), map_data = fake_map_data, point_series = fake_series(12), nearest = fake_nearest)
        @test a.P.clim_name == ["SSH", "BSF", "THETA_k01"] && default_product(a) == 3
        h = build_ecco_explorer(; adapter = a).handles
        @test h.product_sel[] == 3 && h.point_obs[].product == "THETA_k01" && h.map_obs.units[] == "degree C"
        @test build_ecco_explorer(; adapter = a, product = "SSH").handles.product_sel[] == 1             # an explicit product wins
        b = ECCOAdapterData(dir; solution = "x", P = merge(fake_P(), (clim_name = ["SSH", "BSF", "SALT_k01"], clim_longname = LONGNAMES[[2, 3, 1]],
            clim_colors1 = Dict("SSH" => [-1.5, 1.5], "BSF" => [0.0, 1.0], "SALT_k01" => [31.0, 37.0]), clim_colors2 = Dict("SSH" => [0.0, 0.2], "BSF" => [0.0, 1.0], "SALT_k01" => [0.0, 0.4]))),
            map_data = fake_map_data, point_series = fake_series(12), nearest = fake_nearest)
        @test default_product(b) == 1 && build_ecco_explorer(; adapter = b).handles.product_sel[] == 1       # no THETA_k01: the first product
    end

    @testset "statistic, month and product: the map is read in place" begin
        app = build_ecco_explorer(; adapter = mk(dir), product = "SSH", statistic = "std")
        h = app.handles
        @test !EM.block_visible(h.month_menu) && !EM.block_visible(h.month_label)                    # a figure started on the std does not show the month menu
        @test EM.block_visible(build_ecco_explorer(; adapter = mk(dir), statistic = "mon").handles.month_menu)
        @test all(==(200.0), nanfree(h.map_obs.z[])) && h.map_obs.colorrange[] == (0.0, 0.2) && h.map_obs.units[] == "m"        # start values: the product, the std range
        @test occursin("standard deviation", h.map_obs.title[]) && h.product_sel[] == 2 && h.stat_sel[] == "std"
        @test isempty(h.month_mark[])
        # one month: the field is that month's, the colour range is the mean range, the month is marked on the seasonal panel, the month menu is shown
        h.stat_menu.i_selected[] = 3
        @test h.stat_sel[] == "mon" && all(==(301.0), nanfree(h.map_obs.z[])) && h.map_obs.colorrange[] == (-1.5, 1.5)
        @test h.month_mark[] == [1.0] && occursin("Jan climatology", h.map_obs.title[])
        @test EM.block_visible(h.month_menu) && EM.block_visible(h.month_label)                      # the month menu is drawn for "one month" ...
        h.month_menu.i_selected[] = 7
        @test h.month_sel[] == 7 && all(==(307.0), nanfree(h.map_obs.z[])) && h.month_mark[] == [7.0] && occursin("Jul climatology", h.map_obs.title[])
        # a month change under the mean does not read a map (the field is the same)
        h.stat_menu.i_selected[] = 1
        @test !EM.block_visible(h.month_menu) && !EM.block_visible(h.month_label)                    # ... and hidden for the mean and the std
        n0 = length(CALLS[]); h.month_menu.i_selected[] = 9
        @test length(CALLS[]) == n0 && h.month_sel[] == 9 && isempty(h.month_mark[]) && all(==(100.0), nanfree(h.map_obs.z[]))
        # a new product re-reads the map and the curve at the same request
        CALLS[] = NamedTuple[]
        h.select_at!(-30.0, 45.0); h.product_menu.i_selected[] = 3
        @test h.product_sel[] == 3 && h.map_obs.colorrange[] == (-8.0e7, 1.8e8) && h.map_obs.units[] == "m3/s"
        @test any(c -> c.name == "Horizontal Streamfunction (m3/s)", CALLS[]) && h.point_obs[].product == "BSF"
        # colormap: the default is the product's, a pick replaces it
        @test h.cmap[] === :turbo
        h.cmap_menu.i_selected[] = 2
        @test h.cmap[] === :viridis
        h.cmap_menu.i_selected[] = 1
        @test h.cmap[] === :turbo
        # start values that do not exist are refused at the door
        @test_throws ArgumentError build_ecco_explorer(; adapter = mk(dir), statistic = "median")
        @test_throws ArgumentError build_ecco_explorer(; adapter = mk(dir), month = 13)
        @test_throws ArgumentError build_ecco_explorer(; adapter = mk(dir), product = "NOPE")
        @test_throws ArgumentError build_ecco_explorer(; adapter = mk(dir), lat = 95.0)
    end

    @testset "land: an empty panel that says so, no error; then back to the ocean" begin
        app = build_ecco_explorer(; adapter = mk(dir))
        h = app.handles
        h.select_at!(-90.0, 15.0)                                   # grid point (2, 3) is land
        p = h.point_obs[]
        @test p.cell === nothing && all(isnan, h.season_y[]) && isempty(h.mean_y[]) && isempty(h.cell_xy[]) && h.req_xy[] == Point2f[(-90, 15)]
        @test occursin("Land", h.land_msg[]) && occursin("ocean only", h.land_msg[]) && h.land_label.visible[]
        @test occursin("no ocean cell", app.ax_season.title[])
        @test any(e -> occursin("Land at", e.message), h.activity[])
        h.select_at!(-30.0, 45.0)
        @test h.point_obs[].cell !== nothing && isempty(h.land_msg[]) && !h.land_label.visible[] && !any(isnan, h.season_y[]) && length(h.cell_xy[]) == 1
    end

    @testset "select_at!: a longitude in any range, a refused latitude changes nothing" begin
        app = build_ecco_explorer(; adapter = mk(dir)); h = app.handles
        h.select_at!(330.0, 45.0)                                   # 330 degE is -30
        @test h.point_obs[].cell.lon == -30.0 && h.req_state[] == (lon = 330.0, lat = 45.0)
        before = (h.req_state[], h.point_obs[], h.season_y[])
        @test h.select_at!(10.0, 95.0) === nothing
        @test h.select_at!(NaN, 10.0) === nothing
        @test (h.req_state[], h.point_obs[], h.season_y[]) == before
        @test occursin("Location must be", h.map_status[]) && any(e -> e.severity === :warning, h.activity[])
    end

    @testset "the centre: the heatmap and the marks follow in place, a bad text changes nothing" begin
        app = build_ecco_explorer(; adapter = mk(dir)); h = app.handles
        @test h.centre[] == -160.0 && h.frame_state[][2] == sort(h.frame_state[][2])
        z0 = copy(h.map_obs.z[])
        h.set_centre!(180.0)                                        # the map shows 0 ... 360: -30 is drawn at 330
        @test h.centre[] == 180.0 && h.req_xy[] == Point2f[(330, 40)] && h.cell_xy[] == Point2f[(330, 45)]
        @test issorted(h.frame_state[][2]) && minimum(h.frame_state[][2]) >= 0 && maximum(h.frame_state[][2]) < 360 && isequal(h.map_obs.z[], z0)   # the data are not re-read or moved
        @test h.centre_box.stored_string[] == "180"
        h.apply_centre!("200")                                      # 200 is -160: the box shows the value in use
        @test h.centre[] == -160.0 && h.centre_box.displayed_string[] == "-160" && h.req_xy[] == Point2f[(-30, 40)]
        # typing in the box (text, then Enter or leaving it): the box ends on the value in use, also when nothing changes or the text is bad
        h.centre_box.displayed_string[] = "200"; h.centre_box.stored_string[] = "200"
        @test h.centre[] == -160.0 && h.centre_box.displayed_string[] == "-160" && h.centre_box.stored_string[] == "-160"       # the same centre typed another way
        h.centre_box.displayed_string[] = "not a longitude"; h.centre_box.stored_string[] = "not a longitude"
        @test h.centre[] == -160.0 && h.centre_box.displayed_string[] == "-160" && any(e -> e.severity === :warning, h.activity[])
        h.centre_box.displayed_string[] = "90"; blur!(h.centre_box)                                                            # leaving the box applies the text
        @test h.centre[] == 90.0 && h.centre_box.displayed_string[] == "90"
        h.apply_centre!("default")
        h.apply_centre!("")                                         # empty is the default
        @test h.centre[] == explorer_default_centre()
        # a figure built centred elsewhere starts there
        @test build_ecco_explorer(; adapter = mk(dir), centre = 20.0).handles.centre[] == 20.0
    end

    @testset "M3: Select point, Accept, the Location box; a click outside the mode selects nothing" begin
        app = build_ecco_explorer(; adapter = mk(dir)); h = app.handles; fig = app.fig
        colorbuffer(fig)                                                       # the first layout pass: a click needs the axis to have its place on the canvas
        btn(label) = only(filter(b -> b isa Makie.Button && b.label[] == label, fig.content))
        id = objectid(fig); nblocks = length(fig.content); nmap = length(app.ax_map.scene.plots); nseason = length(app.ax_season.scene.plots)
        # the tools: Select point, Accept and the Location box are drawn; the polygon blocks exist but are hidden and take no room (the polygon mean is M5)
        @test EM.block_visible(btn("Select point")) && EM.block_visible(btn("Accept")) && EM.block_visible(h.loc_box)
        @test all(l -> !EM.block_visible(btn(l)), ("Draw polygon", "Close", "Undo", "Clear"))
        note = only(filter(b -> b isa Makie.Label && occursin("no vertices", b.text[]), EM.blocks_of(h.g_sel)))
        @test !EM.block_visible(note)                                                               # the polygon note is hidden too
        @test h.tools.grid.rowsizes[2] == Fixed(0) && h.tools.grid.rowsizes[3] == Fixed(0) && h.g_sel.rowsizes[2] == Fixed(0)   # and the hidden rows take no room
        @test h.loc_box.stored_string[] == "-30, 40" && h.tools.mode[] === :none && in_canvas(fig, [app.ax_map, app.ax_season, h.loc_box, btn("Select point"), btn("Accept")])
        start = (lon = -30.0, lat = 40.0)
        # outside a mode a click on the map selects and proposes nothing
        click_map!(app, -210.0, -15.0)
        @test h.req_state[] == start && isempty(h.pending_xy[]) && h.loc_box.stored_string[] == "-30, 40" && h.point_obs[].cell.i == 3
        # Accept with nothing proposed says what to do and changes nothing
        before = (h.req_state[], h.point_obs[])
        btn("Accept").clicks[] += 1
        @test occursin("click the map first", h.map_status[]) && (h.req_state[], h.point_obs[]) == before
        # point mode: a click only PROPOSES (display -210 is 150 degE); the request, the curve and the cell ring have not moved
        btn("Select point").clicks[] += 1
        @test h.tools.mode[] === :point
        click_map!(app, -210.0, -15.0)
        @test near(h.pending_xy[], Point2f[(-210, -15)]) && h.req_state[] == start && h.loc_box.stored_string[] == "150, -15"
        @test h.point_obs[].cell.i == 3 && h.cell_xy[] == Point2f[(-30, 45)] && h.req_xy[] == Point2f[(-30, 40)]
        # a second click replaces the proposal
        click_map!(app, -270.0, 15.0)
        @test near(h.pending_xy[], Point2f[(-270, 15)]) && h.loc_box.stored_string[] == "90, 15"
        click_map!(app, -210.0, -15.0)
        # Accept applies it: the request, the cell, the curve, the marks and the box follow; the proposal is gone
        btn("Accept").clicks[] += 1
        @test isempty(h.pending_xy[]) && isapprox(h.req_state[].lat, -15.0; atol = 1e-3) && isapprox(mod(h.req_state[].lon, 360), 150.0; atol = 1e-3)
        @test h.point_obs[].cell.i == 6 && h.point_obs[].cell.lon == 150.0 && h.season_y[] == [10.0 + k + 6 for k in 1:12]
        @test h.cell_xy[] == Point2f[(-210, -15)] && h.loc_box.stored_string[] == "150, -15" && h.tools.mode[] === :point
        @test any(e -> occursin("Seasonal cycle at the ocean cell", e.message), h.activity[])
        # a proposal on land is accepted like any other, and gives the land state
        click_map!(app, -90.0, 15.0)                                         # grid point (2, 3) is land
        @test near(h.pending_xy[], Point2f[(-90, 15)]) && h.loc_box.stored_string[] == "-90, 15" && h.point_obs[].cell.i == 6
        btn("Accept").clicks[] += 1
        @test h.point_obs[].cell === nothing && isempty(h.cell_xy[]) && near(h.req_xy[], Point2f[(-90, 15)]) && h.land_label.visible[] && all(isnan, h.season_y[])
        # leaving the mode drops a proposal and the box shows the location in use again; then a click selects nothing again
        click_map!(app, -100.0, 0.0)
        @test length(h.pending_xy[]) == 1 && h.loc_box.stored_string[] == "-100, 0"
        btn("Click map…").clicks[] += 1
        @test h.tools.mode[] === :none && isempty(h.pending_xy[]) && h.loc_box.stored_string[] == "-90, 15"
        click_map!(app, -100.0, 0.0)
        @test isempty(h.pending_xy[]) && isapprox(h.req_state[].lon, -90.0; atol = 1e-3) && isapprox(h.req_state[].lat, 15.0; atol = 1e-3)
        # a proposal stays at the same place on the Earth when the map is re-centred: display -330 is 30 degE with the centre at -160, and display 30 with the centre at 20
        btn("Select point").clicks[] += 1
        click_map!(app, -330.0, 15.0)
        @test near(h.pending_xy[], Point2f[(-330, 15)]) && h.loc_box.stored_string[] == "30, 15"
        h.set_centre!(20.0); colorbuffer(fig)
        @test near(h.pending_xy[], Point2f[(30, 15)]) && h.loc_box.stored_string[] == "30, 15"
        btn("Accept").clicks[] += 1
        @test near(h.req_xy[], Point2f[(30, 15)]) && h.point_obs[].cell.i == 4 && h.point_obs[].cell.lon == 30.0 && h.point_obs[].cell.lat == 15.0
        btn("Click map…").clicks[] += 1
        # a click is read in the frame of the centre in use: with the centre at 20 the map shows -160 ... 200, so display 100 is 100 degE (with the centre at -160 it would be -260)
        btn("Select point").clicks[] += 1
        click_map!(app, 100.0, -15.0)
        @test near(h.pending_xy[], Point2f[(100, -15)]) && h.loc_box.stored_string[] == "100, -15"
        click_map!(app, 190.0, -15.0)                                                                # display 190 is -170 degE: the box shows it wrapped
        @test near(h.pending_xy[], Point2f[(190, -15)]) && h.loc_box.stored_string[] == "-170, -15"
        btn("Click map…").clicks[] += 1; h.set_centre!(-160.0)
        # the figure is the same figure: nothing was rebuilt by any of this
        @test objectid(fig) == id && length(fig.content) == nblocks && length(app.ax_map.scene.plots) == nmap && length(app.ax_season.scene.plots) == nseason
    end

    @testset "M3: the typed location (Enter, or leaving the box), bad texts, and a resize" begin
        app = build_ecco_explorer(; adapter = mk(dir)); h = app.handles; fig = app.fig
        id = objectid(fig); nblocks = length(fig.content)
        typed(txt) = (h.loc_box.displayed_string[] = txt; h.loc_box.stored_string[] = txt)
        typed("150, -15")                                                   # Enter
        @test h.point_obs[].cell.i == 6 && h.loc_box.stored_string[] == "150, -15" && h.req_xy[] == Point2f[(-210, -15)]
        typed("-90 15")                                                     # a space separates too; land; the box shows the value in use, written the standard way
        @test h.point_obs[].cell === nothing && h.loc_box.stored_string[] == "-90, 15" && h.loc_box.displayed_string[] == "-90, 15"
        typed("330; 45"); @test h.point_obs[].cell.i == 3 && h.loc_box.stored_string[] == "-30, 45"          # 330 degE is -30
        good = (h.req_state[], h.point_obs[])
        typed("not a place")
        @test (h.req_state[], h.point_obs[]) == good && h.loc_box.stored_string[] == "-30, 45" && h.loc_box.displayed_string[] == "-30, 45"
        @test any(e -> e.severity === :warning && occursin("Location must be two numbers", e.message), h.activity[]) && occursin("Location must be two numbers", h.map_status[])
        typed("10, 95")                                                     # a latitude outside the globe
        @test (h.req_state[], h.point_obs[]) == good && h.loc_box.stored_string[] == "-30, 45" && occursin("between -90 and 90", h.map_status[])
        typed("1, 2, 3"); @test (h.req_state[], h.point_obs[]) == good && h.loc_box.stored_string[] == "-30, 45"
        nlog = length(h.activity[])
        typed("");        @test (h.req_state[], h.point_obs[]) == good && h.loc_box.stored_string[] == "-30, 45" && h.loc_box.displayed_string[] == "-30, 45"   # an emptied box
        @test length(h.activity[]) == nlog                                  # gets the location in use back without a warning
        h.loc_box.displayed_string[] = "90, 15"; blur!(h.loc_box)           # leaving the box applies the text, as Enter does
        @test h.point_obs[].cell.i == 5 && h.point_obs[].cell.lon == 90.0 && h.loc_box.stored_string[] == "90, 15"
        h.loc_box.displayed_string[] = "junk"; blur!(h.loc_box)
        @test h.loc_box.stored_string[] == "90, 15" && h.loc_box.displayed_string[] == "90, 15"
        # a map selection by code writes the box too
        h.select_at!(-150.0, -45.0); @test h.loc_box.stored_string[] == "-150, -45"
        # resize: the same figure, nothing clipped, nothing rebuilt
        blocks() = [app.ax_map, app.ax_season, h.cbar, h.product_menu, h.stat_menu, h.cmap_menu, h.centre_box, h.loc_box]
        for (w, hh) in ((900, 600), (1500, 900), (1200, 760))
            resize!(fig, w, hh); colorbuffer(fig)
            @test size(fig.scene) == (w, hh) && in_canvas(fig, blocks()) && objectid(fig) == id && length(fig.content) == nblocks
        end
    end

    @testset "the slots come from the axis, not from a hard-coded 12" begin
        app = build_ecco_explorer(; adapter = mkday(dir)); h = app.handles
        @test length(h.season_x[]) == 366 && length(h.point_obs[].values) == 366 && h.point_obs[].slots == 1:366
        @test occursin("day", app.ax_season.xlabel[]) && !occursin("month", app.ax_season.xlabel[])
        @test h.month_label.text[] == "Day:" && length(h.month_menu.options[]) == 366
        @test app.ax_season.xticks[] == Makie.automatic && length(h.names_short) == 366                 # no 12 ticks, no J to D, on a 366-slot axis
        h.stat_menu.i_selected[] = 3; h.month_menu.i_selected[] = 200
        @test h.month_mark[] == [200.0]
        @test_throws ArgumentError build_ecco_explorer(; adapter = mkday(dir), month = 367)
    end

    @testset "the text functions on their own" begin
        m = (title = "T (u)", statistic = "mean", month = nothing)
        names = ["Jan", "Feb"]
        @test ECCOText.map_title(m, names) == "T (u), climatological mean"
        @test ECCOText.map_title(merge(m, (statistic = "std",)), names) == "T (u), standard deviation"
        @test ECCOText.map_title(merge(m, (statistic = "mon", month = 2)), names) == "T (u), Feb climatology"
        @test_throws ArgumentError ECCOText.statistic_words("median", nothing, names)
        @test ECCOText.season_xlabel(TA.CyclicAxis(:month)) == "calendar month (the seasonal cycle of the climatology, not a time series)"
        @test occursin("day", ECCOText.season_xlabel(TA.CyclicAxis(:day)))
        pl = (requested = (lon = -90.0, lat = 15.0), cell = nothing, title = "T (u)")
        @test ECCOText.land_text(pl) == "Land: no ocean cell near 90°W, 15°N.\nThe seasonal cycle exists over the ocean only."
        @test ECCOText.point_title(pl) == "T (u): no ocean cell near 90°W, 15°N"
        @test ECCOText.point_title((title = "T (u)", cell = (lon = -30.5, lat = 39.93), requested = (lon = -30.0, lat = 40.0))) == "T (u): seasonal cycle at 30.5°W, 39.93°N"
    end

    @testset "M4a: the Time axis line and Details, as plain text" begin
        ax = TA.CyclicAxis(:month; reference = (Date(1992, 1, 1), Date(2017, 12, 31)))
        @test ECCOText.time_axis_line(ax) == "Time axis: 12 monthly slots, climatology 1992-2017 (years taken from the solution name; the files do not store them); calendar months, file stamps not used; provenance: assumed"
        @test ECCOText.time_axis_line(TA.CyclicAxis(:month)) == "Time axis: 12 monthly slots, climatology period not known; calendar months, file stamps not used; provenance: assumed"
        @test ECCOText.time_axis_line(TA.CyclicAxis(:day)) == "Time axis: 366 daily slots, climatology period not known; calendar days, file stamps not used; provenance: assumed"
        @test !occursin("do not store", ECCOText.time_axis_line(ax; provenance = :declared)) && occursin("provenance: declared", ECCOText.time_axis_line(ax; provenance = :declared))
        @test ECCOText.record_text(312) == "312 monthly records, 26 whole years"
        @test ECCOText.record_text(531) == "531 monthly records, 44 years and 3 months (not whole years)"
        @test ECCOText.record_text(529) == "529 monthly records, 44 years and 1 month (not whole years)"
        @test occursin("not known", ECCOText.record_text(nothing))
        names = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
        kw = (solution = "ECCO4R4", folder = "/data/ECCO4R4-stdiags", product = (name = "THETA_k01", longname = "Potential Temperature (degree C) at level 01"), statistic = "mean", month = 1,
              slot_names = names, grid = (nlon = 720, nlat = 360, step = 0.5, convention = :signed), centre = "160°W (edge 20°E)", request = (lon = -30.0, lat = 40.0),
              point = (cell = (lon = -30.25, lat = 40.25),), axis = ax, provenance = :assumed, axis_source = "declared", records = 312, std_note = "STDNOTE")
        t = ECCOText.details_text(; kw...)
        L = split(t, '\n')
        for want in ("Solution: ECCO4R4", "Folder: /data/ECCO4R4-stdiags (read only)", "Product: THETA_k01, Potential Temperature (degree C) at level 01", "Statistic: climatological mean",
                     "Grid: 720 x 360, 0.5° steps, longitudes signed (-180 to 180)", "Request: 30°W, 40°N", "Ocean cell: 30.25°W, 40.25°N (native grid cell nearest to the request)",
                     "Records: 312 monthly records, 26 whole years", "Stored mean and std: over all records of the solution.", "Axis source: declared", "STDNOTE")
            @test want in L
        end
        @test any(startswith("Time axis: 12 monthly slots, climatology 1992-2017"), L) && any(l -> occursin("not a time series", l), L)
        @test !any(l -> occursin("one more record", l), L)                                             # whole years: no weighting sentence
        t2 = ECCOText.details_text(; kw..., records = 531)
        @test occursin("Jan to Mar have one more record than the other months, so the stored mean is a weighted average", t2)
        @test occursin("Jan has one more record", ECCOText.details_text(; kw..., records = 313)) && occursin("Jan to Feb have one more record", ECCOText.details_text(; kw..., records = 314))
        @test occursin("Statistic: Jul climatology (one month of the climatology)", ECCOText.details_text(; kw..., statistic = "mon", month = 7))
        @test occursin("Ocean cell: none (land)", ECCOText.details_text(; kw..., point = (cell = nothing,))) && occursin("Request: none yet", ECCOText.details_text(; kw..., request = nothing, point = nothing))
        @test occursin("longitudes unsigned (0 to 360)", ECCOText.details_text(; kw..., grid = (nlon = 4, nlat = 2, step = 90.0, convention = :unsigned)))
        @test occursin("not known", ECCOText.details_text(; kw..., records = nothing)) && !occursin("one more record", ECCOText.details_text(; kw..., records = nothing))
        @test occursin("climatology period not known", ECCOText.details_text(; kw..., axis = TA.CyclicAxis(:month)))
        long = "/very/long/path/" * "x"^80 * "/ECCO4R4-stdiags"
        @test occursin("…", ECCOText.details_text(; kw..., folder = long)) && !occursin(long, ECCOText.details_text(; kw..., folder = long))         # a long folder is clipped, as in the OISST Details
    end

    @testset "M4a: the Details and Activity groups: one open at a time, nothing clipped, nothing rebuilt" begin
        app = build_ecco_explorer(; adapter = mk(dir)); h = app.handles; fig = app.fig
        colorbuffer(fig)
        win_blocks(w) = [w.label, w.up, w.down, w.hint]
        # at the start both are closed: their windows are not drawn and take no room
        @test h.group_index == (exports = 1, details = 2, activity = 3)
        @test h.open_group[] === nothing && [b.label[] for b in h.group_btns] == ["▸ Export", "▸ Details", "▸ Activity"]
        @test !any(EM.block_visible, win_blocks(h.details_win)) && !any(EM.block_visible, win_blocks(h.activity_win))
        @test h.details_win.label.height[] == 0 && h.activity_win.label.height[] == 0
        nblocks = length(fig.content); id = objectid(fig)
        exp_blocks = collect(values(h.export_btns))
        @test !any(EM.block_visible, exp_blocks)                                                # the Export buttons are not drawn while the group is closed
        for k in 1:3
            h.group_btns[k].clicks[] += 1                                                       # a click on the header
            colorbuffer(fig)
            @test h.open_group[] == k && [b.label[] for b in h.group_btns] == [i == k ? "▾ " * n : "▸ " * n for (i, n) in enumerate(("Export", "Details", "Activity"))]
            this, other = k == 2 ? (h.details_win, h.activity_win) : k == 3 ? (h.activity_win, h.details_win) : (nothing, nothing)
            if k == 1                                                                           # Export: the five buttons, and neither window
                @test all(EM.block_visible, exp_blocks) && !any(EM.block_visible, win_blocks(h.details_win)) && !any(EM.block_visible, win_blocks(h.activity_win))
                @test h.details_win.label.height[] == 0 && h.activity_win.label.height[] == 0
            else
                @test all(EM.block_visible, win_blocks(this)) && !any(EM.block_visible, win_blocks(other)) && !any(EM.block_visible, exp_blocks)       # one open at a time
                @test this.label.height[] == this.height && other.label.height[] == 0
            end
            blocks = vcat(k == 1 ? exp_blocks : win_blocks(this), h.group_btns, [app.ax_map, app.ax_season, h.cbar, h.product_menu, h.stat_menu, h.cmap_menu, h.centre_box, h.loc_box])
            @test in_canvas(fig, blocks)                                                       # the open group lies inside the canvas
            cb = h.controls.layoutobservables.computedbbox[]
            @test cb.origin[2] >= -0.5 && cb.origin[2] + cb.widths[2] <= size(fig.scene)[2] + 0.5
            mb = app.ax_map.layoutobservables.computedbbox[]
            @test cb.origin[2] + cb.widths[2] <= size(fig.scene)[2] + 0.5 && cb.origin[2] >= mb.origin[2] - app.ax_map.layoutobservables.protrusions[].bottom - 150   # the column does not run into the seasonal panel's title
        end
        h.group_btns[3].clicks[] += 1                                                           # a second click closes it
        @test h.open_group[] === nothing && !any(EM.block_visible, win_blocks(h.activity_win)) && h.activity_win.label.height[] == 0
        @test objectid(fig) == id && length(fig.content) == nblocks
    end

    @testset "M4a: Details follows the product, the statistic, the month, the request and the centre, in place" begin
        app = build_ecco_explorer(; adapter = mk(dir; records = 531), product = "THETA_k01"); h = app.handles; fig = app.fig
        d() = h.details_text[]
        @test occursin("Product: THETA_k01, Potential Temperature", d()) && occursin("Statistic: climatological mean", d()) && occursin("Request: 30°W, 40°N", d())
        @test occursin("Ocean cell: 30°W, 45°N", d()) && occursin("531 monthly records, 44 years and 3 months", d()) && occursin("Jan to Mar have one more record", d())
        @test occursin("climatology 1992-2017 (years taken from the solution name", d()) && occursin("Folder: ", d()) && occursin("Solution: ECCO4R4", d())
        h.product_menu.i_selected[] = 2
        @test occursin("Product: SSH, Free Surface Height (m)", d())
        h.stat_menu.i_selected[] = 3; h.month_menu.i_selected[] = 7
        @test occursin("Statistic: Jul climatology", d())
        h.stat_menu.i_selected[] = 2
        @test occursin("Statistic: standard deviation", d())
        h.select_at!(150.0, -15.0)
        @test occursin("Request: 150°E, 15°S", d()) && occursin("Ocean cell: 150°E, 15°S", d())
        h.select_at!(-90.0, 15.0)                                                               # land
        @test occursin("Request: 90°W, 15°N", d()) && occursin("Ocean cell: none (land)", d())
        h.set_centre!(20.0)
        @test occursin("Map centre: 20°E (edge 160°W)", d())
        # the shown window holds the text, and a long text can be scrolled
        h.group_btns[h.group_index.details].clicks[] += 1; colorbuffer(fig)
        @test h.details_win.label.text[] isa String && occursin("Solution: ECCO4R4", h.details_win.label.text[])
        # the record count came from the adapter once, not at every change; with no count the text says so
        @test h.nrec == 531
        @test occursin("number of records not known", build_ecco_explorer(; adapter = mk(dir; records = nothing)).handles.details_text[])
        # a failing record reader is a warning in Activity, not a crash
        bad = build_ecco_explorer(; adapter = mk(dir; record_reader = _ -> error("boom"))).handles
        @test bad.nrec === nothing && any(e -> e.severity === :warning && occursin("Record count not read", e.message), bad.activity[])
        # a 366-slot axis: no month wording, no weighting sentence
        t = build_ecco_explorer(; adapter = mkday(dir)).handles.details_text[]
        axis_line = first(filter(l -> startswith(l, "Time axis:"), split(t, '\n')))
        @test occursin("366 daily slots", axis_line) && !occursin("month", axis_line)
    end

    @testset "M4a: Activity shows what happened, newest first" begin
        app = build_ecco_explorer(; adapter = mk(dir)); h = app.handles
        @test h.activity_lines_obs[] == ["No events yet."]
        h.select_at!(150.0, -15.0)
        h.select_at!(-90.0, 15.0)                                                               # land
        h.select_at!(0.0, 123.0)                                                                # refused: a warning
        h.set_centre!(20.0)
        L = h.activity_lines_obs[]
        @test occursin("Map centred on", L[1]) && occursin("Location must be", L[2]) && occursin("Land at", join(L[3:end], " ")) && occursin("Seasonal cycle at the ocean cell", join(L, " "))
        @test findfirst(l -> occursin("Land at", l), L) < findfirst(l -> occursin("Seasonal cycle at the ocean cell", l), L)       # newest first
        h.group_btns[h.group_index.activity].clicks[] += 1; colorbuffer(app.fig)
        @test occursin("Map centred on", h.activity_win.label.text[]) && h.activity_win.offset[] == 0
        h.activity_win.offset[] = 3
        h.log_activity!(:info, "a new entry")
        @test h.activity_win.offset[] == 0 && occursin("a new entry", h.activity_win.label.text[])         # a new entry brings the window back to the top
        for k in 1:60; h.log_activity!(:info, "entry $k"); end
        @test length(h.activity[]) == 50                                                          # the log is capped by ExplorerCore
    end

    # ---- M4b: exports ----
    JLD2m = Climatology.JLD2
    png_ok(f) = isfile(f) && filesize(f) > 1000 && read(f, 8) == UInt8[0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]
    function wait_for(f; t = 120.0)
        t0 = time(); while !f() && time() - t0 < t; sleep(0.1); end
        return f()
    end
    diag(parent) = (d = joinpath(parent, "ECCO4R4-stdiags"); mkpath(d); d)

    @testset "M4b: each export writes one ecco_ file in the output folder, and nothing before" begin
        parent = mktempdir(); data = diag(parent); out = joinpath(mktempdir(), "exports")
        app = build_ecco_explorer(; adapter = mk(data), output_dir = out); h = app.handles
        @test h.out_check.ok && !ispath(out)                                                    # building creates nothing
        @test h.group_index.exports == 1 && collect(keys(h.export_btns)) == [:dashboard, :dashboard_clean, :map, :seasonal, :data]
        @test [b.label[] for b in values(h.export_btns)] == ["Save dashboard as PNG", "Save clean dashboard PNG", "Save map as PNG", "Save seasonal cycle as PNG", "Save data snapshot (JLD2)"]
        want = Dict(:dashboard => "ecco_dashboard_ECCO4R4_THETA_k01_mean.png", :dashboard_clean => "ecco_dashboard_clean_ECCO4R4_THETA_k01_mean.png", :map => "ecco_map_ECCO4R4_THETA_k01_mean.png",
                    :seasonal => "ecco_seasonal_ECCO4R4_THETA_k01_30W_45N.png", :data => "ecco_data_ECCO4R4_THETA_k01_mean_30W_45N.jld2")
        for k in (:dashboard, :dashboard_clean, :map, :seasonal, :data)
            before = isdir(out) ? readdir(out) : String[]
            r = h.run_export(k)
            @test r.ok && !r.refused && basename(r.file) == want[k] && r.message == "Saved " * want[k]
            @test (isdir(out) ? setdiff(readdir(out), before) : String[]) == [want[k]]          # exactly one new file
            k === :data || @test png_ok(r.file)
        end
        @test readdir(out) == sort(collect(values(want)))
        @test read(joinpath(out, want[:dashboard])) != read(joinpath(out, want[:dashboard_clean]))      # the clean one is not the displayed figure
        # the map and the seasonal panel are crops of the figure, not the whole of it
        pw(f) = Int(reinterpret(UInt32, reverse(read(f, 24)[17:20]))[1])
        @test pw(joinpath(out, want[:map])) < pw(joinpath(out, want[:dashboard])) && pw(joinpath(out, want[:seasonal])) < pw(joinpath(out, want[:dashboard]))
        # the snapshot read back: the map, the selection, the display and the cycle of the fake adapter
        r = JLD2m.load(joinpath(out, want[:data]))
        @test sort(collect(keys(r))) == ["cycle", "display", "map", "meta", "selection"] && r["meta"]["contents"] == ["cycle", "display", "map", "selection"]
        @test r["meta"]["dataset"] == "ecco_standard_analysis" && r["meta"]["solution"] == "ECCO4R4" && r["meta"]["folder"] == "ECCO4R4-stdiags" && r["meta"]["records"] == 312
        @test r["cycle"]["values"] == [10.0 + k + 3 for k in 1:12] && r["cycle"]["slot"] == collect(1:12) && r["cycle"]["cell_centre"] == [-30.0, 45.0] && r["cycle"]["slot_names"] == h.names_long
        @test r["selection"]["requested"] == [-30.0, 40.0] && r["selection"]["cell_centre"] == [-30.0, 45.0]
        @test all(==(100.0), filter(!isnan, vec(r["map"]["field"]))) && size(r["map"]["field"]) == (6, 4) && r["map"]["product"] == "THETA_k01" && r["display"]["centre"] == -160.0
        @test !occursin(parent, repr(r)) && !occursin(data, repr(r)) && !occursin(out, repr(r))          # no path of the machine in the file
        @test r["meta"]["package_version"] == string(pkgversion(Climatology))
        # the name follows the state: product, statistic, month and place
        h.stat_menu.i_selected[] = 3; h.month_menu.i_selected[] = 7; h.select_at!(150.0, -15.0)
        @test h.export_map_name() == "ecco_map_ECCO4R4_THETA_k01_mon_Jul.png" && h.export_seasonal_name() == "ecco_seasonal_ECCO4R4_THETA_k01_150E_15S.png"
        @test h.export_data_name() == "ecco_data_ECCO4R4_THETA_k01_mon_Jul_150E_15S.jld2" && h.export_dashboard_name(clean = true) == "ecco_dashboard_clean_ECCO4R4_THETA_k01_mon_Jul.png"
        s = h.data_snapshot()
        @test s["map"]["month"] == 7 && s["map"]["slot_name"] == "Jul" && s["map"]["statistic"] == "mon" && all(==(307.0), filter(!isnan, vec(s["map"]["field"])))
        h.stat_menu.i_selected[] = 1
        @test !haskey(h.data_snapshot()["map"], "month")
        # Details names the folder and the last export (the file name only)
        @test occursin("Output folder: ", h.details_text[]) && occursin("Last export: none yet", h.details_text[])        # run_export alone does not set the last export: the button does
        h.last_export[] = joinpath(out, "ecco_map_x.png")
        @test occursin("Last export: ecco_map_x.png", h.details_text[]) && !occursin("Last export: " * out, h.details_text[])
    end

    @testset "M4b: the buttons run an export, once at a time, and say so in Activity" begin
        parent = mktempdir(); data = diag(parent); out = joinpath(mktempdir(), "exports")
        app = build_ecco_explorer(; adapter = mk(data), output_dir = out); h = app.handles
        h.export_btns.map.clicks[] += 1
        @test wait_for(() -> !h.export_busy[] && isdir(out) && !isempty(readdir(out)))
        @test readdir(out) == ["ecco_map_ECCO4R4_THETA_k01_mean.png"] && basename(h.last_export[]) == "ecco_map_ECCO4R4_THETA_k01_mean.png"
        @test h.map_status[] == "Saved ecco_map_ECCO4R4_THETA_k01_mean.png" && any(e -> e.severity === :info && occursin("saved ecco_map_", e.message), h.activity[])
        @test occursin("Last export: ecco_map_ECCO4R4_THETA_k01_mean.png", h.details_text[]) && occursin(basename(out), h.details_text[])
        @test !occursin(parent, join(e.message for e in h.activity[]))                           # Activity shows the file name, not the folder of the data
        # a second export while one runs: refused, nothing is written
        h.export_busy[] = true
        h.export_btns.data.clicks[] += 1
        @test readdir(out) == ["ecco_map_ECCO4R4_THETA_k01_mean.png"] && h.export_busy[]
        @test any(e -> e.severity === :refusal && occursin("an export is already running", e.message), h.activity[]) && occursin("already running", h.map_status[])
        h.export_busy[] = false
        h.export_btns.data.clicks[] += 1
        @test wait_for(() -> !h.export_busy[] && length(readdir(out)) == 2)
        @test sort(readdir(out)) == ["ecco_data_ECCO4R4_THETA_k01_mean_30W_45N.jld2", "ecco_map_ECCO4R4_THETA_k01_mean.png"]
        @test !h.export_busy[]                                                                    # the guard is released after a success ...
        h.export_btns.seasonal.clicks[] += 1; h.export_btns.dashboard.clicks[] += 1             # ... and a click while busy does not queue a second export
        @test wait_for(() -> !h.export_busy[])
        @test length(readdir(out)) == 3
    end

    @testset "M4b: a refused output folder or file name writes nothing, says why, and the diagnostics folder is protected" begin
        parent = mktempdir(); data = diag(parent); write(joinpath(data, "keep.txt"), "x")
        keep = readdir(data)
        function refused(dir; protected = ())
            app = build_ecco_explorer(; adapter = mk(data), output_dir = dir, protected = protected); h = app.handles
            r = h.run_export(:map); rd = h.run_export(:data)
            h.export_btns.map.clicks[] += 1; wait_for(() -> !h.export_busy[]); sleep(0.2)
            return (; h, r, rd)
        end
        for dir in (data, joinpath(data, "inside"), parent)                                     # is, lies inside, contains the diagnostics folder
            o = refused(dir)
            @test !o.h.out_check.ok && !o.r.ok && o.r.refused && !o.rd.ok && startswith(o.r.message, "Not saved: ") && o.r.file == ""
            @test readdir(data) == keep && !ispath(joinpath(data, "inside")) && readdir(parent) == ["ECCO4R4-stdiags"]
            @test any(e -> e.severity === :refusal && startswith(e.message, "Save map as PNG: Not saved"), o.h.activity[]) && isempty(o.h.last_export[])
            @test occursin("refused", o.h.details_text[])
        end
        extra = mkpath(joinpath(mktempdir(), "lldiag")); o = refused(joinpath(extra, "o"); protected = (extra,))         # a folder of `protected`
        @test !o.r.ok && o.r.refused && !ispath(joinpath(extra, "o"))
        for bad in ("", "   ")
            o = refused(bad); @test !o.r.ok && o.r.refused && !o.h.out_check.ok
        end
        # a file where the folder should be
        f = joinpath(mktempdir(), "afile"); write(f, "x"); o = refused(joinpath(f, "sub"))
        @test !o.r.ok && o.r.refused && isfile(f)
        # a file name that is a symbolic link, or a folder, is not overwritten
        out = mktempdir(); app = build_ecco_explorer(; adapter = mk(data), output_dir = out); h = app.handles
        target = joinpath(mktempdir(), "target.png"); write(target, "ORIGINAL")
        symlink(target, joinpath(out, "ecco_map_ECCO4R4_THETA_k01_mean.png")); mkdir(joinpath(out, "ecco_data_ECCO4R4_THETA_k01_mean_30W_45N.jld2"))
        r1 = h.run_export(:map); r2 = h.run_export(:data)
        @test !r1.ok && r1.refused && occursin("symbolic link", r1.message) && read(target, String) == "ORIGINAL"
        @test !r2.ok && r2.refused && occursin("folder", r2.message) && isdir(joinpath(out, "ecco_data_ECCO4R4_THETA_k01_mean_30W_45N.jld2")) && isempty(readdir(joinpath(out, "ecco_data_ECCO4R4_THETA_k01_mean_30W_45N.jld2")))
        # an older file of the same name is replaced by the new one, whole
        out2 = mktempdir(); app2 = build_ecco_explorer(; adapter = mk(data), output_dir = out2); w = joinpath(out2, "ecco_map_ECCO4R4_THETA_k01_mean.png"); write(w, "old")
        @test app2.handles.run_export(:map).ok && png_ok(w) && !any(startswith(".tmp_"), readdir(out2))
    end

    @testset "M4b: the default output folder is resolved by ECCOExport, and a folder from the argument wins" begin
        d = mktempdir(); data = diag(d); envdir = joinpath(mktempdir(), "from_env")
        withenv("ECCO_EXPLORER_OUTPUT" => envdir) do
            h = build_ecco_explorer(; adapter = mk(data)).handles
            @test h.out_check.ok && endswith(h.out_check.dir, "from_env") && !ispath(envdir) && occursin("ENV ECCO_EXPLORER_OUTPUT", h.details_text[])
            h2 = build_ecco_explorer(; adapter = mk(data), output_dir = joinpath(mktempdir(), "arg")).handles
            @test endswith(h2.out_check.dir, "arg") && occursin("argument of build_ecco_explorer", h2.details_text[])
        end
        withenv("ECCO_EXPLORER_OUTPUT" => data) do                                                  # the variable names the data folder: refused, nothing replaces it
            h = build_ecco_explorer(; adapter = mk(data)).handles
            @test !h.out_check.ok && !h.run_export(:map).ok && readdir(data) == String[]
        end
    end

    @testset "M4b: nothing to save: no map, a point on land, no point" begin
        parent = mktempdir(); data = diag(parent); out = joinpath(mktempdir(), "o")
        nomap = build_ecco_explorer(; adapter = ECCOAdapterData(data; solution = "ECCO4R4", P = fake_P(), map_data = X -> error("boom"), point_series = fake_series(12), nearest = fake_nearest, record_reader = _ -> 312), output_dir = out).handles
        for k in (:map, :dashboard, :dashboard_clean, :data)
            r = nomap.run_export(k); @test !r.ok && !r.refused && occursin("no map to save yet", r.message)
        end
        @test !ispath(out)
        app = build_ecco_explorer(; adapter = mk(data), output_dir = out); h = app.handles
        h.select_at!(-90.0, 15.0)                                                                   # land
        r = h.run_export(:seasonal)
        @test !r.ok && occursin("on land", r.message) && !ispath(out)
        @test h.run_export(:map).ok && h.run_export(:dashboard).ok
        rd = h.run_export(:data)
        @test rd.ok && basename(rd.file) == "ecco_data_ECCO4R4_THETA_k01_mean.jld2"                 # no place in the name
        s = JLD2m.load(rd.file)
        @test sort(collect(keys(s))) == ["display", "map", "meta", "selection"] && s["meta"]["contents"] == ["display", "map", "selection"] && !haskey(s, "cycle")
        @test s["selection"] == Dict{String,Any}("requested" => [-90.0, 15.0])
        # a request that was refused leaves the land point, and an export is still possible
        h.select_at!(0.0, 123.0)
        @test h.run_export(:map).ok
        # a bad kind never throws
        @test !h.run_export(:nothing).ok
    end

    @testset "M4b: the clean dashboard hides the controls and the status line only while it renders, and puts everything back" begin
        parent = mktempdir(); data = diag(parent); out = mktempdir()
        app = build_ecco_explorer(; adapter = mk(data), output_dir = out); h = app.handles; fig = app.fig
        h.group_btns[h.group_index.exports].clicks[] += 1; colorbuffer(fig)                      # the Export group is open: its buttons are drawn
        blocks = vcat(EM.blocks_of(h.controls), [h.status_line, app.ax_map, app.ax_season, h.cbar])
        state() = (Tuple((EM.block_visible(b), b.width[], b.height[]) for b in blocks), string(fig.layout.colsizes), string(h.controls.colsizes), string(h.controls.rowsizes), string(fig.layout.rowsizes))
        @test all(EM.block_visible, values(h.export_btns)) && EM.block_visible(h.status_line)
        s0 = state()
        r = h.run_export(:dashboard_clean)
        @test r.ok && png_ok(r.file) && state() == s0
        # and after the plain dashboard and the crops
        for k in (:dashboard, :map, :seasonal); @test h.run_export(k).ok; end
        @test state() == s0
        # the status line is hidden in the clean image: its text is not drawn. The two files differ, and the clean one is not larger than the other
        d = h.run_export(:dashboard)
        @test read(r.file) != read(d.file)
        # a status text that is long does not change the file name or the state
        h.map_status[] = ""; c_empty = read(h.run_export(:dashboard_clean).file); d_empty = read(h.run_export(:dashboard).file)      # the same file names are overwritten: read each right away
        h.map_status[] = "STATUS " ^ 30; c_long = read(h.run_export(:dashboard_clean).file); d_long = read(h.run_export(:dashboard).file)
        @test EM.block_visible(h.status_line) && h.status_line.text[] == "STATUS " ^ 30
        @test c_long == c_empty                                                                       # the status text is not in the clean image ...
        @test d_long != c_long && d_long != d_empty                                             # ... and is in the plain one
        # nothing was rebuilt
        @test fig === app.fig && in_canvas(fig, [app.ax_map, app.ax_season, h.cbar])
    end
end
