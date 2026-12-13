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
end

