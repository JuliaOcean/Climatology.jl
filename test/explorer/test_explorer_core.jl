# Unit tests of explorer_core.jl (no data, no downloads; Makie is used only if installed): julia --startup-file=no test/explorer/test_explorer_core.jl
using Test, Dates
using Climatology.OISSTExplorer.ExplorerCore   # the package module (moved to src/OISSTExplorer/)
import Climatology   # only for its JLD2 (the data snapshot test)

@testset "resolve_range" begin
    days = collect(Date(2000, 1, 1):Day(1):Date(2020, 12, 31))
    r = resolve_range("2010, 2012", days)
    @test r.kind === :range; @test days[r.lo] == Date(2010, 1, 1); @test days[r.hi] == Date(2012, 12, 31)
    r = resolve_range("2015-06, 2016-05", days)
    @test days[r.lo] == Date(2015, 6, 1); @test days[r.hi] == Date(2016, 5, 31)
    r = resolve_range("2015-06-10 to 2015-06-20", days)
    @test r.kind === :range; @test days[r.lo] == Date(2015, 6, 10); @test days[r.hi] == Date(2015, 6, 20)
    @test resolve_range("2016-02, 2016-02", days).kind === :range            # whole month, leap February
    r = resolve_range("2016-02, 2016-02", days); @test days[r.hi] == Date(2016, 2, 29)
    for t in ("", "  ", "all", "FULL", "Off")
        r = resolve_range(t, days); @test r.kind === :full; @test (r.lo, r.hi) == (1, length(days)); @test isempty(r.message)
    end
    # separators and case
    @test resolve_range("2010; 2011", days).kind === :range
    @test resolve_range("2010 – 2011", days).kind === :range
    # errors keep the range unchanged and say why
    for t in ("2010", "2010, 2011, 2012", "abc, def", "2010-13, 2011", "2010-02-30, 2011")
        r = resolve_range(t, days); @test r.kind === :error; @test occursin("Date range must be two dates", r.message)
        @test occursin("got \"$t\"", r.message)
    end
    r = resolve_range("2012, 2010", days); @test r.kind === :error; @test occursin("must not be after", r.message)
    @test occursin("2012-01-01 > 2010-12-31", r.message)
    r = resolve_range("2030, 2031", days); @test r.kind === :error; @test occursin("Fewer than two days", r.message)
    @test occursin("2000-01-01 to 2020-12-31", r.message)
    r = resolve_range("2010-01-01, 2010-01-01", days); @test r.kind === :error     # a single day is not a range
    r = resolve_range("2010-01-01, 2010-01-02", days); @test r.kind === :range; @test r.hi - r.lo == 1
end

@testset "polygon rules" begin
    P = ExplorerCore.PolyState{Tuple{Float32,Float32}}
    pt(x, y) = (Float32(x), Float32(y))
    s = P()
    @test isempty(s.verts) && !s.closed; @test poly_text(s) == "no vertices; no crossing of the 20°E edge"
    s1 = poly_add(s, pt(1, 1)); @test s.verts == []                              # the old state is untouched
    @test poly_text(s1) == "1 vertex, open; no crossing of the 20°E edge"
    s2 = poly_add(s1, pt(2, 1)); @test poly_text(s2) == "2 vertices, open; no crossing of the 20°E edge"
    c = poly_close(s2); @test !c.closed; @test c.note == "need 3+ vertices to close"
    @test poly_text(c) == "2 vertices, open; need 3+ vertices to close"
    s3 = poly_add(c, pt(2, 2)); @test s3.note == "" && length(s3.verts) == 3        # adding clears the hint
    c3 = poly_close(s3); @test c3.closed; @test c3.note == ""; @test c3.verts == s3.verts   # no repeated first vertex
    @test poly_text(c3) == "3 vertices, closed; no crossing of the 20°E edge"
    cc = poly_close(c3); @test cc.closed; @test cc.verts == c3.verts                # closing twice changes nothing
    a = poly_add(c3, pt(5, 5)); @test a.closed; @test a.verts == c3.verts; @test a.note == "closed: Undo reopens it"
    u = poly_undo(c3); @test !u.closed; @test length(u.verts) == 2; @test u.note == ""   # undo reopens and removes one vertex
    @test poly_undo(P()).verts == [] && !poly_undo(P()).closed                       # undo of nothing is harmless
    cl = poly_clear(c3); @test isempty(cl.verts) && !cl.closed && cl.note == ""
    @test poly_clear(s2).verts == []
    # works with the point type the notebook uses (Makie's Point2f); only when Makie is installed, the rules themselves need none
    if Base.find_package("Makie") !== nothing
        Point2f = Base.require(Base.PkgId(Base.UUID("ee78f7c6-11fb-53f2-987a-cfe4a2b5a57a"), "Makie")).Point2f
        Q = ExplorerCore.PolyState{Point2f}
        q = Base.invokelatest() do
            poly_add(poly_add(poly_add(Q(), Point2f(0, 0)), Point2f(1, 0)), Point2f(0, 1))
        end
        @test Base.invokelatest(poly_close, q).closed
    else
        @info "Makie not in the project: the Point2f check of the polygon rules is skipped"
    end
end

@testset "map interaction modes" begin
    @test toggle_mode(:none, :point) === :point; @test toggle_mode(:point, :point) === :none
    @test toggle_mode(:point, :polygon) === :polygon          # switching on one mode switches the other off
    @test toggle_mode(:polygon, :point) === :point; @test toggle_mode(:polygon, :polygon) === :none
    @test click_action(:none) === :nothing                    # outside a mode a click does nothing
    @test click_action(:point) === :propose_point; @test click_action(:polygon) === :add_vertex
    @test propose_point((205.3, 25.0))[1] ≈ -154.7 && propose_point((205.3, 25.0))[2] == 25.0   # display frame [-340, 20)
    @test propose_point((-155.0, 25.0))[1] ≈ -155.0           # already in the frame
    @test propose_point((365.0, 0.0))[1] ≈ 5.0                # wrapped into the frame
    @test propose_point((10.0, 95.0)) == (10.0, 89.0); @test propose_point((10.0, -95.0)) == (10.0, -89.0)
    @test accept_point([]) == (:hint, POINT_HINT)             # nothing proposed: a hint, no selection
    @test accept_point([(10.0f0, 20.0f0)]) == (:select, 10.0f0, 20.0f0)
end

@testset "contour x label" begin
    @test fmt_level(20.0) == "20.0"; @test fmt_level(1.23456) == "1.235"
    off = (("anomaly", nothing, :black, ""), ("SST", nothing, :white, ""))
    @test contour_xlabel(off) == "longitude"                                   # all off: the plain label
    @test contour_xlabel((("anomaly", nothing, :black, ""), ("SST", 20.0, :white, ""))) ==
          "longitude   |   contours: SST 20.0 °C (white)"
    both = (("anomaly", 1.5, :black, ""), ("SST", 20.0, :white, " – outside this day's range"))
    @test contour_xlabel(both) == "longitude   |   contours: anomaly 1.5 °C (black), SST 20.0 °C (white) – outside this day's range"
    @test contour_xlabel(off; base = "x") == "x"
    @test contour_xlabel(()) == "longitude"
end

@testset "polygon statistic" begin
    sq = [(10.0, 10.0), (20.0, 10.0), (20.0, 20.0), (10.0, 20.0)]            # not closed: no repeated first vertex
    # point in polygon: inside, outside, edges and vertices count as inside
    @test point_in_polygon(15, 15, sq); @test !point_in_polygon(5, 15, sq); @test !point_in_polygon(15, 25, sq)
    @test point_in_polygon(10, 15, sq); @test point_in_polygon(20, 20, sq); @test point_in_polygon(15, 10, sq)
    @test !point_in_polygon(20.0001, 15, sq)
    @test point_in_polygon(15f0, 15f0, [(Float32(a), Float32(b)) for (a, b) in sq])             # Point2f-like input
    conc = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (5.0, 3.0), (0.0, 10.0)]                      # a notch at the top
    @test point_in_polygon(2, 2, conc); @test point_in_polygon(9.5, 8, conc); @test !point_in_polygon(8, 8, conc); @test !point_in_polygon(5, 8, conc)   # (8, 8) lies in the notch
    @test point_in_polygon(5, 3, conc)                                                          # the notch vertex
    # simple or not
    @test polygon_simple(sq); @test polygon_simple(conc)
    @test !polygon_simple([(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)])                  # bowtie
    @test !polygon_simple([(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (5.0, -5.0), (0.0, 10.0)])       # an edge crosses another
    @test !polygon_simple([(0.0, 0.0), (10.0, 0.0), (5.0, 0.0)])                                  # a neighbour folds back on its edge
    @test !polygon_simple([(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (5.0, 0.0), (0.0, 10.0)])       # a vertex touches an edge
    @test !polygon_simple(sq[1:2]) && !polygon_simple(NTuple{2,Float64}[])
    # check order: what the user sees for each state of the drawing
    @test polygon_check(NTuple{2,Float64}[], false) === :no_polygon; @test polygon_check(sq[1:2], false) === :too_few
    @test polygon_check(sq, false) === :open; @test polygon_check(sq, true) === :ok
    @test polygon_check([(350.0, 0.0), (370.0, 0.0), (360.0, 10.0)], true) === :outside_range    # the 0°/360° seam
    @test polygon_check([(-10.0, 0.0), (10.0, 0.0), (0.0, 10.0)], true) === :ok                    # across 0°E is valid in the display frame
    @test polygon_check([(-350.0, 0.0), (-330.0, 0.0), (-340.0, 10.0)], true) === :outside_range   # a vertex beyond the 20°E edge (the window is -340...20)
    @test polygon_check([(-170.0, 0.0), (-150.0, 0.0), (-160.0, 10.0)], true; centre = 20.0) === :outside_range   # the old frame, -160...200: beyond the 160°W edge
    @test polygon_check([(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)], true) === :self_intersecting
    # mask: dimensions, coordinates, edges. 1° grid with centres at .5
    lon = collect(0.5:1.0:359.5); lat = collect(-89.5:1.0:89.5)
    tri = [(10.0, 10.0), (14.0, 10.0), (10.0, 14.0)]
    m = polygon_mask(lon, lat, tri)
    @test size(m) == (360, 180); @test m isa BitMatrix
    @test m[11, 101]                                            # lon 10.5 is index 11, lat 10.5 is index 101
    @test findall(m) == [CartesianIndex(i, j) for j in 1:180 for i in 1:360 if point_in_polygon(lon[i], lat[j], tri)]
    @test count(m) == 10                                        # x + y <= 24 with centres at .5: 4 + 3 + 2 + 1 (the hypotenuse counts)
    @test all(10 < lon[i] < 14 && 10 < lat[j] < 14 for (i, j) in Tuple.(findall(m)))
    m2 = polygon_mask(lon, lat, [(10.5, 10.5), (12.5, 10.5), (12.5, 12.5), (10.5, 12.5)])         # centres on the boundary
    @test count(m2) == 9
    @test count(polygon_mask(lon, lat, [(10.1, 10.1), (10.4, 10.1), (10.4, 10.4)])) == 0          # smaller than a cell
    @test count(polygon_mask(lon, lat, NTuple{2,Float64}[])) == 0
    # weighted mean on a small known grid: 3 cells, latitudes 0, 60, 60
    mk = trues(2, 2); la = [0.0, 60.0]
    f = Float32[1 3; 5 7]                                       # field[i, j]: j=1 at lat 0, j=2 at lat 60
    r = masked_mean(mk, la, f)
    @test r.n_valid == 4 && r.n_inside == 4
    @test r.mean ≈ (1 + 5 + 0.5 * 3 + 0.5 * 7) / (1 + 1 + 0.5 + 0.5)
    # missing cells leave both the sum and the weights
    g = Float32[1 NaN; 5 7]; r = masked_mean(mk, la, g)
    @test r.n_valid == 3 && r.n_inside == 4; @test r.mean ≈ (1 + 5 + 0.5 * 7) / (1 + 1 + 0.5)
    h = Union{Missing,Float64}[1.0 missing; 5.0 7.0]; @test masked_mean(mk, la, h).n_valid == 3
    allnan = fill(NaN32, 2, 2); r = masked_mean(mk, la, allnan); @test r.n_valid == 0 && isnan(r.mean)
    @test masked_mean(BitMatrix([true false; false false]), la, f).mean == 1.0                    # one cell: its own value
    @test_throws DimensionMismatch masked_mean(trues(3, 2), la, f)
    # a field with a constant value: the mean is that value whatever the weights
    lon1 = collect(0.5:1.0:359.5); lat1 = collect(-89.5:1.0:89.5)
    c = fill(2.5f0, 360, 180); st = polygon_stat([(100.0, -40.0), (140.0, -40.0), (140.0, 30.0), (100.0, 30.0)], true, lon1, lat1, c; centre = 180.0)   # lon1 is 0...360, the window of centre 180
    @test st.status === :ok; @test st.mean ≈ 2.5; @test st.n_valid == st.n_inside == 40 * 70
    # a known gradient in latitude (value = latitude): the cos(lat)-weighted mean over a symmetric band is 0
    grad = Float32[la_ for _ in lon1, la_ in lat1]
    st = polygon_stat([(0.0, -30.0), (50.0, -30.0), (50.0, 30.0), (0.0, 30.0)], true, lon1, lat1, grad; centre = 180.0); @test abs(st.mean) < 1e-4
    st = polygon_stat([(0.0, 10.0), (50.0, 10.0), (50.0, 30.0), (0.0, 30.0)], true, lon1, lat1, grad; centre = 180.0)
    w = cosd.(lat1[101:120]); @test st.mean ≈ sum(w .* lat1[101:120]) / sum(w) atol = 1e-5       # centres 10.5 … 29.5
    # statuses
    @test polygon_stat(sq, false, lon1, lat1, c).status === :open
    @test polygon_stat(sq[1:2], false, lon1, lat1, c).status === :too_few
    @test polygon_stat(NTuple{2,Float64}[], false, lon1, lat1, c).status === :no_polygon
    @test polygon_stat([(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)], true, lon1, lat1, c).status === :self_intersecting
    tiny = [(10.1, 10.1), (10.4, 10.1), (10.4, 10.4)]
    st = polygon_stat(tiny, true, lon1, lat1, c); @test st.status === :no_valid_cells && st.n_inside == 0
    land = copy(c); land[10:13, 100:103] .= NaN32
    st = polygon_stat([(10.0, 10.0), (13.0, 10.0), (13.0, 13.0), (10.0, 13.0)], true, lon1, lat1, land)
    @test st.status === :no_valid_cells && st.n_inside > 0 && st.n_valid == 0
    # editing: the same polygon edited through the poly_* rules; a precomputed mask gives the same answer
    s = PolyState{Tuple{Float64,Float64}}()
    for p in sq; s = poly_add(s, p); end
    @test polygon_stat(s.verts, s.closed, lon1, lat1, c).status === :open
    s = poly_close(s); st1 = polygon_stat(s.verts, s.closed, lon1, lat1, c); @test st1.status === :ok
    @test polygon_stat(s.verts, s.closed, lon1, lat1, c; mask = polygon_mask(lon1, lat1, s.verts)) == st1
    s = poly_undo(s); @test polygon_stat(s.verts, s.closed, lon1, lat1, c).status === :open          # Undo reopens
    s = poly_clear(s); @test polygon_stat(s.verts, s.closed, lon1, lat1, c).status === :no_polygon
    # the field and the date change, the polygon does not
    sqv = [(10.0, 10.0), (14.0, 10.0), (14.0, 14.0), (10.0, 14.0)]
    @test polygon_stat(sqv, true, lon1, lat1, c).mean ≈ 2.5; @test polygon_stat(sqv, true, lon1, lat1, c .+ 1f0).mean ≈ 3.5
    # label text
    st = polygon_stat(sqv, true, lon1, lat1, c .- 3f0)
    t = polygon_stat_text(st, Date(2026, 12, 3), "SST anomaly", "degC"; signed = true)
    @test startswith(t, "Polygon mean: -0.5 degC\n2026-12-03, SST anomaly\n"); @test occursin("16 of 16 cells valid", t)
    @test startswith(polygon_stat_text(polygon_stat(sqv, true, lon1, lat1, c .+ 1f0), Date(2026, 12, 3), "SST", "degC"; signed = true), "Polygon mean: +3.5 degC")
    @test !occursin("+", polygon_stat_text(polygon_stat(sqv, true, lon1, lat1, c .+ 1f0), Date(2026, 12, 3), "SST", "degC"))
    for (s_, frag) in ((:no_polygon, "no polygon"), (:too_few, "3 or more"), (:open, "Close"), (:outside_range, "20°E edge"),
                       (:self_intersecting, "crosses itself"))
        @test occursin(frag, polygon_stat_text((status = s_, mean = NaN, n_valid = 0, n_inside = 0), Date(2026, 1, 1), "x", "u"))
    end
    @test occursin("no grid cell centre", polygon_stat_text(polygon_stat(tiny, true, lon1, lat1, c), Date(2026, 1, 1), "x", "u"))
    @test occursin("no valid cells", polygon_stat_text((status = :no_valid_cells, mean = NaN, n_valid = 0, n_inside = 4), Date(2026, 1, 1), "x", "u"))
end

@testset "polygon as GeoJSON" begin
    sq = [(150.0, 20.0), (160.0, 20.0), (160.0, 30.0), (150.0, 30.0)]            # drawn counter-clockwise, display longitudes
    ring(g) = [parse.(Float64, split(m.match[2:end-1], ",")) for m in eachmatch(r"\[-?[0-9.]+,-?[0-9.]+\]", g.text)]
    g = polygon_geojson(sq, true; centre = 20.0)
    @test g.ok && g.message == "" && endswith(g.text, "\n") && startswith(g.text, "{\"type\":\"FeatureCollection\"")
    @test occursin("\"type\":\"Polygon\"", g.text) && occursin("\"n_vertices\":4", g.text)
    @test g.ring == [sq; [sq[1]]] && ring(g) == [[x, y] for (x, y) in g.ring]            # closed, same order, what is written is the ring
    # clockwise input is turned counter-clockwise (RFC 7946), the same polygon
    gc = polygon_geojson(reverse(sq), true; centre = 20.0); @test gc.ok && sort(gc.ring[1:4]) == sort(sq) && gc.ring[end] == gc.ring[1]
    a2(r) = sum(i -> r[i][1] * r[i+1][2] - r[i+1][1] * r[i][2], 1:length(r)-1)
    @test a2(g.ring) > 0 && a2(gc.ring) > 0
    # display longitudes beyond 180 are written as -180...180 (one shift for the whole polygon); across 0°E it stays in one piece
    gw = polygon_geojson([(190.0, 0.0), (199.0, 0.0), (199.0, 10.0)], true; centre = 20.0); @test gw.ok && all(p -> -180 < p[1] <= 180, gw.ring) && gw.ring[1] == (-170.0, 0.0)
    gz = polygon_geojson([(-5.0, 0.0), (5.0, 0.0), (5.0, 10.0)], true; centre = 20.0); @test gz.ok && extrema(p -> p[1], gz.ring) == (-5.0, 5.0)
    # at the default centre (-160: -340...20) a polygon at -200...-190 is written at 160...170
    gd = polygon_geojson([(-200.0, 0.0), (-190.0, 0.0), (-190.0, 10.0)], true); @test gd.ok && extrema(p -> p[1], gd.ring) == (160.0, 170.0)
    # refusals: nothing is written, the reason is in words and is the one the polygon mean gives
    for (v, c, why) in (([], false, "no polygon drawn"), (sq[1:2], false, "needs 3 or more points"), (sq, false, polygon_reason(:open)),
                        ([(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)], true, "the polygon crosses itself"))
        r = polygon_geojson(v, c; centre = 20.0); @test !r.ok && r.text == "" && r.message == why && isempty(r.ring)
    end
    @test !polygon_geojson([(300.0, 0.0), (310.0, 0.0), (310.0, 10.0)], true; centre = 20.0).ok          # beyond the map
    # the name (a quote in it is escaped), the rounding, and the file name
    @test occursin("\"name\":\"a \\\"b\\\"\"", polygon_geojson(sq, true; centre = 20.0, name = "a \"b\"").text)
    @test occursin("[150.1235,20.0]", polygon_geojson([(150.123456, 20.0), (160.0, 20.0), (160.0, 30.0)], true; centre = 20.0).text)
    @test polygon_geojson_name(sq) == "oisst_polygon_4pts_150.0to160.0E_20.0to30.0N.geojson"
    @test polygon_geojson_name([(190.0, 0.0), (199.0, 0.0), (199.0, 10.0)]) == "oisst_polygon_3pts_-170.0to-161.0E_0.0to10.0N.geojson"
    @test polygon_geojson_name([]) == "oisst_polygon.geojson"
end

@testset "year_ticks: a tick every 1, 2 or 5 years" begin
    v, l = year_ticks(1982.0, 2026.0); @test v == collect(1985.0:5:2025.0) && l[1] == "1985" && l[end] == "2025"             # the full record: 5 years apart, never more
    v, _ = year_ticks(1982.0, 2026.0); @test all(x -> x % 5 == 0, v) && maximum(diff(v)) == 5
    v, _ = year_ticks(2000.0, 2010.0); @test v == collect(2000.0:1:2010.0) && length(v) <= 12
    v, _ = year_ticks(1995.0, 2020.0); @test v == collect(1995.0:5:2020.0) || maximum(diff(v)) <= 5                           # never wider than 5
    v, _ = year_ticks(2000.0, 2020.0); @test v == collect(2000.0:2:2020.0)
    v, l = year_ticks(2020.0, 2021.5); @test v == collect(2020.0:0.25:2021.5) && l[2] == "2020.25" && l[1] == "2020"           # a short view: quarters
    v, _ = year_ticks(1992.0, 1992.9); @test all(x -> 1992 <= x <= 1992.9, v) && !isempty(v)
    for (a, b) in ((1982.0, 2026.9), (2024.3, 2026.1), (1990.0, 1991.0), (1950.0, 2050.0)); v, _ = year_ticks(a, b); @test length(v) <= 21 && issorted(v) && all(x -> a - 1e-9 <= x <= b + 1e-9, v); end
end

@testset "mark colours: contrast with the colormap" begin
    @test relative_luminance(0, 0, 0) == 0 && isapprox(relative_luminance(1, 1, 1), 1; atol = 1e-12) && isapprox(relative_luminance(1, 0, 0), 0.2126; atol = 1e-12)
    @test isapprox(contrast_ratio(0.0, 1.0), 21; atol = 1e-9) && contrast_ratio(0.3, 0.3) == 1 && contrast_ratio(1.0, 0.0) == contrast_ratio(0.0, 1.0)
    @test all(c -> 0 <= c[2] <= 1, MARK_CANDIDATES) && first.(MARK_CANDIDATES) == (:black, :white, :yellow, :cyan, :magenta)
    # a dark background wants a light mark, a light one a dark mark; empty: the first
    @test pick_mark_color(fill(0.01, 10)) in (:white, :yellow) && pick_mark_color(fill(0.9, 10)) in (:black, :magenta)
    @test pick_mark_color(fill(0.0, 5)) == :white && pick_mark_color(fill(1.0, 5)) == :black && pick_mark_color(Float64[]) == :black
    @test pick_mark_color(fill(0.0, 5); exclude = (:white,)) == :yellow && pick_mark_color(fill(0.0, 5); exclude = first.(MARK_CANDIDATES)) == :white   # exclusion, and the whole list when it leaves nothing
    # a background that is mostly dark gets a light mark, and one that is mostly light a dark mark (the low quantile of the contrasts decides)
    @test pick_mark_color(vcat(fill(0.0, 90), fill(1.0, 10))) == :white && pick_mark_color(vcat(fill(0.0, 10), fill(1.0, 90))) == :black
    # half and half: the winner has the best worst-case contrast of all the candidates
    mixed = vcat(fill(0.0, 50), fill(1.0, 50)); c = pick_mark_color(mixed)
    worst(name) = (l = MARK_CANDIDATES[findfirst(x -> x[1] == name, MARK_CANDIDATES)][2]; minimum(contrast_ratio(l, b) for b in mixed))
    @test worst(c) == maximum(worst(x[1]) for x in MARK_CANDIDATES)
    # the part of the colormap near a level
    lums = collect(range(0.0, 1.0; length = 101))
    @test colormap_background(lums, (-4.0, 4.0), nothing) == lums && colormap_background(lums, (-4.0, 4.0), 9.0) == lums && colormap_background(lums, (-4.0, 4.0), NaN) == lums
    near = colormap_background(lums, (-4.0, 4.0), 0.0); @test all(x -> 0.35 - 1e-9 <= x <= 0.65 + 1e-9, near) && length(near) >= 29           # level 0 is the middle: 50% ± 15% of the colormap
    low = colormap_background(lums, (-4.0, 4.0), -4.0); high = colormap_background(lums, (-4.0, 4.0), 4.0)
    @test minimum(low) == 0.0 && maximum(low) <= 0.15 + 1e-9 && maximum(high) == 1.0 && minimum(high) >= 0.85 - 1e-9                       # at the ends: one side only
    @test colormap_background([0.5], (0.0, 1.0), 0.5) == [0.5]
    # mark_colors: dark colormap -> light marks; the SST contour differs from the anomaly contour; the polygon is judged on the whole map
    dark = fill(0.02, 64); light = fill(0.9, 64)
    mc = mark_colors(dark, (-4.0, 4.0)); @test mc.anom in (:white, :yellow, :cyan) && mc.sst != mc.anom && mc.polygon == pick_mark_color(dark)
    mc2 = mark_colors(light, (-1.0, 31.0); sst_level = 15.0, sst_same = true); @test mc2.anom == :black && mc2.sst != mc2.anom && mc2.polygon == :black
    # the choice of the anomaly contour does not depend on the SST one; a colour does not change when the other contour is switched on
    a1 = mark_colors(dark, (-4.0, 4.0)).anom; a2 = mark_colors(dark, (-4.0, 4.0); sst_level = 3.0, sst_same = true).anom; @test a1 == a2
    # near its level a contour lies on part of the colormap only: a dark-then-light colormap, a level in the dark part
    ramp = collect(range(0.0, 1.0; length = 101)); @test mark_colors(ramp, (0.0, 1.0); anom_level = 0.05, anom_same = true).anom in (:white, :yellow, :cyan)
    @test mark_colors(ramp, (0.0, 1.0); anom_level = 0.95, anom_same = true).anom in (:black, :magenta)
    @test mark_colors(ramp, (0.0, 1.0); anom_level = 0.05, anom_same = false).anom == mark_colors(ramp, (0.0, 1.0)).anom                        # a different field on the map: the whole colormap
end

@testset "text in pixels: text_width, wrap_px, activity_lines_px, ylabel_fit" begin
    # widths: proportional to the font size, Helvetica's advance widths, a little extra
    @test text_width("", 9) == 0 && text_width("iiii", 10) < text_width("MMMM", 10) && text_width("abc", 18) ≈ 2 * text_width("abc", 9)
    @test isapprox(text_width("0123456789", 10), 10 * 0.556 * 10 * 1.03; atol = 1e-9)                              # ten digits at 556 / 1000 em
    @test text_width("Sea-surface temperature (degC)", 16) < 250 && text_width("é°C…", 9) > 0                       # non-ASCII characters are known
    @test isapprox(text_width("\u4e2d", 10), 10 * 0.6 * 1.03)                                                          # an unknown character counts 600
    # wrapping: every line fits, the words are kept in order, a line is broken at a space, and ordinary text fills more than 44 characters
    txt = "Native Zarr store: ~/work/code/claude_code/Bonito_dev1/OISST_ZARR_OUT (read only); covers 1982-01-01 to 2026-12-02"
    L = wrap_px(txt, 252, 9); @test all(l -> text_width(l, 9) <= 252, L) && join(L, " ") == txt && length(L) < length(wrap_lines(txt, 44))
    @test maximum(length, L) > 44 && wrap_px("a b c", 252) == ["a b c"] && wrap_px("one\n\ntwo", 252) == ["one", "", "two"] && wrap_px("", 100) == [""]
    @test wrap_px("a    b", 100) == ["a b"] && wrap_px("   ", 100) == [""]
    w = wrap_px("W" ^ 40, 100, 9); @test all(l -> text_width(l, 9) <= 100 || length(l) == 1, w) && join(w) == "W" ^ 40 && length(w) > 1                # a word wider than the line is cut
    @test wrap_px("W", 1, 9) == ["W"]                                                                              # one character at least, never an endless loop
    @test_throws ArgumentError wrap_px("a", 0)
    narrow = wrap_px(txt, 120, 9); wide = wrap_px(txt, 400, 9); @test length(narrow) > length(wide) && all(l -> text_width(l, 9) <= 120, narrow)   # the width is what counts
    # activity: the same layout as activity_lines (time, tag, indented continuation, at most `maxlines`, "…"), measured in pixels
    t0 = DateTime(2026, 12, 10, 10, 0)
    log = activity_add(ActivityEntry[], :info, "first", time = t0)
    @test activity_lines_px(ActivityEntry[]) == ["No events yet."] && activity_lines_px(log) == ["10:00 info first"]
    long = activity_add(ActivityEntry[], :refusal, join(fill("The provided anomaly is only in the NetCDF files;", 4), " "); time = t0)
    ll = activity_lines_px(long); @test length(ll) == 3 && startswith(ll[1], "10:00 refused ") && startswith(ll[2], "  ") && endswith(ll[3], "…") && all(l -> text_width(l, 9) <= 252, ll)
    mid = activity_lines_px(activity_add(ActivityEntry[], :warning, "w " ^ 150; time = t0); maxlines = 2); @test length(mid) == 2 && endswith(mid[2], "…")
    @test all(l -> text_width(l, 9) <= 252, activity_lines_px(activity_add(ActivityEntry[], :info, "W" ^ 300; time = t0)))
    # the y label: one line at the biggest size that fits; two rows at the smallest only when nothing fits
    sst = "Sea-surface temperature\n(degC)"; anom = "Daily-climatology anomaly\n(degC, vs 1992–2011 mean)"
    r = ylabel_fit(sst, 5000); @test r.text == "Sea-surface temperature (degC)" && r.fontsize == 16
    r = ylabel_fit(sst, 260); @test !occursin('\n', r.text) && text_width(r.text, r.fontsize) <= 260 && r.fontsize >= 10
    ra = ylabel_fit(anom, 300); @test !occursin('\n', ra.text) || ra.fontsize >= 10
    one = replace(anom, "\n" => " ")
    @test text_width(one, 10) > 214 && text_width(one, 16) > 400                                                    # the full name on one line is 253 px at size 10: too long for a 214 px panel
    rb = ylabel_fit(anom, 214); @test rb.text == "Daily-clim. anomaly (degC, vs 1992–2011)" && rb.fontsize == 11 && text_width(rb.text, 11) <= 214           # too long for 214 px: the abbreviated words, on one line
    rc = ylabel_fit(anom, 150); @test rc.text == anom && rc.fontsize == 11 && maximum(text_width(x, rc.fontsize) for x in split(anom, '\n')) <= 150   # a very short panel: two rows, the font shrunk
    @test ylabel_short("Daily-climatology anomaly (degC, vs 1992–2011 mean)") == "Daily-clim. anomaly (degC, vs 1992–2011)" && ylabel_short("Sea-surface temperature (degC)") == "Sea-surface temperature (degC)"
    @test ylabel_fit(anom, 300).text == one && ylabel_fit(anom, 300).fontsize == 11                                  # with 300 px the whole name fits on one line at size 11
    @test ylabel_fit(anom, 20) == (text = anom, fontsize = 10)
    @test ylabel_fit(anom, 5000).fontsize == 16 && !occursin('\n', ylabel_fit(anom, 5000).text)
    @test_throws MethodError ylabel_fit(anom)
end

@testset "png export helpers" begin
    # rect = (x0, y0, x1, y1), origin at the bottom left; image row 1 is the top
    r, c = crop_ranges((0, 0, 100, 50), (100, 50), (50, 100)); @test r == 1:50 && c == 1:100          # the whole figure
    r, c = crop_ranges((10, 20, 40, 30), (100, 50), (50, 100))                                       # scale 1
    @test c == 11:40; @test r == 21:30                                                                # y: 50 - 30 = 20 rows above
    r, c = crop_ranges((10, 20, 40, 30), (100, 50), (100, 200))                                      # the image rendered at scale 2
    @test c == 21:80; @test r == 41:60; @test length(c) == 2 * 30 && length(r) == 2 * 10
    r, c = crop_ranges((10, 20, 40, 30), (100, 50), (85, 170))                                       # a non-integer scale (1.7): covers the rect
    @test first(c) <= 10 * 1.7 + 1 && last(c) >= 40 * 1.7 - 1e-9; @test first(r) <= (50 - 30) * 1.7 + 1 && last(r) >= (50 - 20) * 1.7 - 1e-9
    r, c = crop_ranges((10, 20, 40, 30), (100, 50), (50, 100); pad = 5); @test c == 6:45 && r == 16:35   # padded by 5 units each side
    r, c = crop_ranges((2, 2, 98, 48), (100, 50), (50, 100); pad = 10); @test r == 1:50 && c == 1:100   # the pad stops at the figure edge
    r, c = crop_ranges((-30, -30, 10, 10), (100, 50), (50, 100)); @test c == 1:10 && r == 41:50          # a rect partly outside is cut
    @test_throws ArgumentError crop_ranges((200, 0, 300, 10), (100, 50), (50, 100))
    @test_throws ArgumentError crop_ranges((10, 10, 10, 20), (100, 50), (50, 100))
    # slug
    @test export_slug("oisst_map", "anom_recompute", Date(2026, 12, 3)) == "oisst_map_anom_recompute_2026-12-03"
    @test export_slug("native", "205.125E", "25.125N", "", "anom") == "native_205.125E_25.125N_anom"      # empty parts are dropped
    @test export_slug("a b/c", "x°E") == "a-b-c_x-E"
    @test !occursin("/", export_slug("../etc/passwd")) && !occursin("..", export_slug("../../x", "..")) && !startswith(export_slug("../etc"), ".")
    @test export_slug("", "") == ""; @test export_slug(-30.0, 40.5) == "-30.0_40.5"                   # the sign of a coordinate stays
    @test export_slug("..", "x") == "x"; @test export_slug("a.", "b-") == "a_b"
    @test !occursin(r"[ /\\:]", export_slug("a b", "c/d", "e\\f", "g:h"))
    # dashboard names: the default name is unchanged, the clean one has its own token, they never collide
    @test dashboard_name("anom_recompute", Date(2026, 12, 3), "native_205.125E_25.125N") == "oisst_dashboard_anom_recompute_2026-12-03_native_205.125E_25.125N.png"
    @test dashboard_name("anom_recompute", Date(2026, 12, 3), "native_205.125E_25.125N"; clean = true) == "oisst_dashboard_clean_anom_recompute_2026-12-03_native_205.125E_25.125N.png"
    for (v, d, s) in (("sst", Date(2026, 12, 3), ""), ("", "", ""), ("anom", Date(2011, 6, 30), "box_205E_25N"))
        a, b = dashboard_name(v, d, s), dashboard_name(v, d, s; clean = true)
        @test a != b && endswith(a, ".png") && endswith(b, ".png") && !occursin("clean", a) && occursin("clean", b)
        @test a != "oisst_data.png" && !occursin(r"[ /\\:]", a * b)
    end
    @test dashboard_name("", "", "") == "oisst_dashboard.png" && dashboard_name("", "", ""; clean = true) == "oisst_dashboard_clean.png"
    @test dashboard_name("a/b", "..", "c d"; clean = true) == "oisst_dashboard_clean_a-b_c-d.png"                  # slug-safe
end

@testset "details text" begin
    t = details_text(; mode = "local", oisst_path_env = "/data/OISST", input_path = "/data/OISST", zarr_dir = "/data/zarr",
                     zarr_coverage = (Date(1982, 1, 1), Date(2026, 12, 4)), map_source = "Zarr store",
                     series_source = "native 0.25° cell", series_range = (Date(2020, 1, 1), Date(2021, 6, 30)), nday = 7,
                     map_variable = "anom_recompute", map_date = Date(2026, 12, 3), polygon_vertices = 4, polygon_closed = true,
                     series = "Daily-climatology anomaly: ...", output_dir = "/out/x", output_note = "default",
                     last_export = "/out/x/oisst_map.png", provenance = "Data: local OISST files (read only)")
    lines = split(t, "\n")
    @test startswith(lines[1], "Data source: local OISST files (read only)")
    @test any(l -> startswith(l, "OISST_PATH: set, /data/OISST (read only)"), lines) && !occursin("in use:", t)   # the same folder is not repeated
    @test any(==("Native Zarr store: /data/zarr (read only); covers 1982-01-01 to 2026-12-04"), lines)
    @test any(l -> startswith(l, "Map: Zarr store (") && occursin("Zarr SST minus the monthly climatology file", l) && occursin("provided anomaly is NetCDF only", l), lines)
    @test any(==("Time series: native 0.25° cell; 2020-01-01 to 2021-06-30"), lines)
    @test any(==("Running mean: 7 days"), lines)
    @test any(==("Map date: 2026-12-03, " * quantity_name("anom_recompute")), lines)
    @test any(==("Polygon: closed, 4 vertices"), lines)
    @test any(==("Output folder: /out/x (default)"), lines) && any(==("Last export: oisst_map.png"), lines)   # the file name only
    @test any(startswith("Series: "), lines) && any(startswith("Provenance: "), lines)
    for v in ("sst", "anom")        # the explanation belongs to the monthly anomaly only: any other field under Zarr gets the plain line
        g = split(details_text(; map_source = "Zarr store", map_variable = v, map_date = Date(2026, 12, 3)), "\n")
        @test "Map: Zarr store" in g && !any(l -> occursin("monthly climatology file", l) || occursin("NetCDF only", l), g)
    end

    e = details_text()                                  # nothing known yet: every line still says something sensible
    @test occursin("Data source: none", e) && occursin("OISST_PATH: not set", e) && occursin("Native Zarr store: not available", e)
    @test occursin("Time series: none yet; full record", e) && occursin("Running mean: off", e) && occursin("Map date: no map yet", e)
    @test occursin("Polygon: none", e) && occursin("Last export: none yet", e) && !occursin("Series:", e) && !occursin("Provenance:", e)
    @test !occursin("Map:", e) && !occursin("covers", e)                          # no map and no store: neither line
    f = details_text(; map_source = "NetCDF files", zarr_dir = "/data/zarr", zarr_coverage = (Date(2020, 1, 1), Date(2020, 2, 2)))
    @test occursin("\nMap: NetCDF files\n", f) && !occursin("monthly climatology file", f) && occursin("covers 2020-01-01 to 2020-02-02", f)
    d = details_text(; mode = "demo", oisst_path_env = "/tmp/OISST_PATH", input_path = "/tmp/demo", polygon_vertices = 1)
    @test occursin("temporary demo files", d) && occursin("in use: /tmp/demo", d) && occursin("Polygon: open, 1 vertex", d) && !occursin("1 vertices", d)
    r = details_text(; output_dir = "/data/OISST", output_note = "refused: it is a data folder")
    @test occursin("Output folder: /data/OISST (refused: it is a data folder)", r)
    @test !occursin("\n\n", t) && !endswith(t, "\n")  # one fact per line
    # no store: one fixed line (the reason is in the startup Activity entry); every path clipped, the last export is a file name
    @test split(details_text(), "\n")[3] == "Native Zarr store: not available"
    @test_throws MethodError details_text(; zarr_reason = "x")                     # the keyword is gone
    lp = "/Users/someone/work/data/a/very/long/folder/name/OISST_PATH_FILES/oisst-avhrr-v02r01.20261204.nc"
    w = details_text(; mode = "local", oisst_path_env = lp, input_path = lp * "x", output_dir = lp, output_note = "refused: it is inside " * lp, last_export = lp, path_chars = 30)
    @test !occursin(lp, w) && !occursin("/very/long/folder", w) && occursin("Last export: oisst-avhrr-v02r01.20261204.nc", w)
    @test all(x -> length(x) <= 30, [rstrip(x, ')') for x in split(w, r"[ \n]") if occursin('/', x)])         # no path word is longer than 30 characters
end

@testset "text windows: clip_path, wrap_lines, window_lines" begin
    @test clip_path("~/data/oisst", 20) == "~/data/oisst"
    p = joinpath(tempname(), "data", "OISST", "OISST_PATH", "202612")      # a pure string test: nothing is created on disk
    c = clip_path(p, 30); @test length(c) == 30 && count('…', c) == 1 && startswith(c, first(p, 9)) && endswith(c, "OISST_PATH/202612")
    @test length(clip_path(p, 20)) == 20 && endswith(clip_path(p, 20), "PATH/202612")
    @test clip_path("abcdef", 3) == "…ef" && clip_path("abcdef", 2) == "…f" && clip_path("abcdef", 1) == "…" && clip_path("ab", 5) == "ab"
    @test clip_path("é" ^ 40, 10) == "ééé…" * "é" ^ 6 && length(clip_path("é" ^ 40, 10)) == 10         # characters, not bytes
    @test_throws ArgumentError clip_path("abc", 0)
    @test clip_paths_in("see /a/very/long/path/to/a/file.nc and /b ok", 12) == "see /a/…/file.nc and /b ok"
    @test clip_paths_in("no paths here", 5) == "no paths here" && clip_paths_in("/x/y", 10) == "/x/y"   # short words and words without a slash stay

    @test wrap_lines("a b c", 10) == ["a b c"] && wrap_lines("aaaa bbbb cccc", 9) == ["aaaa bbbb", "cccc"]
    @test wrap_lines("x" ^ 25, 10) == ["x" ^ 10, "x" ^ 10, "x" ^ 5]
    @test wrap_lines("ab " * "c" ^ 12, 5) == ["ab", "ccccc", "ccccc", "cc"] && wrap_lines("ab cd", 5) == ["ab cd"] && wrap_lines("ab cde", 5) == ["ab", "cde"]
    @test wrap_lines("one\ntwo three", 6) == ["one", "two", "three"] && wrap_lines("a\n\nb", 5) == ["a", "", "b"]
    @test wrap_lines("a    b", 10) == ["a b"] && wrap_lines("", 5) == [""] && wrap_lines("   ", 5) == [""]
    @test wrap_lines("é°C " ^ 30, 7) == fill("é°C é°C", 15)                                              # characters, not bytes
    @test_throws ArgumentError wrap_lines("a", 0)
    txt = "Zarr store ends 2026-12-02; showing 2026-12-02 instead of 2026-12-05. Choose NetCDF files for later dates. " ^ 3
    w = wrap_lines(txt, 44)
    @test all(l -> length(l) <= 44, w) && join(w, " ") == replace(strip(txt), r"\s+" => " ")         # nothing lost, nothing added

    L = string.(1:10)
    @test window_lines(L, 0, 4) == (visible = ["1", "2", "3", "4"], offset = 0, above = 0, below = 6)
    @test window_lines(L, 3, 4) == (visible = ["4", "5", "6", "7"], offset = 3, above = 3, below = 3)
    @test window_lines(L, 99, 4) == (visible = ["7", "8", "9", "10"], offset = 6, above = 6, below = 0)
    @test window_lines(L, -5, 4).offset == 0 && window_lines(L, 6, 4).below == 0
    @test window_lines(L, 5, 20) == (visible = L, offset = 0, above = 0, below = 0)                      # fewer lines than the window
    @test window_lines(String[], 3, 4) == (visible = String[], offset = 0, above = 0, below = 0)
    @test_throws ArgumentError window_lines(L, 0, 0)
    @test scroll_hint(0, 0) == "" && scroll_hint(0, 6) == "6 more below" && scroll_hint(3, 0) == "3 more above" && scroll_hint(3, 5) == "3 above, 5 below"
end

@testset "data snapshot (JLD2)" begin
    jld2 = Climatology.JLD2   # same route as the notebook: JLD2 comes with Climatology, no project change
    dts = [Date(2020, 1, 1) + Day(i) for i in 0:4]
    tx = [2020 + i / 365.25 for i in 0:4]
    series = (tx = tx, sst = [10.0, 11, NaN, 12, 13], an = [0.1, 0.2, NaN, 0.3, 0.4], high = fill(0.5, 5), dates = dts, source = :native)
    lon = collect(range(0.125, 359.875; length = 6)); lat = [-1.0, 0.0, 1.0]
    fld = Float32[i + 10j for i in 1:6, j in 1:3]
    map_ = (field = fld, lon = lon, lat = lat, colorrange = (-4.0, 4.0), date = Date(2020, 1, 3), variable = "anom_recompute", source = :zarr, units = "degC")
    verts = [(10.0, 10.0), (20.0, 10.0), (20.0, 20.0)]
    kw = (meta = (data_source = "OISST", units = "degC"), series = series, map = map_,
          selection = (requested = (205.0, 25.0), cell_centre = (205.125, 25.125)),
          polygon = (verts = verts, closed = true), cursor = (day_commit = Date(2020, 1, 3), day_live = Date(2020, 1, 5)),
          display = (view_range = (Date(2020, 1, 2), Date(2020, 1, 4)), nday = 120, series_mode = :both, classify = :raw),
          created = DateTime(2026, 12, 5, 10, 0, 0))
    snap = build_snapshot(; kw...)
    @test snap["meta"]["schema_version"] == SNAPSHOT_SCHEMA && snap["meta"]["created"] == "2026-12-05T10:00:00"
    @test snap["meta"]["contents"] == ["cursor", "display", "map", "polygon", "selection", "series"]
    @test snap["series"]["source"] == "native"; @test snap["display"]["series_mode"] == "both"      # symbols become strings
    @test size(snap["polygon"]["verts"]) == (3, 2); @test snap["polygon"]["verts"][3, :] == [20.0, 20.0]   # no repeated first vertex
    # round trip through a file
    f = joinpath(mktempdir(), "snap.jld2")
    @test write_snapshot(f, snap, jld2) == f
    r = jld2.load(f)
    @test r["series"]["dates"] == dts; @test r["series"]["tx"] == tx
    @test isequal(r["series"]["sst"], series.sst) && isnan(r["series"]["sst"][3])
    @test r["map"]["field"] == fld && r["map"]["field"] isa Matrix{Float32}; @test r["map"]["lon"] == lon && r["map"]["lat"] == lat
    @test r["map"]["date"] == Date(2020, 1, 3); @test r["map"]["units"] == "degC"; @test collect(r["map"]["colorrange"]) == [-4.0, 4.0]
    @test r["selection"]["requested"] == [205.0, 25.0] || collect(r["selection"]["requested"]) == [205.0, 25.0]
    @test r["polygon"]["verts"] == [10.0 10.0; 20.0 10.0; 20.0 20.0]; @test r["polygon"]["closed"] === true
    @test r["cursor"]["day_commit"] == Date(2020, 1, 3) && r["cursor"]["day_live"] == Date(2020, 1, 5)    # kept apart
    @test r["display"]["nday"] == 120; @test r["display"]["view_range"][1] == Date(2020, 1, 2)
    @test r["meta"]["data_source"] == "OISST"
    # a copy: changing the inputs afterwards does not change the snapshot; ranges and views are stored as arrays
    tx2 = copy(tx); s2 = build_snapshot(; meta = (;), series = (tx = tx2, sst = collect(1.0:5.0))); tx2[1] = -1.0
    @test s2["series"]["tx"][1] == tx[1]; @test s2["series"]["an"] == Float64[] && s2["series"]["dates"] == Date[]
    m2 = build_snapshot(; meta = (;), map = (field = fld, lon = 1:6, lat = lat, colorrange = (0, 1)))
    @test m2["map"]["lon"] isa Vector && m2["map"]["lon"] == 1:6; @test !haskey(m2, "series") && m2["meta"]["contents"] == ["map"]
    # an open polygon with 1 vertex is stored as drawn; missing sections are absent, not empty
    o = build_snapshot(; meta = (;), map = map_, polygon = (verts = [(1.0, 2.0)], closed = false))
    @test o["polygon"]["closed"] === false && size(o["polygon"]["verts"]) == (1, 2); @test !haskey(o, "selection") && !haskey(o, "cursor")
    @test !haskey(build_snapshot(; meta = (;), map = map_, polygon = (verts = Tuple{Float64,Float64}[], closed = false)), "polygon")
    @test !haskey(build_snapshot(; meta = (;), map = map_, series = (tx = Float64[], sst = Float64[])), "series")      # an empty series is left out
    @test !haskey(build_snapshot(; meta = (a = nothing, b = 1), map = map_)["meta"], "a")
    # refusals
    @test_throws ArgumentError build_snapshot(; meta = (;))                                                         # nothing to export
    @test_throws ArgumentError build_snapshot(; meta = (;), series = (tx = tx, sst = [1.0]))                         # length mismatch
    @test_throws ArgumentError build_snapshot(; meta = (;), series = (tx = tx, sst = tx, an = [1.0]))
    @test_throws ArgumentError build_snapshot(; meta = (;), series = (tx = tx,))
    @test_throws ArgumentError build_snapshot(; meta = (;), map = (field = fld, lon = lon[1:5], lat = lat, colorrange = (0, 1)))
    @test_throws ArgumentError build_snapshot(; meta = (;), map = (field = fld, lon = lon, lat = lat, colorrange = (0, NaN)))
    @test_throws ArgumentError build_snapshot(; meta = (;), map = (field = fld, lon = lon, lat = lat))
    @test_throws ArgumentError build_snapshot(; meta = (;), map = map_, polygon = (verts = verts[1:2], closed = true))
    @test_throws ArgumentError build_snapshot(; meta = (;), map = map_, polygon = (verts = [(1.0, NaN)], closed = false))
    @test_throws ArgumentError build_snapshot(; meta = (;), map = map_, polygon = (verts = verts,))
    @test_throws ArgumentError build_snapshot(; meta = (;), map = map_, display = (obs = Ref(1),))                   # no live objects
    @test_throws ArgumentError build_snapshot(; meta = (f = sin,), map = map_)
    # failed writes: no partial file, an older file stays, the temporary file is removed
    d = mktempdir(); g = joinpath(d, "keep.jld2"); write_snapshot(g, snap, jld2); before = read(g)
    bad = Dict{String,Any}("x" => Ref(1), "meta" => Dict{String,Any}())
    struct_bad = (; jldsave = (file; kw...) -> (write(file, "partial"); error("disk full")))
    @test_throws ErrorException write_snapshot(g, snap, struct_bad); @test read(g) == before; @test readdir(d) == ["keep.jld2"]
    @test_throws ErrorException write_snapshot(joinpath(d, "new.jld2"), snap, struct_bad); @test readdir(d) == ["keep.jld2"]
    @test_throws ArgumentError write_snapshot(joinpath(d, "no_such_folder", "x.jld2"), snap, jld2)
    # names
    @test snapshot_name("native_205.125E_25.125N", "anom_recompute", Date(2026, 12, 3)) == "oisst_data_native_205.125E_25.125N_anom_recompute_2026-12-03.jld2"
    @test snapshot_name("", "sst", "") == "oisst_data_sst.jld2"; @test !occursin("/", snapshot_name("../x", "a b", ""))
    # dates for a series known by decimal years only
    d1 = collect(Date(2020, 1, 1):Day(1):Date(2020, 1, 5)); tx1 = [year(d) + (dayofyear(d) - 1) / daysinyear(year(d)) for d in d1]      # S2b: the actual year length (2020 has 366 days)
    @test dates_for_series(tx1, [d1[1:4], d1]) == d1; @test dates_for_series(tx1, [d1 .+ Day(1)]) == Date[]
    @test dates_for_series(tx1, []) == Date[]; @test dates_for_series(Float64[], [Date[]]) == Date[]
    @test dates_for_series([year(d) + (dayofyear(d) - 1) / 365.25 for d in d1], [d1]) == Date[]      # a schema-1 `tx` (365.25) no longer matches: 4/366 and 4/365.25 differ by 2e-5
end

@testset "value_density (probability density of a sample)" begin
    integral(r) = sum(r.density) * (r.y[2] - r.y[1])
    # standard normal: finite, non-negative, unit integral, peak near 1/sqrt(2pi), bandwidth by Silverman
    using Random
    x = randn(MersenneTwister(1), 5000); r = value_density(x)
    @test r.status === :ok && r.n == 5000 && r.parts === nothing
    @test length(r.y) == length(r.density) && all(isfinite, r.density) && all(>=(0), r.density) && issorted(r.y)
    @test isapprox(integral(r), 1; atol = 1e-3)
    @test isapprox(maximum(r.density), 1 / sqrt(2pi); atol = 0.03)
    @test isapprox(r.bandwidth, 0.9 * 5000^(-0.2); rtol = 0.1)
    @test first(r.y) < minimum(x) && last(r.y) > maximum(x)
    # missing values: NaN, Inf and missing are dropped and counted out
    xm = Any[x[1:100]; NaN; Inf; -Inf; missing; nothing]; rm = value_density(xm)
    @test rm.n == 100 && all(isfinite, rm.density) && isapprox(integral(rm), 1; atol = 2e-3)
    @test value_density(Float32.(x[1:100])).n == 100                       # Float32 input
    # no valid data
    for v in (Float64[], [NaN, NaN], Any[missing])
        e = value_density(v); @test e.status === :empty && e.n == 0 && isempty(e.y) && isempty(e.density)
    end
    # one value and a constant sample: a narrow peak of the minimum width, still a unit integral
    for v in ([2.5], fill(2.5, 30))
        c = value_density(v); @test c.status === :ok && all(isfinite, c.density) && c.bandwidth == 0.01
        @test isapprox(integral(c), 1; atol = 1e-2); @test abs(c.y[argmax(c.density)] - 2.5) < 0.01
    end
    @test value_density(fill(2.5, 30); min_bandwidth = 0.2).bandwidth == 0.2
    @test value_density([1.0, 2.0]).n == 2 && isapprox(integral(value_density([1.0, 2.0])), 1; atol = 1e-2)   # two values
    @test value_density(x; bandwidth = 0.5).bandwidth == 0.5
    # two clusters with different IQR rule and a grid cap
    @test length(value_density(x; maxgrid = 100).y) <= 100
    # classes: the two parts add up to the whole, each carries its share of the samples
    cl = x .>= 1.0; rc = value_density(x; classes = cl)
    @test rc.parts !== nothing && rc.parts.high .+ rc.parts.low ≈ rc.density
    @test all(>=(0), rc.parts.high) && all(>=(0), rc.parts.low)
    dy = rc.y[2] - rc.y[1]
    @test isapprox(sum(rc.parts.high) * dy, count(cl) / length(x); atol = 2e-3)
    @test isapprox(sum(rc.parts.low) * dy, 1 - count(cl) / length(x); atol = 2e-3)
    @test rc.density ≈ value_density(x).density                              # the classes do not change the whole
    # classes follow the values that are dropped
    xc = [1.0, NaN, 2.0, 3.0]; cc = [true, true, false, false]; rn = value_density(xc; classes = cc)
    @test rn.n == 3 && isapprox(sum(rn.parts.high) * (rn.y[2] - rn.y[1]), 1 / 3; atol = 1e-2)
    @test_throws ArgumentError value_density([1.0, 2.0]; classes = [true])
    # all one class
    ro = value_density(x; classes = trues(length(x))); @test all(==(0), ro.parts.low) && ro.parts.high ≈ ro.density
end

@testset "density panel helpers" begin
    using Random
    v = randn(MersenneTwister(2), 3000); hot = v .>= 1.0
    b = density_bands(v, hot)
    @test b.status === :ok && b.n == 3000 && b.classed && length(b.y) == length(b.total) == length(b.low) && length(b.y) <= 600
    @test all(0 .<= b.low .<= b.total .+ 1e-12); @test b.xmax == maximum(b.total)
    @test b.share_high ≈ count(hot) / 3000
    dy = b.y[2] - b.y[1]; @test isapprox(sum(b.total) * dy, 1; atol = 2e-3); @test isapprox(sum(b.total .- b.low) * dy, b.share_high; atol = 2e-3)
    # without classes: one neutral curve
    n0 = density_bands(v); @test !n0.classed && all(==(0), n0.low) && isnan(n0.share_high) && n0.total ≈ b.total
    # NaN values are dropped with their class; the share is among the valid values only
    vn = [v[1:200]; NaN; NaN]; hn = [hot[1:200]; true; true]; bn = density_bands(vn, hn)
    @test bn.n == 200 && bn.share_high ≈ count(hot[1:200]) / 200
    # smoothing the series (the running mean) is not an input: the same raw values give the same density
    @test density_bands(v, hot).total == density_bands(copy(v), copy(hot)).total
    # no data
    e = density_bands([NaN, NaN], [true, false]); @test e.status === :empty && e.n == 0 && isempty(e.y) && isempty(e.total) && e.xmax == 0.0
    # polygon of a band: up along the lower curve, back along the upper one
    o = band_outline([1.0, 2.0, 3.0], [0.0, 0.0, 0.0], [0.5, 1.0, 0.25])
    @test o == [(0.0, 1.0), (0.0, 2.0), (0.0, 3.0), (0.25, 3.0), (1.0, 2.0), (0.5, 1.0)]
    @test length(band_outline(b.y, b.low, b.total)) == 2 * length(b.y)
    # title and note: a short title for the narrow panel, one short line per fact in the note ("no valid data" when empty)
    @test density_title("SST anomaly") == "Density: SST anomaly"
    t1 = density_note("120-day running mean", "2010-01-01 to 2012-12-31", 1096; share = 0.123)
    @test split(t1, "\n") == ["120-day running mean", "2010-01-01 to 2012-12-31", "1096 valid days; red 12.3 %"]
    @test split(density_note("daily values", "x", 5; extra = "left axis"), "\n")[1] == "left axis"
    t2 = density_note("daily values", "full record 1982–2026", 16391); @test !occursin("red", t2) && occursin("16391 valid days", t2)
    t3 = density_note("daily values", "", 0); @test occursin("no valid data", t3) && !occursin("valid days", t3) && count(==('\n'), t3) == 1
    @test !occursin("red", density_note("daily values", "x", 5; share = NaN))

end

@testset "activity log" begin
    t0 = DateTime(2026, 12, 7, 10, 0, 0)
    log = ActivityEntry[]
    # newest first, severity and time kept
    log = activity_add(log, :info, "first"; time = t0)
    log = activity_add(log, :refusal, "second"; time = t0 + Second(5))
    log = activity_add(log, :warning, "third"; time = t0 + Second(9))
    @test [e.message for e in log] == ["third", "second", "first"]
    @test [e.severity for e in log] == [:warning, :refusal, :info] && log[1].time == t0 + Second(9)
    # the input log is not changed (an Observable holding it must notify)
    a = ActivityEntry[]; b = activity_add(a, :info, "x"); @test isempty(a) && length(b) == 1 && a !== b

    # cap: 50 entries, the oldest are dropped
    big = ActivityEntry[]
    for i in 1:(ACTIVITY_CAP + 7); big = activity_add(big, :info, "e$i"); end
    @test ACTIVITY_CAP == 50 && length(big) == 50 && big[1].message == "e57" && big[end].message == "e8"
    @test length(activity_add(big, :info, "one more")) == 50
    @test [e.message for e in activity_add(ActivityEntry[], :info, "a"; cap = 1)] == ["a"]
    @test [e.message for e in activity_add(activity_add(ActivityEntry[], :info, "a"), :info, "b"; cap = 1)] == ["b"]
    @test_throws ArgumentError activity_add(ActivityEntry[], :info, "a"; cap = 0)

    # severities: exactly info, warning, refusal
    @test ACTIVITY_SEVERITIES == (:info, :warning, :refusal)
    @test_throws ArgumentError activity_add(ActivityEntry[], :error, "no")
    @test_throws ArgumentError activity_add(ActivityEntry[], :debug, "no")

    # messages: one line, no trailing separator, no empty entries, a length limit
    m = activity_add(ActivityEntry[], :warning, "Could not read the map,\n  twice  |  ")
    @test only(m).message == "Could not read the map, twice"
    @test isempty(activity_add(ActivityEntry[], :info, "")) && isempty(activity_add(ActivityEntry[], :info, "  \n ")) && isempty(activity_add(ActivityEntry[], :info, "  |  "))
    long = only(activity_add(ActivityEntry[], :info, "x" ^ 1000)).message
    @test length(long) == 300 && endswith(long, "…")

    # dedupe: only an equal message of the same severity at the front
    d = activity_add(ActivityEntry[], :warning, "read failed"; dedupe = true)
    @test length(activity_add(d, :warning, "read failed"; dedupe = true)) == 1
    @test length(activity_add(d, :info, "read failed"; dedupe = true)) == 2
    @test length(activity_add(d, :warning, "read failed"; dedupe = false)) == 2
    @test length(activity_add(activity_add(d, :info, "other"), :warning, "read failed"; dedupe = true)) == 3
    @test length(activity_add(d, :warning, ""; dedupe = true)) == 1

    # lines for the window: newest first, `HH:MM tag message`, continuation lines indented, at most 3 lines per entry, all entries reachable
    @test activity_lines(ActivityEntry[]) == ["No events yet."]
    @test activity_lines(log) == ["10:00 warn third", "10:00 refused second", "10:00 info first"]
    tb = activity_lines(big); @test length(tb) == 50 && occursin(r"^\d\d:\d\d info e57$", tb[1]) && occursin(r"info e8$", tb[end])   # all 50, the oldest is last
    longmsg = "Zarr store ends 2026-12-02; showing 2026-12-02 instead of 2026-12-05. Choose NetCDF files for later dates and then some more words here."
    ll = activity_lines(activity_add(ActivityEntry[], :refusal, longmsg; time = t0))
    @test length(ll) == 3 && all(l -> length(l) <= 44, ll) && startswith(ll[1], "10:00 refused Zarr store ends") && startswith(ll[2], "  ") && startswith(ll[3], "  ") && endswith(ll[3], "…")
    @test length(activity_lines(activity_add(ActivityEntry[], :info, "short"; time = t0))) == 1
    two = activity_lines(activity_add(ActivityEntry[], :warning, "w" ^ 100; time = t0); maxlines = 2); @test length(two) == 2 && endswith(two[2], "…")
    worst = ActivityEntry[]; for i in 1:60; worst = activity_add(worst, (:info, :warning, :refusal)[i % 3 + 1], "x" ^ 300; time = t0); end
    @test length(worst) == 50 && length(activity_lines(worst)) == 150 && all(l -> length(l) <= 44, activity_lines(worst))   # 50 entries of 3 lines
end

@testset "activity log stays out of the data snapshot" begin
    jld2 = Climatology.JLD2
    log = activity_add(activity_add(ActivityEntry[], :refusal, "SECRET-ACTIVITY-REFUSAL"), :info, "SECRET-ACTIVITY-EXPORT")
    tx = collect(2020.0:0.1:2020.4); lat = [0.0, 1.0]
    sections = (series = (tx = tx, sst = collect(1.0:5.0)), map = (field = ones(3, 2), lon = [1.0, 2.0, 3.0], lat = lat, colorrange = (0, 1)),
                selection = (requested = (1.0, 2.0), cell_centre = (1.0, 2.0)), polygon = (verts = [(1.0, 2.0), (2.0, 2.0), (2.0, 3.0)], closed = true),
                cursor = (day_commit = Date(2020, 1, 1),), display = (nday = 1,))
    snap = build_snapshot(; meta = (data_source = "x", provenance = "p"), sections...)

    # the snapshot has named sections only, none of them an activity section
    allowed = Set(["series", "map", "selection", "polygon", "cursor", "display", "meta"])
    @test issubset(Set(keys(snap)), allowed) && !any(k -> occursin("activity", lowercase(k)), keys(snap))
    @test !any(k -> occursin("activity", lowercase(k)), keys(snap["meta"]))

    # an entry, or the whole log, cannot be put into any section: the builder refuses what is not plain data
    @test_throws ArgumentError build_snapshot(; meta = (activity = log,), sections...)
    @test_throws ArgumentError build_snapshot(; meta = (last = log[1],), sections...)
    @test_throws ArgumentError build_snapshot(; meta = (;), sections..., display = (activity = log,))

    # nothing of the log reaches the written file; it has the same sections
    dir = mktempdir(); f = joinpath(dir, "s.jld2")
    write_snapshot(f, snap, jld2)
    ks = jld2.jldopen(f -> collect(keys(f)), f)
    @test issubset(Set(ks), allowed) && !any(k -> occursin("activity", lowercase(k)), ks)
    @test !occursin("SECRET-ACTIVITY", String(read(f)))      # the log's text is not in the file's bytes either
end

@testset "activity events: poly_log_event, lonlat_label, native_unavailable_text" begin
    # only a change of the closed flag says something
    @test poly_log_event(false, true, 4) == "Polygon closed: 4 vertices" && poly_log_event(false, true, 3) == "Polygon closed: 3 vertices"
    @test poly_log_event(true, false, 3) == "Polygon reopened or cleared" && poly_log_event(true, false, 0) == "Polygon reopened or cleared"
    @test poly_log_event(false, false, 5) === nothing && poly_log_event(true, true, 5) === nothing
    @test poly_log_event(false, false, 0) === nothing                                   # clearing an unclosed polygon: nothing
    # a sequence of writes as poly_set! makes them (every edit writes the flag): close, undo, clear, close, clear
    prev = false; events = String[]
    for (c, n) in ((false, 1), (false, 2), (false, 3), (true, 3), (true, 3), (false, 2), (false, 0), (true, 3), (false, 0), (false, 0))
        e = poly_log_event(prev, c, n); e === nothing || push!(events, e); prev = c
    end
    @test events == ["Polygon closed: 3 vertices", "Polygon reopened or cleared", "Polygon closed: 3 vertices", "Polygon reopened or cleared"]
    # the one longitude/latitude formatter
    @test lonlat_label(205.125, 25.125) == "154.875°W, 25.125°N" && lonlat_label(-154.875, -25.5) == "154.875°W, 25.5°S"
    @test lonlat_label(0, 0) == "0°, 0°" && lonlat_label(180, 20) == "180°, 20°N" && lonlat_label(10, 20; digits = 0) == "10°E, 20°N"
    @test series_insert(:native, (lon = 205.125, lat = 25.125)) == "Cell " * lonlat_label(205.125, 25.125)
    # the startup note: demo mode names no folder; otherwise the reason, with long paths clipped
    @test native_unavailable_text("demo", "Temporary demo data (short_demo) in /var/folders/xx/yy/T/jl_abc123/demo; native Zarr is not used in demo mode.") == "Native series: not used in demo mode"
    @test native_unavailable_text(:demo, "") == "Native series: not used in demo mode"
    @test native_unavailable_text("local", "") == "Native series unavailable: no Zarr store" && native_unavailable_text(:local, "  ") == "Native series unavailable: no Zarr store"
    t = native_unavailable_text("local", "Native OISST Zarr folder not found: /Users/someone/a/very/long/folder/name/that/goes/on/zarr_out; could not load", path_chars = 30)
    @test startswith(t, "Native series unavailable: Native OISST Zarr folder not found: ") && !occursin("/that/goes/on", t) && occursin("…", t) && endswith(t, "could not load")
    @test native_unavailable_text("local", "short reason") == "Native series unavailable: short reason"
end

@testset "missing_days_text: the count of missing days in the series sentence" begin
    @test missing_days_text(0) == "" && missing_days_text(1) == " (1 missing day)" && missing_days_text(2) == " (2 missing days)" && missing_days_text(365) == " (365 missing days)"
end

# S2a: the text functions take the words of the time step (`words`, from TimeAxes.unit_words); the default is the daily wording the app has always shown.
@testset "unit words in the core text: daily default unchanged, hourly and monthly wordings" begin
    U = Climatology.TimeAxes.unit_words
    day, hour, month = U(Day(1)), U(Hour(1)), U(Month(1))
    # the default is the daily text, the same as passing the daily words
    @test play_speed_text(5.0, 1) == play_speed_text(5.0, 1; words = day) == "5 fps, 1 day per frame"
    @test play_speed_text(5.0, 1; words = hour) == "5 fps, 1 hour per frame" && play_speed_text(2.5, 6; words = hour) == "2.5 fps, 6 hours per frame"
    @test play_speed_text(5.0, 1; words = month) == "5 fps, 1 month per frame" && play_speed_text(5.0, 12; words = month) == "5 fps, 12 months per frame"
    @test isequal(parse_play_speed("31"), parse_play_speed("31"; words = day))              # isequal: fps is NaN in an error, and NaN != NaN
    @test occursin("then optionally days per frame (1 to 3650)", parse_play_speed("x").message)
    @test occursin("then optionally hours per frame (1 to 3650)", parse_play_speed("x"; words = hour).message)
    @test parse_play_speed("5, 2"; words = hour) == parse_play_speed("5, 2")                         # a good text parses the same
    @test missing_days_text(1) == missing_days_text(1; words = day) == " (1 missing day)"
    @test missing_days_text(3; words = hour) == " (3 missing hours)" && missing_days_text(1; words = hour) == " (1 missing hour)"
    @test missing_days_text(2; words = month) == " (2 missing months)" && missing_days_text(0; words = hour) == ""
    @test details_text() == details_text(; words = day)
    @test occursin("Running mean: off (daily values)", details_text()) && occursin("Running mean: off (hourly values)", details_text(; words = hour))
    @test occursin("Running mean: off (monthly values)", details_text(; words = month))
    @test occursin("Running mean: 24 hours", details_text(; nday = 24, words = hour)) && occursin("Running mean: 7 days", details_text(; nday = 7))
    @test density_note("daily values", "x", 5) == density_note("daily values", "x", 5; words = day)
    @test occursin("5 valid days", density_note("daily values", "x", 5)) && occursin("5 valid hours", density_note("hourly values", "x", 5; words = hour))
    @test occursin("12 valid months; red 25.0 %", density_note("monthly values", "x", 12; share = 0.25, words = month))
    @test occursin("no valid data", density_note("hourly values", "x", 0; words = hour))
    @test video_days(3, 3, 1) == video_days(3, 3, 1; words = day) && occursin("at least two days in the range", video_days(3, 3, 1).message)
    @test occursin("at least two hours in the range", video_days(3, 3, 1; words = hour).message)
    @test occursin("raise the days per frame in Speed", video_days(1, 4001, 1).message) && occursin("raise the hours per frame in Speed", video_days(1, 4001, 1; words = hour).message)
    days = collect(Date(2000, 1, 1):Day(1):Date(2000, 12, 31))
    @test resolve_range("2030, 2031", days).message == resolve_range("2030, 2031", days; words = day).message
    @test startswith(resolve_range("2030, 2031", days).message, "Fewer than two days of data between")
    @test startswith(resolve_range("2030, 2031", days; words = month).message, "Fewer than two months of data between")
end

# S2a/S2b: `decimal_year_legacy` stays the old formula (365.25), which schema-1 snapshots hold; the series and `dates_for_series` use `decimal_year` (S2b).
@testset "decimal_year_legacy is the old formula; the series use decimal_year (dates_for_series)" begin
    f(d) = year(d) + (dayofyear(d) - 1) / 365.25                                  # the old inline expression, written out
    g(d) = year(d) + (dayofyear(d) - 1) / daysinyear(year(d))                     # the S2b expression, written out
    ds = collect(Date(1982, 1, 1):Day(1):Date(2026, 12, 31))
    @test all(Climatology.TimeAxes.decimal_year_legacy(d) == f(d) for d in ds)     # bit-identical, for every OISST day
    @test all(Climatology.TimeAxes.decimal_year(d) == g(d) for d in ds)
    tx = Climatology.TimeAxes.decimal_year.(ds[1:30])
    @test dates_for_series(tx, [ds[1:30]]) == ds[1:30] && dates_for_series(tx, [ds[2:31]]) == Date[]
    @test dates_for_series(Climatology.TimeAxes.decimal_year_legacy.(ds[1:30]), [ds[1:30]]) == Date[]      # the two scales differ by more than the 1e-9 tolerance
end
