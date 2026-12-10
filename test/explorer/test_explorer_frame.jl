# Synthetic test of the display frame in explorer_core.jl: no Makie, no network, no OISST data.
# Run: julia --startup-file=no test/explorer/test_explorer_frame.jl
using Test, Dates
using Climatology.OISSTExplorer.ExplorerCore   # the package module (moved to src/OISSTExplorer/)

@testset "display frame" begin
    @testset "constants" begin
        @test FRAME_CENTRE == -160.0 && FRAME_WEST == -340.0 && FRAME_EAST == 20.0          # the default frame: the seam is 20°E, through Africa
        @test frame_west(20) == -160.0 && frame_east(20) == 200.0 && frame_west() == FRAME_WEST && frame_east() == FRAME_EAST
    end

    @testset "data <-> display longitude" begin
        @test data_to_display(205; centre = 20.0) == -155
        @test data_to_display(200; centre = 20.0) == -160            # the seam belongs to the west edge: [-160, 200)
        @test data_to_display(199.875; centre = 20.0) == 199.875
        @test data_to_display(0.125; centre = 20.0) == 0.125 && data_to_display(359.875; centre = 20.0) == -0.125
        @test data_to_display(-160; centre = 20.0) == -160 && data_to_display(360; centre = 20.0) == 0 && data_to_display(-540; centre = 20.0) == 180
        @test display_to_data(-155) == 205 && display_to_data(-160) == 200 && display_to_data(0) == 0 && display_to_data(200) == 200
        for lon in 0.125:0.25:359.875                    # every OISST column: round trip, and inside the display interval
            x = data_to_display(lon; centre = 20.0)
            @test frame_west(20.0) <= x < frame_east(20.0)
            @test display_to_data(x) ≈ lon
        end
        for x in -160:5:199                              # the other way round
            @test data_to_display(display_to_data(x); centre = 20.0) ≈ x
        end
        @test wrap180(205) == -155 && wrap180(-180) == 180 && wrap180(180) == 180 && wrap180(0) == 0 && wrap180(540) == 180
    end

    @testset "column order of the plotted grid" begin
        lon = collect(range(0.125, 359.875; length = 1440))
        perm, ld = display_order(lon; centre = 20.0)
        @test issorted(ld) && length(ld) == 1440 && ld[1] ≈ -159.875 && ld[end] ≈ 199.875
        @test perm[1] == 801 && perm[640] == 1440 && perm[641] == 1 && perm[end] == 800     # 200.125 ... 359.875, then 0.125 ... 199.875
        @test all(i -> data_to_display(lon[perm[i]]; centre = 20.0) ≈ ld[i], 1:1440)
        A = reshape(1.0:(1440 * 6), 1440, 6)
        @test from_display_order(to_display_order(A, perm), perm) == A
        @test to_display_order(A, perm)[1, :] == A[801, :]
        @test size(to_display_order(rand(1440, 720), perm)) == (1440, 720)
        # a value at 205 E shows at -155
        z = zeros(1440, 2); z[findfirst(≈(205.125), lon), 1] = 1
        zd = to_display_order(z, perm); @test ld[findfirst(==(1.0), zd[:, 1])] ≈ -154.875
        # an unsorted data grid is handled too
        perm2, ld2 = display_order([300.0, 10.0, 100.0]; centre = 20.0); @test ld2 == [-60.0, 10.0, 100.0] && perm2 == [1, 2, 3]
    end

    @testset "paths in the display frame" begin
        box = [(199.0, 0.0), (201.0, 0.0), (201.0, 1.0), (199.0, 1.0), (199.0, 0.0)]     # touches the seam: one piece
        @test display_path(box; centre = 20.0) == [(199.0, 0.0), (201.0, 0.0), (201.0, 1.0), (199.0, 1.0), (199.0, 0.0)]
        far = [(355.0, 0.0), (365.0, 0.0), (365.0, 10.0), (355.0, 10.0), (355.0, 0.0)]   # across 0 E
        @test display_path(far; centre = 20.0) == [(-5.0, 0.0), (5.0, 0.0), (5.0, 10.0), (-5.0, 10.0), (-5.0, 0.0)]
        @test display_path([(205.0, 25.0)]; centre = 20.0) == [(-155.0, 25.0)]
        @test isempty(display_path(Tuple{Float64,Float64}[]; centre = 20.0))
    end

    @testset "labels wrap to -180...180" begin
        @test lon_label(0) == "0°" && lon_label(20) == "20°E" && lon_label(45) == "45°E" && lon_label(180) == "180°"
        @test lon_label(205) == "155°W" && lon_label(-155) == "155°W" && lon_label(-180) == "180°" && lon_label(199.9) == "160.1°W"
        @test lon_label(-45) == "45°W" && lon_label(340) == "20°W" && lon_label(12.5) == "12.5°E"
        @test lat_label(0) == "0°" && lat_label(25) == "25°N" && lat_label(-40) == "40°S" && lat_label(12.5) == "12.5°N"
    end

    @testset "ticks" begin
        v, l = lon_ticks(frame_west(20.0), frame_east(20.0))      # the whole map (centre 20): 45 degrees, aligned on multiples of 45
        @test v == [-135.0, -90, -45, 0, 45, 90, 135, 180] && all(x -> x % 45 == 0, v)
        @test l == ["135°W", "90°W", "45°W", "0°", "45°E", "90°E", "135°E", "180°"]
        @test length(v) == length(l)
        @test maximum(diff(v)) <= 60                                # the decision: 45 preferred, 60 acceptable
        v, l = lon_ticks(FRAME_WEST, FRAME_EAST)                  # the default map, -340...20: the same rule
        @test v == collect(-315.0:45:0) && l == ["45°E", "90°E", "135°E", "180°", "135°W", "90°W", "45°W", "0°"] && maximum(diff(v)) <= 60
        v, _ = lat_ticks(-90, 90); @test v == collect(-90.0:10:90) && maximum(diff(v)) <= 20
        v, l = lat_ticks(-89, 89); @test v == collect(-80.0:10:80) && l[1] == "80°S" && l[end] == "80°N"
        for (a, b) in ((-160, 200), (-60, 60), (-20, 60), (0, 20), (150, 200), (-10, 10))   # zoomed views: always a few, evenly spaced ticks
            v, l = lon_ticks(a, b)
            @test 2 <= length(v) <= 10 && length(v) == length(l) && all(a - 1e-9 .<= v .<= b + 1e-9)
            @test allequal(round.(diff(v); digits = 9))
        end
        v, l = lon_ticks(-20, 60); @test v == collect(-20.0:10:60) && l[1] == "20°W" && l[3] == "0°"
        v, _ = lon_ticks(190, 200); @test all(x -> x % 1 == 0, v)
        v, _ = lat_ticks(0, 90); @test maximum(diff(v)) <= 20
        @test isempty(first(lon_ticks(10.1, 10.2))) || all(10.1 .<= first(lon_ticks(10.1, 10.2)) .<= 10.2)
    end

    @testset "clicks and the polygon check" begin
        @test propose_point((205.0, 25.0); centre = 20.0) == (-155.0, 25.0)        # a click is already in display longitude
        @test propose_point((-155.0, 25.0); centre = 20.0) == (-155.0, 25.0)
        @test propose_point((200.0, 0.0); centre = 20.0) == (-160.0, 0.0)          # the edge wraps to the other edge
        @test propose_point((10.0, 95.0); centre = 20.0) == (10.0, 89.0) && propose_point((10.0, -95.0); centre = 20.0) == (10.0, -89.0)
        @test display_to_data(propose_point((-155.0, 25.0); centre = 20.0)[1]) == 205

        across0 = [(-10.0, 0.0), (10.0, 0.0), (10.0, 10.0), (-10.0, 10.0)]            # across Greenwich: valid now
        @test polygon_check(across0, true; centre = 20.0) === :ok
        @test polygon_check([(100.0, 0.0), (190.0, 0.0), (190.0, 10.0)], true; centre = 20.0) === :ok
        @test polygon_check([(-170.0, 0.0), (10.0, 0.0), (10.0, 10.0)], true; centre = 20.0) === :outside_range   # beyond the 160 W edge
        @test polygon_check([(100.0, 0.0), (210.0, 0.0), (210.0, 10.0)], true; centre = 20.0) === :outside_range
        @test polygon_check([(-160.0, 0.0), (200.0, 0.0), (200.0, 10.0)], true; centre = 20.0) === :ok            # exactly on the edges
        @test occursin("160°W", polygon_reason(:outside_range; centre = 20.0))
        @test occursin("160°W", polygon_stat_text((status = :outside_range, mean = NaN, n_valid = 0, n_inside = 0), "d", "f", "degC"; centre = 20.0))
        @test occursin("160°W", poly_text(PolyState{Tuple{Float64,Float64}}(); centre = 20.0))
    end

    @testset "mask and mean on the display grid" begin
        lon = collect(range(0.125, 359.875; length = 1440)); lat = collect(range(-89.875, 89.875; length = 720))
        perm, ld = display_order(lon; centre = 20.0)
        field = [Float64(mod(l, 360)) for l in lon, _ in lat]              # the field value is the data longitude
        fd = to_display_order(field, perm)
        square = [(-10.0, 0.0), (10.0, 0.0), (10.0, 10.0), (-10.0, 10.0)]  # across 0 E, 20 x 10 degrees
        m = polygon_mask(ld, lat, square)
        @test count(m) == 80 * 40 && mask_spans(m, ld)                     # one block in display order, two blocks in data order
        mdata = from_display_order(m, perm)
        @test count(mdata) == count(m) && any(mdata[1:100, :]) && any(mdata[1340:end, :]) && !any(mdata[101:1339, :])
        st = polygon_stat(square, true, ld, lat, fd; mask = m, centre = 20.0)
        @test st.status === :ok && st.n_inside == 3200 && st.n_valid == 3200
        east = [(30.0, 0.0), (50.0, 0.0), (50.0, 10.0), (30.0, 10.0)]
        me = polygon_mask(ld, lat, east); @test !mask_spans(me, ld) && count(me) == 3200
        @test polygon_stat(east, true, ld, lat, fd; centre = 20.0).mean ≈ 40.0 atol = 0.2     # the mean of the data longitude, a different value for each place
        pac = [(-155.0, 20.0), (-150.0, 20.0), (-150.0, 30.0)]                  # in the Pacific, data longitude 205...210
        mp = polygon_mask(ld, lat, pac); @test any(from_display_order(mp, perm)[820:841, :]) && !mask_spans(mp, ld)
        @test 205 <= polygon_stat(pac, true, ld, lat, fd; mask = mp, centre = 20.0).mean <= 210
        @test !mask_spans(falses(1440, 720), ld)
    end

    @testset "other centres: the window, the order of the columns, the seam, the polygon range" begin
        lon = collect(range(0.125, 359.875; length = 1440)); lat = collect(range(-89.875, 89.875; length = 720))
        for c in (-160.0, 20.0, 100.0, 180.0, 300.0)
            @test frame_west(c) == c - 180 && frame_east(c) == c + 180
            for l in (-540.0, -1.0, 0.0, 0.125, 20.0, 179.9, 180.0, 205.0, 359.875, 360.0, 725.0)
                x = data_to_display(l; centre = c)
                @test frame_west(c) <= x < frame_east(c)               # always inside the window
                @test (d = mod(x - l, 360); d < 1e-9 || d > 360 - 1e-9)   # the same meridian
                @test display_to_data(x) ≈ mod(l, 360) atol = 1e-9
            end
            perm, ld = display_order(lon; centre = c)
            @test issorted(ld) && length(ld) == 1440 && sort(perm) == 1:1440     # every column once, in ascending display longitude
            @test ld[1] ≈ frame_west(c) + 0.125 && ld[end] ≈ frame_east(c) - 0.125
            @test all(i -> data_to_display(lon[perm[i]]; centre = c) ≈ ld[i], 1:1440)
            A = rand(1440, 3); @test from_display_order(to_display_order(A, perm), perm) == A
            @test propose_point((frame_east(c) + 5, 10.0); centre = c)[1] ≈ frame_west(c) + 5     # a click past the edge wraps
        end
        # centre 180: 0...360, the seam on Greenwich, so no polygon is split by the data order
        c = 180.0
        perm, ld = display_order(lon; centre = c); @test perm == 1:1440 && ld ≈ lon
        at0 = data_to_display(0.0; centre = c); @test at0 == 0.0
        east = [(-10.0 + 360, 0.0), (10.0 + 360, 0.0), (10.0 + 360, 10.0), (-10.0 + 360, 10.0)]      # 350 ... 370: beyond the window
        @test polygon_check(east, true; centre = c) === :outside_range
        @test polygon_check([(350.0, 0.0), (359.0, 0.0), (359.0, 10.0)], true; centre = c) === :ok
        @test polygon_check([(-10.0, 0.0), (10.0, 0.0), (10.0, 10.0)], true; centre = c) === :outside_range   # a polygon across Greenwich is cut by the edge
        m = polygon_mask(ld, lat, [(100.0, 0.0), (140.0, 0.0), (140.0, 10.0)]); @test !mask_spans(m, ld, at0)
        @test occursin("0°", polygon_reason(:outside_range; centre = c)) && occursin("0°…360°E", polygon_reason(:outside_range; centre = c))
        # centre 100: the window is -80...280, Greenwich is inside it and the data order breaks there
        c = 100.0
        perm, ld = display_order(lon; centre = c); @test ld[1] ≈ -79.875 && ld[end] ≈ 279.875 && perm[1] == 1121
        at0 = data_to_display(0.0; centre = c); @test at0 == 0.0
        sq = [(-10.0, 0.0), (10.0, 0.0), (10.0, 10.0), (-10.0, 10.0)]
        m = polygon_mask(ld, lat, sq); @test count(m) == 80 * 40 && mask_spans(m, ld, at0)
        # centre -160 (the default): window -340...20; Greenwich is inside, the seam (20°E) is in Africa
        c = -160.0
        perm, ld = display_order(lon; centre = c); @test ld[1] ≈ -339.875 && ld[end] ≈ 19.875
        @test data_to_display(10.0; centre = c) == 10.0 && data_to_display(25.0; centre = c) == -335.0 && data_to_display(205.0; centre = c) == -155.0
        pac = [(-200.0, 20.0), (-150.0, 20.0), (-150.0, 30.0)]               # one piece in the Pacific, across the 180° meridian
        @test polygon_check(pac, true; centre = c) === :ok; @test polygon_check(pac, true; centre = 20.0) === :outside_range
        mp = polygon_mask(ld, lat, pac); @test count(mp) > 100 && !mask_spans(mp, ld, data_to_display(0.0; centre = c))
        # wording follows the centre
        @test occursin("20°E edge", poly_text(PolyState{Tuple{Float64,Float64}}())) && occursin("160°W edge", poly_text(PolyState{Tuple{Float64,Float64}}(); centre = 20.0))
        @test occursin("-340°…20°E", polygon_reason(:outside_range)) && occursin("-160°…200°E", polygon_reason(:outside_range; centre = 20.0))
        @test occursin("20°E edge", polygon_stat_text((status = :outside_range, mean = NaN, n_valid = 0, n_inside = 0), "d", "f", "degC"))
    end

    @testset "re-centring a polygon" begin
        @test reframe_polygon(Float64[], -160.0) == (:empty, 0.0)
        # centre 20 (-160...200) to -160 (-340...20): a polygon at 150...160 moves 360 to the left
        @test reframe_polygon([150.0, 160.0, 160.0], -160.0) == (:shift, -360.0)
        @test reframe_polygon([-10.0, 10.0, 10.0, -10.0], -160.0) == (:shift, 0.0)           # across Greenwich: unchanged
        @test reframe_polygon([10.0, 30.0, 30.0, 10.0], -160.0)[1] === :straddles           # 10...30 crosses the new edge, 20 degE
        @test reframe_polygon([-150.0, -100.0], 20.0) == (:shift, 0.0)                       # inside both windows
        @test reframe_polygon([-170.0, -150.0], 20.0)[1] === :straddles                      # -170 is outside -160...200: it wraps to 190, -150 does not
        @test reframe_polygon([-330.0, -320.0], 20.0) == (:shift, 360.0)                     # a polygon in the far west of -340...20 moves 360 to the right
        @test reframe_polygon([Float64(Float32(100.375))], 180.0) == (:shift, 0.0)           # Float32 vertices: the shift is a whole number of turns
        for c in (-160.0, 0.0, 20.0, 180.0), x in (-300.0, -200.0, -10.0, 0.0, 100.0, 190.0)   # a single vertex never straddles; it keeps its meridian
            st, sh = reframe_polygon([x], c); @test st === :shift && sh % 360 == 0 && display_to_data(x + sh) ≈ display_to_data(x)
        end
        @test centre_label(-160.0) == "160°W (edge 20°E)" && centre_label(0.0) == "0° (edge 180°)" && centre_label(180.0) == "180° (edge 0°)"
    end

    @testset "the text of the Centre box" begin
        ok(t) = (r = parse_centre(t); @test r.kind === :ok && r.message == ""; r.centre)
        @test ok("-160") == -160.0 && ok("20") == 20.0 && ok("180") == 180.0 && ok("0") == 0.0 && ok("+20") == 20.0
        @test ok("  20  ") == 20.0 && ok("20.5") == 20.5 && ok("20,5") == 20.5 && ok(".5") == 0.5 && ok("12.3456") == 12.346
        @test ok("160W") == -160.0 && ok("160 w") == -160.0 && ok("20E") == 20.0 && ok("20°E") == 20.0 && ok("160 °W") == -160.0 && ok("0°") == 0.0
        @test ok("200") == -160.0 && ok("-200") == 160.0 && ok("360") == 0.0 && ok("-180") == 180.0 && ok("540") == 180.0 && ok("720.5") == 0.5   # wrapped to (-180, 180]
        @test ok("") == FRAME_CENTRE && ok("   ") == FRAME_CENTRE && ok("default") == FRAME_CENTRE && ok("Reset") == FRAME_CENTRE
        for t in ("abc", "20 40", "1e3", "20N", "--5", "NaN", "Inf", "20E20", "°", "20 20E", "W", "e")
            r = parse_centre(t); @test r.kind === :error && isnan(r.centre) && startswith(r.message, "Centre must be one longitude in degrees east")
        end
        @test occursin("(got \"20 40\")", parse_centre("20 40").message)
        for c in (-160.0, 0.0, 20.0, 180.0, 12.5)                               # the text of a centre reads back as the same centre
            @test parse_centre(string(c)).centre == c
        end
    end

    @testset "the animation: speed text and the next frame" begin
        ok(t) = (r = parse_play_speed(t); @test r.kind === :ok && r.message == ""; (r.fps, r.step))
        @test ok("5") == (5.0, 1) && ok("5, 1") == (5.0, 1) && ok("10, 7") == (10.0, 7) && ok("2.5; 30") == (2.5, 30) && ok("  1   365 ") == (1.0, 365) && ok("0.5") == (0.5, 1)
        @test ok("30") == (30.0, 1) && ok("30, 3650") == (30.0, 3650) && ok("7.0, 2.0") == (7.0, 2)
        @test ok("") == (5.0, 1) && ok("  ") == (5.0, 1) && ok("Default") == (5.0, 1) && PLAY_DEFAULT_TEXT == "5, 1" && PLAY_MAX_FPS == 30.0 && PLAY_MAX_STEP == 3650
        for t in ("abc", "0", "-5", "31", "5, 0", "5, -1", "5, 1.5", "5, 3651", "5, 1, 1", "Inf", "NaN", "5, x", ",", "1e9")
            r = parse_play_speed(t); @test r.kind === :error && isnan(r.fps) && r.step == 0 && startswith(r.message, "Speed must be frames per second")
        end
        @test occursin("(got \"31\")", parse_play_speed("31").message) && occursin("at most 30", parse_play_speed("31").message)
        # the next frame: from the committed day, inside the range
        @test play_next(1, 1, 1:10) == (:advance, 2) && play_next(5, 3, 1:10) == (:advance, 8) && play_next(9, 5, 1:10) == (:advance, 10)       # never beyond the last day
        @test play_speed_text(5.0, 1) == "5 fps, 1 day per frame" && play_speed_text(2.5, 7) == "2.5 fps, 7 days per frame" && play_speed_text(30, 365) == "30 fps, 365 days per frame"
        @test video_days(1, 9, 2) == (ok = true, days = [1, 3, 5, 7, 9], message = "") && video_days(1, 10, 4).days == [1, 5, 9, 10]           # the days Play shows
        @test video_days(3, 3, 1).ok == false && occursin("at least two days", video_days(3, 3, 1).message) && isempty(video_days(5, 2, 1).days)
        @test video_days(1, 4001, 1).ok == false && occursin("4001 frames is more than the limit of 3000", video_days(1, 4001, 1).message)
        @test video_days(1, 4001, 2).ok && length(video_days(1, 4001, 2).days) == 2001 && video_days(1, 40, 1; max_frames = 40).ok && !video_days(1, 41, 1; max_frames = 40).ok
        @test play_next(10, 1, 1:10) == (:finished, 10) && play_next(12, 1, 1:10) == (:finished, 12)
        @test play_next(3, 1, 5:20) == (:advance, 5) && play_next(5, 2, 5:20) == (:advance, 7)                                           # before the range: start at its first day
        @test play_next(20, 1, 5:20) == (:finished, 20) && play_next(1, 1, 1:1) == (:finished, 1)
        n = 1; steps = 0
        while true
            a, t = play_next(n, 7, 1:100); a === :advance || break
            n = t; steps += 1
        end
        @test n == 100 && steps == 15                                                                                                    # 1, 8, ..., 99, 100
    end

    @testset "contour label" begin
        @test contour_xlabel(()) == "longitude"
        @test occursin("contours: anomaly 1.0 °C (black)", contour_xlabel((("anomaly", 1.0, :black, ""),)))
    end
end

@testset "quantity names and provenance" begin
    names = (NAME_SST, NAME_ANOM_PROVIDED, NAME_ANOM_MONTHLY, NAME_ANOM_DAILY)
    @test names == ("Sea-surface temperature", "OISST anomaly (provided)", "Monthly-climatology anomaly", "Daily-climatology anomaly")
    @test length(unique(names)) == 4
    @test quantity_name("sst") == NAME_SST && quantity_name("anom") == NAME_ANOM_PROVIDED && quantity_name("anom_recompute") == NAME_ANOM_MONTHLY
    @test_throws ArgumentError quantity_name("nope")
    @test_throws ArgumentError quantity_definition("nope")
    # every definition differs, and none is empty
    defs = [quantity_definition(v) for v in ("sst", "anom", "anom_recompute", "series_anomaly")]
    @test length(unique(defs)) == 4 && all(!isempty, defs)
    @test occursin("monthly", quantity_definition("anom_recompute")) && occursin("calendar-day", quantity_definition("series_anomaly"))
    @test map_title("anom_recompute", "2026-12-04") == "Monthly-climatology anomaly, 2026-12-04"
    @test series_quantity(:anom) == NAME_ANOM_DAILY && series_quantity(:sst) == NAME_SST
    @test series_quantity(:both) == "Daily-climatology anomaly and sea-surface temperature"
    @test_throws ArgumentError series_quantity(:other)
    # no label may call two different quantities "SST anomaly"
    @test !any(occursin(r"\bSST anomaly", n) for n in names)     # word boundary: "OISST anomaly (provided)" is a different name
    @test occursin(r"\bSST anomaly", "SST anomaly (recomputed)")  # the check does catch the old wording
    @test density_title() == "Density" && density_title("x") == "Density: x"

    p = provenance_text(; mode = "local", map_variable = "anom", map_source = "NetCDF files", series = "native 0.25° cell",
                        series_shown = :both, version = "Climatology.jl v1")
    @test occursin("local OISST files (read only)", p) && occursin("Map: OISST anomaly (provided) =", p)
    @test occursin("Series: Daily-climatology anomaly = SST minus the 1992–2011 calendar-day mean", p) && occursin(", and sea-surface temperature", p)
    @test !occursin("anomaly, Daily-climatology", p) && occursin("Reference period 1992–2011", p)
    @test occursin("Map centred on 160°W, edge at 20°E", p) && endswith(p, "Climatology.jl v1")
    @test occursin("Map centred on 20°E, edge at 160°W", provenance_text(; centre = 20.0)) && occursin("Map centred on 180°, edge at 0°", provenance_text(; centre = 180.0))
    # an SST series needs no anomaly definition; no series, no series text; nothing known, only the frame
    @test !occursin("calendar-day", provenance_text(; map_variable = "sst", series_shown = :sst))
    @test !occursin("Series:", provenance_text(; map_variable = "sst"))
    @test provenance_text(; reference = "") == "Map centred on 160°W, edge at 20°E"
    @test occursin("demo", provenance_text(; mode = "demo"))
end

@testset "refusal log decisions and the cursor readout" begin
    # refusals: logged once per reason; a served request ends the state
    @test refusal_transition(nothing, :not_on_axis) == (true, :not_on_axis)           # first refusal: log
    @test refusal_transition(:not_on_axis, :not_on_axis) == (false, :not_on_axis)     # the same reason again (the next date): no new entry
    @test refusal_transition(:not_on_axis, :anom_not_in_zarr) == (true, :anom_not_in_zarr)   # another reason: log it
    @test refusal_transition(:anom_not_in_zarr, nothing) == (false, nothing)          # a map loaded: nothing to log, state reset
    @test refusal_transition(nothing, nothing) == (false, nothing)
    # a whole sequence: slide past the end three days, load a map, slide past again
    st = Ref{Union{Nothing,Symbol}}(nothing); logged = Bool[]
    for r in (:not_on_axis, :not_on_axis, :not_on_axis, nothing, :not_on_axis)
        l, st[] = refusal_transition(st[], r); push!(logged, l)
    end
    @test logged == [true, false, false, false, true]
    # cursor box: the map day is named whenever it differs, not only during a drag
    d1, d2 = Date(2026, 12, 2), Date(2026, 12, 6)
    @test cursor_readout(d1, d1) == "Cursor: 2026-12-02"
    @test cursor_readout(d2, d1) == "Cursor: 2026-12-06  (map shows 2026-12-02)"       # past the Zarr end after a refusal (the handle is committed, the map is not)
    @test cursor_readout(d1, d2) == "Cursor: 2026-12-02  (map shows 2026-12-06)"
    @test cursor_readout(d1, nothing) == "Cursor: 2026-12-02  (no map yet)"
end

@testset "series title and insert" begin
    # title: the quantity, whole, then the source
    @test series_title(:anom, :native) == "Daily-climatology anomaly (Zarr)" && series_title(:sst, :native) == "Sea-surface temperature (Zarr)"
    @test series_title(:both, :polygon) == "Daily-climatology anomaly and sea-surface temperature (Zarr)"
    @test series_title(:anom, :box) == "Daily-climatology anomaly (box table)" && series_title(:sst, :box) == "Sea-surface temperature (box table)"
    @test series_title(:both, :box) == "Daily-climatology anomaly and sea-surface temperature (box table)"
    @test series_title(:anom, :none) == NAME_ANOM_DAILY && series_title(:sst, :none) == NAME_SST
    for sh in (:anom, :sst, :both), k in (:native, :polygon, :box, :none)
        @test startswith(series_title(sh, k), series_quantity(sh))                      # the fixed names are never shortened
    end
    @test series_title(:anom, :native) == series_title(:anom, :polygon)                  # native cell and polygon are both Zarr
    @test_throws ArgumentError series_title(:anom, :nope); @test_throws ArgumentError series_title(:other, :native)

    # insert: wrapped longitude, three decimals
    @test series_insert(:native, (lon = 205.125, lat = 25.125)) == "Cell 154.875°W, 25.125°N"
    @test series_insert(:native, (lon = 10.125, lat = -19.875)) == "Cell 10.125°E, 19.875°S"
    @test series_insert(:native, (lon = 0.125, lat = 0.125)) == "Cell 0.125°E, 0.125°N"
    @test series_insert(:box, (lon = 205.0, lat = 25.0)) == "10×10° box near selected point, centre 155°W, 25°N"
    @test series_insert(:box, (lon = 5.0, lat = -35.0)) == "10×10° box near selected point, centre 5°E, 35°S"
    @test series_insert(:polygon, (cells = 6, lon = (200.125, 201.125), lat = (20.125, 21.125))) == "Polygon area, 6 cells, 159.875–158.875°W, 20.125–21.125°N"
    @test series_insert(:polygon, (cells = 1, lon = (10.125, 10.125), lat = (-1.125, -1.125))) == "Polygon area, 1 cell, 10.125°E, 1.125°S"
    @test series_insert(:polygon, (cells = 40, lon = (170.125, 190.125), lat = (-1.125, 2.125))) == "Polygon area, 40 cells, 170.125°E–169.875°W, 1.125°S–2.125°N"
    @test series_insert(:none, nothing) == ""
    @test_throws ArgumentError series_insert(:nope, (lon = 1.0, lat = 1.0))
    # the insert is one short line, whatever the place
    for s in (series_insert(:native, (lon = 359.875, lat = -89.875)), series_insert(:polygon, (cells = 123456, lon = (100.125, 259.875), lat = (-89.875, 89.875))))
        @test !occursin('\n', s) && length(s) < 75
    end
    # label digits: the ticks keep two, the insert uses three
    @test lon_label(205.125; digits = 3) == "154.875°W" && lat_label(25.125; digits = 3) == "25.125°N" && lon_label(205) == "155°W" && lat_label(-40) == "40°S"
    @test lon_label(10.0; digits = 3) == "10°E" && lat_label(0.0; digits = 3) == "0°"
    # the centre of a 10° box outline (the adapter's `xy` is the requested point, not the centre)
    box = [(200.0, 20.0), (210.0, 20.0), (210.0, 30.0), (200.0, 30.0), (200.0, 20.0)]
    @test box_centre(box) == (lon = 205.0, lat = 25.0) && box_centre(Tuple{Float64,Float64}[]) === nothing
end

@testset "output folder guard" begin
    mktempdir() do root
        root = realpath(root)
        data = joinpath(root, "data"); zarr = joinpath(root, "zarr"); stats = joinpath(root, "stats")
        foreach(mkpath, (joinpath(data, "202601"), zarr, stats))
        prot = (data, zarr, stats)
        listing() = sort(String[relpath(joinpath(d, f), root) for (d, ds, fs) in walkdir(root) for f in vcat(ds, fs)])
        before = listing()
        ok(d) = validate_output_dir(d; protected = prot)

        @testset "refused" begin
            for d in (data, joinpath(data, "202601"), joinpath(data, "new", "deeper"), zarr, stats, root, dirname(root),
                      joinpath(data, "..", "data"), joinpath(root, "x", "..", "data", "sub"))
                r = ok(d)
                @test !r.ok && r.dir == "" && !isempty(r.message)
            end
            @test occursin("data folder", ok(data).message) && occursin("contains", ok(root).message)
            @test !ok("").ok && !ok("   ").ok && !ok(nothing).ok
        end

        @testset "symbolic links" begin
            link = joinpath(root, "link_to_data"); symlink(data, link)
            @test !ok(link).ok && !ok(joinpath(link, "202601")).ok && !ok(joinpath(link, "not", "yet")).ok
            up = joinpath(root, "link_to_root"); symlink(root, up)
            @test !ok(up).ok                                          # a link to a folder that contains the data
            rel = joinpath(root, "rel_link"); symlink("data", rel)    # relative target
            @test !ok(rel).ok && !ok(joinpath(rel, "x")).ok
            chain = joinpath(root, "chain"); symlink(link, chain)     # link to a link
            @test !ok(chain).ok
            back = joinpath(root, "out_ok"); mkpath(back); symlink(joinpath(root, "out_ok"), joinpath(root, "out_link"))
            @test ok(joinpath(root, "out_link")).ok && ok(joinpath(root, "out_link")).dir == back
            dang = joinpath(root, "dangling"); symlink(joinpath(root, "missing_target", "x"), dang)
            @test ok(dang).ok && ok(dang).dir == joinpath(root, "missing_target", "x")
            # a link whose target is inside a data folder, reached through `..` after the link
            @test !ok(joinpath(link, "..", "data")).ok
            # a protected folder given as a link
            @test !validate_output_dir(joinpath(data, "x"); protected = (link,)).ok
            loop = joinpath(root, "loop"); symlink(loop, loop)
            @test !ok(loop).ok                                         # reported, no exception
        end

        @testset "accepted" begin
            for d in (joinpath(root, "out"), joinpath(root, "out", "a", "b"), joinpath(root, "data2"), joinpath(root, "zarr_out"),
                      joinpath(root, "x", "..", "out"))
                r = ok(d)
                @test r.ok && r.message == "" && r.dir == normpath(d)
            end
            @test ok(joinpath(root, "data2")).ok              # a sibling with the same prefix is not inside
            cd(root) do
                r = validate_output_dir("rel_out"; protected = prot)
                @test r.ok && r.dir == joinpath(root, "rel_out")     # relative path resolved against the working directory
                @test !validate_output_dir("data"; protected = prot).ok
            end
            @test validate_output_dir(joinpath(root, "out"); protected = (nothing, "", joinpath(root, "nowhere"))).ok
            r = validate_output_dir("~/__oisst_m7_test_dir__"; protected = ())
            @test r.ok && startswith(r.dir, homedir()) && !ispath(r.dir)
        end

        @testset "a file in the way" begin
            f = joinpath(root, "afile"); write(f, "x")
            @test !ok(f).ok && !ok(joinpath(f, "sub")).ok && occursin("file", ok(joinpath(f, "sub")).message)
        end

        # validation alone created none of the folders it was asked about
        @test !any(ispath(joinpath(root, n)) for n in ("out", "data2", "zarr_out", "x", "rel_out", "missing_target"))
        @test !ispath(joinpath(data, "new")) && !ispath(joinpath(data, "202601", "..", "new"))

        @testset "nothing is created before validation succeeds" begin
            snap = listing()
            for d in (joinpath(data, "new"), joinpath(root, "link_to_data", "new"), "")
                r = prepare_output(d, "x.png"; protected = prot)
                @test !r.ok && r.file == "" && r.dir == ""
            end
            @test listing() == snap
            # a bad name leaves no folder behind either
            for n in ("", ".", "..", "a/b", "..\\x", "a\0b")
                r = prepare_output(joinpath(root, "newdir"), n; protected = prot)
                @test !r.ok
            end
            @test !ispath(joinpath(root, "newdir")) && listing() == snap
            # success creates exactly the folder, not the file
            r = prepare_output(joinpath(root, "newdir", "sub"), "a.png"; protected = prot)
            @test r.ok && isdir(r.dir) && r.file == joinpath(r.dir, "a.png") && !ispath(r.file)
            # existing target kinds
            write(joinpath(r.dir, "plain.png"), "x")
            @test prepare_output(r.dir, "plain.png"; protected = prot).ok       # a plain file may be replaced
            mkpath(joinpath(r.dir, "isdir.png")); @test !prepare_output(r.dir, "isdir.png"; protected = prot).ok
            symlink(joinpath(data, "202601"), joinpath(r.dir, "lnk.png")); @test !prepare_output(r.dir, "lnk.png"; protected = prot).ok
            hard = joinpath(r.dir, "hard.png"); hardsrc = joinpath(data, "src.nc"); write(hardsrc, "x")
            try; hardlink = joinpath(r.dir, "hard.png"); Base.Filesystem.hardlink(hardsrc, hardlink); @test !prepare_output(r.dir, "hard.png"; protected = prot).ok; catch; end
        end
    end

    @testset "default and environment variable" begin
        r = resolve_output_dir(; env = Dict{String,String}(), home = "/h")
        @test r == (joinpath("/h", "OISST_explorer_output"), "default")
        @test resolve_output_dir(; env = Dict(OUTPUT_ENV => ""), home = "/h")[2] == "default"
        @test resolve_output_dir(; env = Dict(OUTPUT_ENV => "  "), home = "/h")[2] == "default"
        @test resolve_output_dir(; env = Dict(OUTPUT_ENV => "/tmp/x"), home = "/h") == ("/tmp/x", "ENV OISST_EXPLORER_OUTPUT")
        @test OUTPUT_ENV == "OISST_EXPLORER_OUTPUT" && OUTPUT_DIRNAME == "OISST_explorer_output"
        @test tilde_path(homedir()) == "~" && tilde_path(joinpath(homedir(), "a")) == "~/a" && tilde_path("/zzz") == "/zzz"
    end
end
