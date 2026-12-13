# Unit tests of src/ECCOExplorer/ecco_adapter.jl with a synthetic grid and fake ECCO_procs functions (no data, no downloads, no Makie):
#   julia --startup-file=no --project=<env with Climatology> test/explorer/test_ecco_adapter.jl
# The grid is 6 x 4 with signed longitudes, two land cells, three products and a fake loader. A second testset reads a real standard-analysis folder
# (read only) and is skipped unless ENV["ECCO_STDIAGS_PATH"] names it.
using Test, Dates
using Climatology.ECCOExplorer.ECCOAdapter
import Climatology
const TA = Climatology.TimeAxes
const EP = Climatology.ECCO_procs

include(joinpath(@__DIR__, "test_ecco_fixtures.jl"))   # the fakes (grid, products, fake ECCO_procs functions) are shared with test_ecco_app.jl

@testset "ECCOAdapter" begin
    dir = mktempdir()

    @testset "a folder that does not exist is an error, offline, nothing is loaded or downloaded" begin
        gone = joinpath(dir, "no_such_folder")
        called = Ref(0)
        lp(; kw...) = (called[] += 1; fake_P())
        e = try ECCOAdapterData(gone; load_parameters = lp); nothing catch err err end
        @test e isa ErrorException && occursin("not found", e.msg) && occursin("no_such_folder", e.msg) && occursin("downloads nothing", e.msg)
        @test called[] == 0                                   # the loader was never reached
        @test !ispath(gone)                                   # and nothing was created
        @test_throws ErrorException ECCOAdapterData(gone; P = fake_P())   # a given P does not excuse a missing folder
        # a file is not a folder
        f = joinpath(dir, "afile"); write(f, "x")
        @test_throws ErrorException ECCOAdapterData(f; P = fake_P())
    end

    @testset "record_count: the length of one small series, nothing when there is none, and no write" begin
        @test record_count(ECCOAdapterData(dir; solution = "x", P = fake_P(), record_reader = _ -> 531)) == 531
        @test record_count(ECCOAdapterData(dir; solution = "x", P = fake_P(), record_reader = _ -> nothing)) === nothing
        @test_throws ErrorException record_count(ECCOAdapterData(dir; solution = "x", P = fake_P(), record_reader = _ -> "many"))
        seen = Ref("")
        record_count(ECCOAdapterData(dir; solution = "x", P = fake_P(), record_reader = f -> (seen[] = f; 12)))
        @test seen[] == abspath(dir)                                  # the reader is given the folder of the adapter
        # the default reader: no THETA_glo3d file gives nothing (and no error, nothing created); a file gives its length
        @test record_count(ECCOAdapterData(dir; solution = "x", P = fake_P())) === nothing && !ispath(joinpath(dir, RECORD_PRODUCT))
        mkpath(joinpath(dir, RECORD_PRODUCT))
        Climatology.JLD2.save_object(joinpath(dir, RECORD_PRODUCT, "glo3d.jld2"), collect(1.0:531.0))
        @test record_count(ECCOAdapterData(dir; solution = "x", P = fake_P())) == 531
    end

    @testset "the adapter source never calls anything that downloads" begin
        src = read(joinpath(pkgdir(Climatology), "src", "ECCOExplorer", "ecco_adapter.jl"), String)
        code = join(filter(l -> !startswith(strip(l), "#"), split(src, '\n')), '\n')       # comment lines may name the forbidden calls
        code = replace(code, r"\"\"\".*?\"\"\""s => "")                                    # so may docstrings
        for bad in ("ECCOdiags_add", "diagnostic_path", "resolve_request", "Downloads", "download(", "file_download", "datadep", "DataDeps", "withenv")
            @test !occursin(bad, code)
        end
        @test !occursin(r"parameters\(\s*\)", code) && !occursin("path = nothing", code) && !occursin("path=nothing", code)
        @test occursin("load_parameters(; path = dir)", code)                              # the only parameters call passes the folder
    end

    @testset "a given folder: the loader gets the folder" begin
        got = Ref{Any}(nothing)
        lp(; path) = (got[] = path; fake_P())
        a = ECCOAdapterData(dir; solution = "custom", load_parameters = lp)
        @test got[] == abspath(dir) && a.folder == abspath(dir)
        @test_throws ErrorException ECCOAdapterData(dir; solution = "custom", load_parameters = (; path) -> (λ = (lon = LON, lat = LAT),))   # a parameters object without the product fields
    end

    @testset "the time axis: declared, cyclic, monthly, assumed" begin
        a = mk(dir)
        ax = time_axis(a)
        @test ax isa TA.CyclicAxis && ax.kind === :month && length(ax) == 12 && ax.labels === nothing        # the files carry no label
        @test axis_provenance(a) === :assumed && occursin("no time label", axis_source(a)) && occursin("record 1 is taken to be January", axis_source(a))
        @test ax.reference == (Date(1992, 1, 1), Date(2017, 12, 31))                                           # ECCO4R4: years_min_max
        @test TA.unit_words(ax) == TA.unit_words(Month(1))                                                     # T0
        @test TA.slot_of(ax, Date(0, 3, 16)) == 3 && TA.slot_of(ax, Date(2005, 11, 30)) == 11                  # slots are calendar months, any stamp year
        # reference years follow the solution; a custom folder gets none (nothing is invented)
        @test time_axis(ECCOAdapterData(dir; solution = "OCCA2HR1", P = fake_P())).reference == (Date(1980, 1, 1), Date(2024, 12, 31))
        @test time_axis(ECCOAdapterData(dir; solution = "ECCO4R2", P = fake_P())).reference == (Date(1992, 1, 1), Date(2011, 12, 31))
        @test time_axis(ECCOAdapterData(dir; solution = "my_run", P = fake_P())).reference === nothing
        @test reference_years("ECCOv4r3") == (1992, 2015) && reference_years("custom") === nothing
        @test solution_of("/x/y/ECCO4R4-stdiags") == "ECCO4R4" && solution_of("/x/y/ECCO4R4-stdiags/") == "ECCO4R4" && solution_of("/x/mydir") == "mydir"
        # a caller may declare another axis; the adapter keeps it as given and takes its slot count from it
        a2 = ECCOAdapterData(dir; solution = "x", P = fake_P(), axis = TA.CyclicAxis(:day), map_data = fake_map_data, point_series = fake_series(366), nearest = fake_nearest)
        @test length(time_axis(a2)) == 366
    end

    @testset "slot names come from the axis, not from a hard-coded 12" begin
        @test slot_labels(TA.CyclicAxis(:month)) == ["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"]
        @test slot_labels(TA.CyclicAxis(:month); short = false)[[1, 7, 12]] == ["Jan", "Jul", "Dec"]
        @test length(slot_labels(TA.CyclicAxis(:month))) == length(TA.CyclicAxis(:month))
        @test_throws ArgumentError slot_labels(TA.CyclicAxis(:day))
    end

    @testset "longitude convention" begin
        @test lon_convention(mk(dir)) === :signed
        @test lon_convention(ECCOAdapterData(dir; solution = "x", P = fake_P(lon = mod.(LON, 360.0)), map_data = fake_map_data, nearest = fake_nearest)) === :unsigned
    end

    @testset "products" begin
        pr = products(mk(dir))
        @test length(pr) == 3 && [p.name for p in pr] == ["THETA_k01", "SSH", "BSF"]
        @test pr[1].units == "degree C" && pr[2].units == "m" && pr[3].units == "m3/s"
        @test pr[1].colorrange_mean == (-2.0, 30.0) && pr[1].colorrange_std == (0.0, 4.0) && pr[3].colorrange_mean == (-8.0e7, 1.8e8)
        @test all(p.index == i for (i, p) in enumerate(pr))
    end

    @testset "default_product" begin
        @test default_product(mk(dir)) == 1 && DEFAULT_PRODUCT == "THETA_k01"
        @test default_product(ECCOAdapterData(dir; solution = "x", P = fake_P(order = [3, 2, 1]), map_data = fake_map_data, nearest = fake_nearest)) == 3
    end

    @testset "map_field: statistics, month, colour range, product lookup" begin
        a = mk(dir); CALLS[] = NamedTuple[]
        m = map_field(a, "THETA_k01")
        @test m.statistic == "mean" && m.month === nothing && all(==(100.0), filter(!isnan, m.field)) && m.colorrange == (-2.0, 30.0)
        @test size(m.field) == (6, 4) && m.lon == LON[:, 1] && m.lat == LAT[1, :] && count(isnan, m.field) == 2
        @test m.title == "Potential Temperature (degree C) at level 01" && m.units == "degree C" && m.product == "THETA_k01"
        s = map_field(a, "THETA_k01", "std")
        @test all(==(200.0), filter(!isnan, s.field)) && s.colorrange == (0.0, 4.0)                  # the std range, not the mean range
        mo = map_field(a, "SSH", "mon"; month = 7)
        @test all(==(307.0), filter(!isnan, mo.field)) && mo.month == 7 && mo.colorrange == (-1.5, 1.5) && mo.units == "m"
        @test map_field(a, 2, "mean").product == "SSH" && map_field(a, "Free Surface Height (m)").product == "SSH"        # index and long name
        # what reached ECCO_map_data: the folder, the long name, the statistic, the month (1 unless "mon")
        @test CALLS[][1] == (name = "Potential Temperature (degree C) at level 01", statistic = "mean", time = 1, path = abspath(dir))
        @test CALLS[][3].statistic == "mon" && CALLS[][3].time == 7
        @test map_field(a, "SSH", "mean"; month = 9).month === nothing && CALLS[][end].time == 1                            # month is ignored for mean
        # refusals
        @test_throws ArgumentError map_field(a, "NOPE")
        @test_throws ArgumentError map_field(a, 4)
        @test_throws ArgumentError map_field(a, "SSH", "median")
        @test_throws ArgumentError map_field(a, "SSH", "mon"; month = 0)
        @test_throws ArgumentError map_field(a, "SSH", "mon"; month = 13)
    end

    @testset "point: the seasonal cycle at the nearest wet cell, land, wrapping" begin
        a = mk(dir)
        p = point(a, "THETA_k01", -30.0, 45.0)                       # nearest grid point: lon -30 (i = 3), lat 45 (j = 4)
        @test p.cell.i == 3 && p.cell.f == 1 && p.cell.lon == -30.0 && p.cell.lat == 45.0
        @test length(p.values) == length(time_axis(a)) == 12 && p.values == [10.0 + k + 3 for k in 1:12] && p.slots == 1:12
        @test p.mean == 10.0 + 6.5 + 3 && p.mean ≈ sum(p.values) / 12                       # the stored mean is the average of the 12
        @test p.std == 2.5 && occursin("full-length series", p.std_note) && occursin("not of the 12 monthly values", p.std_note) && p.std_note == ECCO_STD_NOTE
        @test p.axis === time_axis(a) && p.provenance === :assumed && p.units == "degree C" && p.requested == (lon = -30.0, lat = 45.0)
        @test point(a, "THETA_k01", 330.0, 45.0).cell == p.cell                                # longitude wrapping
        # land: no error, nothing returned for the cell and the series
        l = point(a, "THETA_k01", -90.0, 15.0)                                                  # grid point (2, 3) is land
        @test l.cell === nothing && l.values === nothing && l.mean === nothing && l.std === nothing && l.std_note == ECCO_STD_NOTE
        @test l.axis === time_axis(a) && l.slots == 1:12
        # the declared axis must match the file: no silent reshaping, no assumption that there are 12 records
        short = mk(dir; n = 11)
        e = try point(short, "THETA_k01", -30.0, 45.0); nothing catch err err end
        @test e isa ErrorException && occursin("11 records", e.msg) && occursin("12 slots", e.msg)
        long = ECCOAdapterData(dir; solution = "x", P = fake_P(), axis = TA.CyclicAxis(:day), map_data = fake_map_data, point_series = fake_series(366), nearest = fake_nearest)
        pl = point(long, "THETA_k01", -30.0, 45.0)
        @test length(pl.values) == 366 && pl.slots == 1:366 && length(point(long, "THETA_k01", -90.0, 15.0).slots) == 366   # a 366-slot axis with 366 records works: 12 is not assumed, also over land
        @test_throws ArgumentError point(a, "NOPE", 0.0, 0.0)
    end
end

# ---- the real folder (read only), skipped without ENV["ECCO_STDIAGS_PATH"] ----
real = get(ENV, "ECCO_STDIAGS_PATH", "")
if isempty(real)
    @info "ECCO_STDIAGS_PATH is not set: the real-folder testset of test_ecco_adapter.jl is skipped"
else
    @testset "ECCOAdapter on a real standard-analysis folder (read only)" begin
        a = ECCOAdapterData(real)
        @test lon_convention(a) === :signed && size(a.P.λ.lon) == (720, 360)
        @test length(products(a)) == 16 && all(p.colorrange_mean[1] < p.colorrange_mean[2] for p in products(a))
        m = map_field(a, "THETA_k01")
        @test size(m.field) == (720, 360) && any(isnan, m.field) && any(!isnan, m.field) && m.colorrange == (-2.0, 30.0)
        p = point(a, "THETA_k01", -30.0, 40.0)
        @test p.cell !== nothing
        @test length(p.values) == 12
        # The stored mean is the mean over ALL records of the solution, so it equals the plain average of the 12 months only when the record is whole years
        # (ECCO4R4: 312). OCCA2HR1 has 531 records (44 years and 3 months), so January to March count 45 times and April to December 44 times; the
        # weighted average then matches the stored mean to rounding (shown on three points of OCCA2HR1, 2026-12-13). That also shows record 1 is January.
        nrec = length(Climatology.load(Climatology.ECCOdiag(path = real, name = "THETA_glo3d")))     # the monthly series of the same solution (read only)
        @test nrec >= 12
        w = [div(nrec, 12) + (m <= rem(nrec, 12) ? 1 : 0) for m in 1:12]
        @test isapprox(sum(p.values .* w) / sum(w), p.mean)
        @test p.std > 0
        @test point(a, "THETA_k01", 10.0, 25.0).cell === nothing                                # Sahara
        @test time_axis(a).labels === nothing && axis_provenance(a) === :assumed
    end
end
