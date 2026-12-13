# Unit tests of src/ECCOExplorer/ecco_export.jl (S4 M4b): the output folder, the file names and the content of the data snapshot, as plain functions of plain data
# (no Makie, no figure, no data, nothing is written except a snapshot to a temporary folder to read it back):
#   julia --startup-file=no --project=<env with Climatology> test/explorer/test_ecco_export.jl
using Test, Dates
import Climatology
import Climatology.JLD2
using Climatology.ECCOExplorer.ECCOExport
const TA = Climatology.TimeAxes
const EC = Climatology.OISSTExplorer.ExplorerCore

names12 = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
cell = (lon = -30.25, lat = 40.25)

@testset "ECCOExport" begin

    @testset "the output folder: the variable, else the home folder; nothing is created" begin
        home = mktempdir()
        @test resolve_output_dir(; env = Dict{String,String}(), home = home) == (joinpath(home, "ECCO_explorer_output"), "default")
        @test resolve_output_dir(; env = Dict("ECCO_EXPLORER_OUTPUT" => "/tmp/somewhere"), home = home) == ("/tmp/somewhere", "ENV ECCO_EXPLORER_OUTPUT")
        @test resolve_output_dir(; env = Dict("ECCO_EXPLORER_OUTPUT" => "  "), home = home)[2] == "default"              # an empty value is not a request
        @test resolve_output_dir(; env = Dict("OISST_EXPLORER_OUTPUT" => "/tmp/oisst"), home = home)[2] == "default"     # the OISST variable is not read
        @test readdir(home) == String[]                                                                                    # nothing was created
        @test OUTPUT_ENV == "ECCO_EXPLORER_OUTPUT" && OUTPUT_DIRNAME == "ECCO_explorer_output"
    end

    @testset "a place in a file name" begin
        @test place_tag(-30.25, 40) == "30.25W_40N"
        @test place_tag(150.0, -20.125) == "150E_20.12S" || place_tag(150.0, -20.125) == "150E_20.13S"     # two decimals at most
        @test place_tag(205, 10) == "155W_10N"                                                               # wrapped to -180 ... 180
        @test place_tag(0, 0) == "0E_0N"
    end

    @testset "file names: all start ecco_, the clean dashboard never has the name of the other, empty parts are left out" begin
        kw = (solution = "ECCO4R4", product = "THETA_k01", statistic = "mean")
        @test map_name(; kw...) == "ecco_map_ECCO4R4_THETA_k01_mean.png"
        @test map_name(; kw..., statistic = "mon", month = 7, slot_names = names12) == "ecco_map_ECCO4R4_THETA_k01_mon_Jul.png"
        @test map_name(; kw..., month = 7, slot_names = names12) == map_name(; kw...)                          # only "mon" is one slot
        @test map_name(; kw..., statistic = "mon", month = 7) == "ecco_map_ECCO4R4_THETA_k01_mon_7.png"       # no slot names: the number
        @test map_name(; kw..., statistic = "mon", month = 30, slot_names = names12) == "ecco_map_ECCO4R4_THETA_k01_mon_30.png"
        @test seasonal_name(; solution = "ECCO4R4", product = "THETA_k01", cell = cell) == "ecco_seasonal_ECCO4R4_THETA_k01_30.25W_40.25N.png"
        d = dashboard_name(; kw...); dc = dashboard_name(; kw..., clean = true)
        @test d == "ecco_dashboard_ECCO4R4_THETA_k01_mean.png" && dc == "ecco_dashboard_clean_ECCO4R4_THETA_k01_mean.png" && d != dc
        @test data_name(; kw...) == "ecco_data_ECCO4R4_THETA_k01_mean.jld2"
        @test data_name(; kw..., cell = cell) == "ecco_data_ECCO4R4_THETA_k01_mean_30.25W_40.25N.jld2"
        @test data_name(; kw..., statistic = "mon", month = 3, slot_names = names12, cell = cell) == "ecco_data_ECCO4R4_THETA_k01_mon_Mar_30.25W_40.25N.jld2"
        # no part can add a folder or a strange character
        for n in (map_name(; solution = "../x/y", product = "a b/c", statistic = "mean"), data_name(; solution = "a\\b", product = "p:q", statistic = "mean"))
            @test !occursin('/', n) && !occursin('\\', n) && !occursin(' ', n) && startswith(n, "ecco_")
        end
    end

    ax = TA.CyclicAxis(:month; reference = (Date(1992, 1, 1), Date(2017, 12, 31)))
    meta(; kw...) = snapshot_meta(; solution = "ECCO4R4", folder = "/Users/someone/secret/ECCO4R4-stdiags/", axis = ax, provenance = :assumed, axis_source = "declared", records = 312, version = "0.7.3", kw...)

    @testset "snapshot_meta: the folder NAME only, no path of the machine" begin
        m = meta()
        @test m.folder == "ECCO4R4-stdiags" && m.dataset == "ecco_standard_analysis" && m.dataset == DATASET
        @test m.reference_years == [1992, 2017] && m.axis_slots == 12 && m.axis_kind == "month" && m.axis_provenance == "assumed" && m.records == 312
        @test !any(v -> v isa AbstractString && occursin("/Users", v), values(m))
        @test meta(; folder = "ECCO4R4-stdiags").folder == "ECCO4R4-stdiags" && meta(; folder = "/a/b/c").folder == "c"
        @test snapshot_meta(; solution = "x", folder = "f", axis = TA.CyclicAxis(:month), provenance = :declared, axis_source = "s").reference_years === nothing
        @test snapshot_meta(; solution = "x", folder = "f", axis = TA.CyclicAxis(:day), provenance = :declared, axis_source = "s").axis_slots == 366
        @test snapshot_meta(; solution = "x", folder = "f", axis = ax, provenance = :declared, axis_source = "s").package_version === nothing
    end

    mapd = (field = fill(100.0, 6, 4), lon = collect(-150.0:60.0:150.0), lat = [-45.0, -15.0, 15.0, 45.0], colorrange = (-2.0, 30.0), product = "THETA_k01", units = "degree C")
    pt(n = 12) = (cell = (f = 1, i = 3, j = 4, lon = -30.0, lat = 45.0), values = [10.0 + k for k in 1:n], mean = 16.5, std = 2.5, std_note = "STDNOTE", provenance = "assumed",
                  product = "THETA_k01", units = "degree C")

    @testset "build_ecco_snapshot: map, selection, display from ExplorerCore, and the cycle added here" begin
        s = build_ecco_snapshot(; meta = meta(), map = mapd, point = pt(), request = (lon = -30.0, lat = 40.0), axis = ax, slot_names = names12, display = (centre = -160.0, statistic = "mean"))
        @test s["meta"]["contents"] == ["cycle", "display", "map", "selection"] && s["meta"]["schema_version"] == EC.SNAPSHOT_SCHEMA && s["meta"]["dataset"] == "ecco_standard_analysis"
        @test !haskey(s, "series")
        c = s["cycle"]
        @test c["slot"] == collect(1:12) && c["values"] == [10.0 + k for k in 1:12] && c["mean"] == 16.5 && c["std"] == 2.5 && c["std_note"] == "STDNOTE"
        @test c["slot_names"] == names12 && c["axis_kind"] == "month" && c["provenance"] == "assumed" && c["product"] == "THETA_k01" && c["units"] == "degree C"
        @test c["cell_centre"] == [-30.0, 45.0] && c["reference_years"] == [1992, 2017]
        @test s["selection"]["requested"] == [-30.0, 40.0] && s["selection"]["cell_centre"] == [-30.0, 45.0]
        @test size(s["map"]["field"]) == (6, 4) && s["map"]["colorrange"] == [-2.0, 30.0] || s["map"]["colorrange"] == (-2.0, 30.0)
        # no reference period: no key
        s2 = build_ecco_snapshot(; meta = meta(), map = mapd, point = pt(), request = (lon = 1, lat = 2), axis = TA.CyclicAxis(:month))
        @test !haskey(s2["cycle"], "reference_years") && !haskey(s2["cycle"], "slot_names")
        # the slot count comes from the axis: 366 values for a :day axis
        sd = build_ecco_snapshot(; meta = meta(), map = mapd, point = pt(366), request = (lon = 1, lat = 2), axis = TA.CyclicAxis(:day))
        @test length(sd["cycle"]["values"]) == 366 && sd["cycle"]["slot"] == collect(1:366) && sd["cycle"]["axis_kind"] == "day"
        # land: no cycle, the request only
        land = (cell = nothing, values = nothing, mean = nothing, std = nothing, std_note = "STDNOTE", provenance = "assumed", product = "THETA_k01", units = "degree C")
        sl = build_ecco_snapshot(; meta = meta(), map = mapd, point = land, request = (lon = -90.0, lat = 15.0), axis = ax)
        @test !haskey(sl, "cycle") && sl["meta"]["contents"] == ["map", "selection"] && sl["selection"] == Dict{String,Any}("requested" => [-90.0, 15.0])
        # no point at all, no request: the map alone
        sn = build_ecco_snapshot(; meta = meta(), map = mapd, axis = ax)
        @test sn["meta"]["contents"] == ["map"] && !haskey(sn, "selection") && !haskey(sn, "cycle")
    end

    @testset "build_ecco_snapshot: refusals" begin
        args = (meta = meta(), map = mapd, request = (lon = 1, lat = 2), axis = ax)
        @test_throws ArgumentError build_ecco_snapshot(; args..., point = pt(11))                              # values do not match the 12 slots
        @test_throws ArgumentError build_ecco_snapshot(; args..., point = merge(pt(), (values = [1.0:11.0; NaN],)))
        @test_throws ArgumentError build_ecco_snapshot(; args..., point = merge(pt(), (mean = NaN,)))
        @test_throws ArgumentError build_ecco_snapshot(; args..., point = merge(pt(), (std = Inf,)))
        @test_throws ArgumentError build_ecco_snapshot(; args..., point = pt(), slot_names = names12[1:5])
        @test_throws ArgumentError build_ecco_snapshot(; args..., point = pt(), map = nothing)                 # ExplorerCore: nothing to export
        @test_throws ArgumentError build_ecco_snapshot(; args..., point = pt(), map = merge(mapd, (colorrange = (NaN, 1.0),)))
        @test_throws ArgumentError build_ecco_snapshot(; args..., point = pt(), map = merge(mapd, (lon = [1.0, 2.0],)))       # grid does not match the field
        @test_throws ArgumentError build_ecco_snapshot(; args..., point = pt(), display = (f = x -> x,))       # not plain data
    end

    @testset "a snapshot written with write_snapshot reads back the same, with no absolute data path" begin
        s = build_ecco_snapshot(; meta = meta(), map = mapd, point = pt(), request = (lon = -30.0, lat = 40.0), axis = ax, slot_names = names12, display = (centre = -160.0,))
        d = mktempdir(); f = joinpath(d, "ecco_data_test.jld2")
        EC.write_snapshot(f, s, JLD2)
        r = JLD2.load(f)
        @test sort(collect(keys(r))) == ["cycle", "display", "map", "meta", "selection"]
        @test r["cycle"]["values"] == s["cycle"]["values"] && r["cycle"]["mean"] == 16.5 && r["meta"]["contents"] == ["cycle", "display", "map", "selection"]
        @test r["meta"]["folder"] == "ECCO4R4-stdiags" && r["map"]["field"] == mapd.field
        @test !occursin("/Users/someone", repr(r))
        @test readdir(d) == ["ecco_data_test.jld2"]                                                           # no temporary file left
    end
end
