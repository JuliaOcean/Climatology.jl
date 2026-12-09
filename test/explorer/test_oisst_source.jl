# Synthetic test of oisst_source.jl: temp folders and a stubbed fetch, no network, no OISST data, no Climatology.
# Run: julia --startup-file=no test/explorer/test_oisst_source.jl
using Test
using Climatology.OISSTExplorer.OISSTSource   # the package module (moved to src/OISSTExplorer/)

mkfiles(dir) = (d = joinpath(dir, "202401"); mkpath(d); touch(joinpath(d, "oisst-avhrr-v02r01.20240101.nc")); dir)

@testset "oisst_source" begin
    mktempdir() do root
        data = mkfiles(joinpath(root, "data")); empty_dir = mkpath(joinpath(root, "empty")); zarr = mkpath(joinpath(root, "zarr"))
        demo = joinpath(root, "demo")
        calls = String[]
        stub = d -> (push!(calls, d); mkfiles(d))
        noenv = Dict{String,String}()

        @testset "configured data is read only and never fetched" begin
            s = resolve_source(; data_path = data, env = noenv, demo_dir = demo, fetch = stub)
            @test s.mode === :local && s.input_path == data && !s.daily_writable && s.chosen_by == "config data_path"
            @test isempty(calls) && !ispath(demo)
            s = resolve_source(; env = Dict("OISST_PATH" => data), demo_dir = demo, fetch = stub)
            @test s.mode === :local && s.chosen_by == "ENV OISST_PATH" && isempty(calls)
            s = resolve_source(; data_path = data, env = Dict("OISST_PATH" => empty_dir), demo_dir = demo, fetch = stub)
            @test s.input_path == data                                   # explicit config beats the environment
            s = resolve_source(; env = Dict("OISST_PATH" => data), short_demo = false, demo_dir = demo, fetch = stub)
            @test s.mode === :local                                      # OISST_PATH beats the demo setting
            @test isempty(calls)
        end

        @testset "bad configured folder gives :none, not the demo" begin
            for p in (joinpath(root, "missing"), empty_dir)
                s = resolve_source(; data_path = p, env = noenv, demo_dir = demo, fetch = stub)
                @test s.mode === :none && occursin("OISST_PATH", s.message)
            end
            @test isempty(calls) && !ispath(demo)
        end

        @testset "demo fallback" begin
            s = resolve_source(; env = noenv, demo_dir = demo, fetch = stub)
            @test s.mode === :demo && s.daily_writable && s.input_path == demo && s.zarr_dir === nothing
            @test calls == [demo]
            resolve_source(; env = noenv, demo_dir = demo, fetch = stub)  # existing demo files are reused
            @test calls == [demo]
            @test resolve_source(; env = noenv, short_demo = false, demo_dir = joinpath(root, "x"), fetch = stub).mode === :none
            @test !ispath(joinpath(root, "x"))
        end

        @testset "failed fetch (offline)" begin
            bad = d -> error("no network")
            s = resolve_source(; env = noenv, demo_dir = joinpath(root, "demo2"), fetch = bad)
            @test s.mode === :none && occursin("no network", s.message)
            @test resolve_source(; env = noenv, demo_dir = joinpath(root, "demo3")).mode === :none   # no fetch given
        end

        @testset "Zarr: local mode only, no search" begin
            s = resolve_source(; data_path = data, zarr_path = zarr, env = noenv)
            @test s.zarr_dir == zarr && isempty(s.message)
            s = resolve_source(; data_path = data, env = Dict("OISST_ZARR_OUT" => zarr))
            @test s.zarr_dir == zarr
            s = resolve_source(; data_path = data, zarr_path = joinpath(root, "nozarr"), env = noenv)
            @test s.zarr_dir === nothing && !isempty(s.message)
            s = resolve_source(; data_path = data, env = noenv)
            @test s.zarr_dir === nothing && !isempty(s.message)
            s = resolve_source(; zarr_path = zarr, env = noenv, demo_dir = joinpath(root, "demo4"), fetch = stub)
            @test s.mode === :demo && s.zarr_dir === nothing            # never used in demo mode
        end

        @testset "demo folder may not overlap the Zarr folder" begin
            n = length(calls)
            s = resolve_source(; zarr_path = zarr, env = noenv, demo_dir = joinpath(zarr, "demo"), fetch = stub)
            @test s.mode === :none && occursin("overlaps", s.message) && length(calls) == n
            @test !ispath(joinpath(zarr, "demo"))
            s = resolve_source(; env = Dict("OISST_ZARR_OUT" => root), demo_dir = joinpath(root, "demo5"), fetch = stub)
            @test s.mode === :none && length(calls) == n
        end

        @testset "default demo folder is temporary" begin
            @test is_inside(OISSTSource.default_demo_dir(), tempdir())
            @test basename(OISSTSource.default_demo_dir()) == OISSTSource.DEMO_DIRNAME
        end
    end
end

# The entry point of the figure is a stub in the package; its method comes from the extension, which needs Makie. This file never loads Makie,
# so here the call has no method and the error says what to load (the extension itself is exercised by test_explorer_app.jl).
@testset "build_explorer without Makie: no method, and the error says what to load" begin
    import Climatology; import Climatology.OISSTExplorer
    @test Base.get_extension(Climatology, :ClimatologyOISSTExplorerExt) === nothing
    @test isempty(methods(OISSTExplorer.build_explorer))
    err = try OISSTExplorer.build_explorer(; days = 1); nothing catch e; e end
    @test err isa MethodError
    msg = sprint(showerror, err)
    @test occursin("needs Makie", msg) && occursin("WGLMakie", msg) && occursin("CairoMakie", msg)
end

# Same for the native store: only `open_store` needs Zarr (ClimatologyZarrExt); the rest of OISSTNative works without it.
@testset "open_store without Zarr: no method, and the error says what to load" begin
    import Climatology; import Climatology.OISSTExplorer.OISSTNative
    @test Base.get_extension(Climatology, :ClimatologyZarrExt) === nothing
    @test isempty(methods(OISSTNative.open_store))
    err = try OISSTNative.open_store("/nonexistent"); nothing catch e; e end
    @test err isa MethodError
    @test occursin("needs Zarr", sprint(showerror, err)) && occursin("using Zarr", sprint(showerror, err))
    c = OISSTNative.cell_at(200.0, 20.0)                      # the Zarr-free part works: a cell and a bounding box need no store
    @test (c.i, c.j) == (801, 441) && c.lon == 200.125 && c.lat == 20.125 && OISSTNative.region_bbox(trues(1440, 720)) == (1:1440, 1:720)
end
