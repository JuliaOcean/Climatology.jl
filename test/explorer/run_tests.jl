# One entry point for the OISST Explorer tests (app-local). No network, no downloads, nothing is written outside temporary folders.
#
#   julia --startup-file=no --project=<env> test/explorer/run_tests.jl [tier ...]
#
# Tiers (default: all). Each test file runs in its own Julia process with the same project as this runner, so a file never sees
# another file's definitions. A tier whose packages are not in that project is reported as SKIPPED, never as a pass.
#   core     explorer_core, frame, output guard, source resolution      needs: Test, Dates (stdlib); explorer_core also Climatology (JLD2)
#   adapter  OISST adapter with a fake Zarr module                       needs: Climatology, NCDatasets (the shared fixtures write a small NetCDF file)
#   ecco     ECCO adapter, synthetic grid and fake ECCO_procs functions  needs: Climatology  (the real-folder part needs ENV["ECCO_STDIAGS_PATH"], else skipped);
#            and the ECCO figure with the fake adapter, headless          needs: CairoMakie, Climatology
#   native   native Zarr reader on synthetic arrays                      needs: Climatology, Zarr  (the real-store part needs ENV["OISST_ZARR_OUT"], else skipped)
#            making a store (write_store, verify_store), synthetic files  needs: Climatology, Zarr, NCDatasets (writes only into temporary folders)
#   makie    Makie helpers on tiny figures (no data)                     needs: WGLMakie
#   cairo    the same helpers under CairoMakie, headless (docs preview)  needs: CairoMakie
#   app      the whole figure (build_explorer) with fake data, and define_explorer on small synthetic files, headless  needs: CairoMakie, Climatology, NCDatasets (a first build takes about 20 s)
# Exit status: 0 when nothing failed (skips are listed), 1 otherwise. Set EXPLORER_TESTS_STRICT=true to count a skip as a failure (CI).
#
# The check against the real data and store is a separate script, test/explorer/check_real_data.jl (not a tier: it needs OISST_PATH and OISST_ZARR_OUT, and is read only).
# Only synthetic tests live here: no data and no network. The one data-dependent testset (the real Zarr store) is skipped without ENV["OISST_ZARR_OUT"].

const HERE = @__DIR__

const TIERS = [
    (name = "core", needs = ["Climatology"], files = ["test_explorer_frame.jl", "test_oisst_source.jl"]),
    (name = "core", needs = ["Climatology"], files = ["test_explorer_core.jl", "test_oisst_native_plan.jl", "test_time_axes.jl"]),
    (name = "adapter", needs = ["Climatology", "NCDatasets"], files = ["test_oisst_adapter.jl"]),    # test_fixtures.jl writes a small NetCDF file
    (name = "ecco", needs = ["Climatology"], files = ["test_ecco_adapter.jl", "test_ecco_export.jl"]),                     # ECCO adapter, synthetic grid and fake loader; a real folder only with ENV["ECCO_STDIAGS_PATH"]
    (name = "native", needs = ["Climatology", "Zarr"], files = ["test_oisst_native_region.jl"]),
    (name = "native", needs = ["Climatology", "Zarr", "NCDatasets"], files = ["test_oisst_native_write.jl"]),   # write_store and verify_store on small NetCDF files
    (name = "makie", needs = ["WGLMakie"], files = ["test_explorer_makie.jl"]),
    (name = "cairo", needs = ["CairoMakie"], files = ["test_explorer_makie_cairo.jl"]),
    (name = "app", needs = ["CairoMakie", "Climatology", "NCDatasets"], files = ["test_explorer_app.jl", "test_define_explorer.jl"]),
    (name = "ecco", needs = ["CairoMakie", "Climatology"], files = ["test_ecco_app.jl"]),            # the ECCO figure (build_ecco_explorer) with the fake adapter, headless
]

have(pkg) = Base.find_package(pkg) !== nothing

function main(args)
    wanted = isempty(args) ? unique(t.name for t in TIERS) : args
    unknown = setdiff(wanted, unique(t.name for t in TIERS))
    isempty(unknown) || (println("unknown tier(s): ", join(unknown, ", "), "; known: ", join(unique(t.name for t in TIERS), ", ")); return 1)
    strict = lowercase(get(ENV, "EXPLORER_TESTS_STRICT", "false")) == "true"
    env = copy(ENV)       # passed on: the native test reads ENV["OISST_ZARR_OUT"] itself (read only) and skips without it
    # Pkg.test sets JULIA_LOAD_PATH to "@:<test folder>", which leaves out the standard library; a child process would not find Dates.
    lp = get(env, "JULIA_LOAD_PATH", nothing)
    lp === nothing || occursin("@stdlib", lp) || (env["JULIA_LOAD_PATH"] = lp * (Sys.iswindows() ? ";" : ":") * "@stdlib")
    results = NamedTuple[]
    for t in TIERS, f in t.files
        t.name in wanted || continue
        missing_pkgs = filter(!have, t.needs)
        if !isempty(missing_pkgs)
            push!(results, (tier = t.name, file = f, status = :skipped, why = "not in the project: " * join(missing_pkgs, ", ")))
            continue
        end
        println("\n=== ", t.name, ": ", f)
        cmd = setenv(`$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $(joinpath(HERE, f))`, env)
        ok = success(pipeline(ignorestatus(cmd); stdout = stdout, stderr = stderr))
        push!(results, (tier = t.name, file = f, status = ok ? :passed : :failed, why = ""))
    end
    println("\n==== OISST Explorer tests ====")
    for r in results
        println(rpad(string(r.status), 8), rpad(r.tier, 9), r.file, isempty(r.why) ? "" : "   (" * r.why * ")")
    end
    failed = count(r -> r.status === :failed, results); skipped = count(r -> r.status === :skipped, results)
    println(count(r -> r.status === :passed, results), " passed, ", failed, " failed, ", skipped, " skipped")
    return (failed > 0 || (strict && skipped > 0)) ? 1 : 0
end

exit(main(ARGS))
