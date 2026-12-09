# Where the OISST Explorer gets its data: decides the source, never writes to operational folders.
# No Makie, no Pluto, no Climatology import. The only side effect is the `fetch` callback, which the caller supplies and which
# is called only for the temporary demo folder.
#
# Precedence (first match wins):
#   1. config `data_path`                  -> :local  (read only)
#   2. ENV["OISST_PATH"]                   -> :local  (read only)
#   3. `short_demo = true` (the default)   -> :demo   (temporary folder, the only place the app may write)
#   4. nothing usable                      -> :none   (a message that says what to set)
# A configured folder that is missing or has no daily files gives :none. It never falls back to the demo.
# Native Zarr store: only in :local mode, from config `zarr_path` or ENV["OISST_ZARR_OUT"]. It is never searched in :demo mode,
# and there is no search of the working directory.
module OISSTSource

export resolve_source, is_inside, has_daily_files

const DEMO_DIRNAME = "OISST_explorer_demo"

"Temporary folder for the demo files (never inside the working directory)."
default_demo_dir() = joinpath(tempdir(), DEMO_DIRNAME)

# Symlink-free absolute path, also for a path that does not exist yet: resolve the nearest existing ancestor, then append the rest
# (tempdir() is under a symlink on macOS, so comparing a new folder with an existing one needs this).
function _real(p)
    p = normpath(abspath(p))
    rest = String[]
    while !ispath(p)
        parent = dirname(p)
        parent == p && break
        pushfirst!(rest, basename(p)); p = parent
    end
    return joinpath(realpath(p), rest...)
end

"`true` if `child` is `parent` or lies below it."
function is_inside(child, parent)
    c = splitpath(_real(child)); p = splitpath(_real(parent))
    return length(c) >= length(p) && c[1:length(p)] == p
end

"`true` if `dir` holds at least one `YYYYMM/oisst-avhrr-v02r01.YYYYMMDD[_preliminary].nc`."
function has_daily_files(dir)
    isdir(dir) || return false
    for d in readdir(dir)
        occursin(r"^\d{6}$", d) || continue
        sub = joinpath(dir, d)
        isdir(sub) || continue
        any(f -> occursin(r"^oisst-avhrr-v02r01\.\d{8}(_preliminary)?\.nc$", f), readdir(sub)) && return true
    end
    return false
end

_env(env, key) = (v = get(env, key, ""); isempty(v) ? nothing : String(v))

const NO_DATA_HELP = "Set ENV[\"OISST_PATH\"] to a folder of daily OISST files (it is only read), " *
    "or use the temporary demo with short_demo = true."

_none(chosen_by, message) = (mode = :none, chosen_by = chosen_by, input_path = nothing, daily_writable = false,
    zarr_dir = nothing, message = message)

# Native Zarr folder for :local mode: (dir or nothing, message).
function _zarr(zarr_path, env)
    z, by = zarr_path !== nothing ? (zarr_path, "config zarr_path") : (_env(env, "OISST_ZARR_OUT"), "ENV OISST_ZARR_OUT")
    z === nothing && return nothing, "No native Zarr folder configured (config zarr_path or ENV[\"OISST_ZARR_OUT\"]): native series disabled."
    isdir(z) || return nothing, "Native Zarr folder not found ($by): $z"
    return String(z), ""
end

"""
    resolve_source(; data_path, zarr_path, short_demo, env, demo_dir, fetch, has_data)

Returns `(; mode, chosen_by, input_path, daily_writable, zarr_dir, message)` with `mode` in `:local`, `:demo`, `:none`.
`fetch(demo_dir)` is called only in the demo branch, never for configured data. `has_data(dir)` tells whether a folder has daily files.
`daily_writable` is true only for the demo folder.
"""
function resolve_source(; data_path = nothing, zarr_path = nothing, short_demo::Bool = true, env = ENV,
        demo_dir = default_demo_dir(), fetch = nothing, has_data = has_daily_files)
    local_path, chosen = data_path !== nothing ? (String(data_path), "config data_path") :
        (_env(env, "OISST_PATH") !== nothing ? (_env(env, "OISST_PATH"), "ENV OISST_PATH") : (nothing, ""))

    if local_path !== nothing
        isdir(local_path) || return _none(chosen, "OISST folder not found ($chosen): $local_path. $NO_DATA_HELP")
        has_data(local_path) || return _none(chosen,
            "No oisst-avhrr-v02r01.YYYYMMDD.nc files under $local_path/YYYYMM/ ($chosen). $NO_DATA_HELP")
        zdir, zmsg = _zarr(zarr_path, env)
        return (mode = :local, chosen_by = chosen, input_path = local_path, daily_writable = false, zarr_dir = zdir, message = zmsg)
    end

    short_demo || return _none("nothing configured", "No OISST data configured. $NO_DATA_HELP")

    # demo: the only branch that may write, and only inside demo_dir. Refuse a demo folder that overlaps a data folder.
    for p in (zarr_path, _env(env, "OISST_ZARR_OUT"))
        p === nothing && continue
        (is_inside(demo_dir, p) || is_inside(p, demo_dir)) && return _none("short_demo",
            "The demo folder $demo_dir overlaps the Zarr folder $p. Nothing was written.")
    end
    fetch_error = ""
    if fetch !== nothing && !has_data(demo_dir)   # an earlier demo folder is reused as is
        try
            fetch(demo_dir)
        catch e
            fetch_error = " (" * first(sprint(showerror, e), 200) * ")"
        end
    end
    has_data(demo_dir) || return _none("short_demo",
        "The temporary demo data could not be obtained$fetch_error. Are you offline? $NO_DATA_HELP")
    return (mode = :demo, chosen_by = "short_demo", input_path = String(demo_dir), daily_writable = true, zarr_dir = nothing,
        message = "Temporary demo data (short_demo) in $demo_dir; native Zarr is not used in demo mode.")
end

end # module
