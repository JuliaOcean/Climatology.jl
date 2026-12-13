# Exports of the ECCO explorer (S4 M4b), as plain functions of plain data (no Makie, no Observables, no file is written here): the output folder, the file names, and the
# content of the data snapshot. The figure (ext/ECCOExplorer/ecco_app.jl) calls them and does the writing through the shared guards of `ExplorerCore`
# (`validate_output_dir`, `prepare_output`, `write_snapshot`), which are not changed.
#   * output folder: `ECCO_EXPLORER_OUTPUT` if set, else `~/ECCO_explorer_output` (decision E2). It is only a request: nothing is created until an export is made, and the
#     folder is refused if it is, lies inside, or contains the diagnostics folder.
#   * file names all start `ecco_` (E7) and are built with `ExplorerCore.export_slug`, so no part can add a folder or a strange character.
#   * the snapshot: `ExplorerCore.build_snapshot` takes the map, the selection and the display (E1: no edit of ExplorerCore); the seasonal cycle is added here as a `cycle`
#     section, with its own length checks, and `"cycle"` is added to `meta["contents"]`. The snapshot names the data folder by its name only (E3), never by its path.
#     Nothing in the package reads a snapshot back (docs/src/OISST_explorer.md says so), so the ECCO file keeps `schema_version = 2` and says what it is in `meta.dataset`
#     (E4): `"ecco_standard_analysis"`, with a `map` and a `cycle` and no `series`.
module ECCOExport

using Dates
import ...Climatology.TimeAxes: CyclicAxis
import ...Climatology.OISSTExplorer: ExplorerCore

export OUTPUT_ENV, OUTPUT_DIRNAME, DATASET, resolve_output_dir, place_tag, map_name, seasonal_name, dashboard_name, data_name, snapshot_meta, build_ecco_snapshot

const OUTPUT_ENV = "ECCO_EXPLORER_OUTPUT"
const OUTPUT_DIRNAME = "ECCO_explorer_output"
"The value of `meta.dataset` of an ECCO snapshot."
const DATASET = "ecco_standard_analysis"

"""
    resolve_output_dir(; env = ENV, home = homedir()) -> (dir, chosen_by)

The requested output folder: `ENV["ECCO_EXPLORER_OUTPUT"]` when set and not empty, otherwise `~/ECCO_explorer_output`. It is not validated here (see
`ExplorerCore.validate_output_dir`), nothing is created, and an invalid value is never replaced by the default.
"""
function resolve_output_dir(; env = ENV, home = homedir())
    v = get(env, OUTPUT_ENV, "")
    isempty(strip(String(v))) || return (String(v), "ENV $(OUTPUT_ENV)")
    return (joinpath(home, OUTPUT_DIRNAME), "default")
end

_g(x) = (r = round(Float64(x); digits = 2); r == round(r) ? string(Int(round(r))) : string(r))

"`place_tag(-30.25, 40)` is `\"30.25W_40N\"`: a place in a file name (longitude wrapped to -180 ... 180, two decimals at most)."
function place_tag(lon, lat)
    w = ExplorerCore.wrap180(lon)
    return string(_g(abs(w)), w < 0 ? "W" : "E", "_", _g(abs(lat)), lat < 0 ? "S" : "N")
end

# the name of the slot for the files: only the statistic "mon" is one slot
slot_tag(statistic, month, slot_names) = statistic == "mon" && month !== nothing ? (1 <= month <= length(slot_names) ? string(slot_names[month]) : string(month)) : ""

"`ecco_map_<solution>_<product>_<statistic>[_<slot>].png`"
map_name(; solution, product, statistic, month = nothing, slot_names = String[]) =
    ExplorerCore.export_slug("ecco_map", solution, product, statistic, slot_tag(statistic, month, slot_names)) * ".png"

"`ecco_seasonal_<solution>_<product>_<lon>_<lat>.png`, the place being the ocean cell the curve is for (`cell.lon`, `cell.lat`)."
seasonal_name(; solution, product, cell) = ExplorerCore.export_slug("ecco_seasonal", solution, product, place_tag(cell.lon, cell.lat)) * ".png"

"`ecco_dashboard[_clean]_<solution>_<product>_<statistic>[_<slot>].png`: the clean one (controls hidden) never has the name of the other."
dashboard_name(; solution, product, statistic, month = nothing, slot_names = String[], clean = false) =
    ExplorerCore.export_slug("ecco_dashboard", clean ? "clean" : "", solution, product, statistic, slot_tag(statistic, month, slot_names)) * ".png"

"`ecco_data_<solution>_<product>_<statistic>[_<slot>][_<lon>_<lat>].jld2`; the place is that of the ocean cell, and is left out when there is none."
data_name(; solution, product, statistic, month = nothing, slot_names = String[], cell = nothing) =
    ExplorerCore.export_slug("ecco_data", solution, product, statistic, slot_tag(statistic, month, slot_names), cell === nothing ? "" : place_tag(cell.lon, cell.lat)) * ".jld2"

"""
    snapshot_meta(; solution, folder, axis, provenance, axis_source, records = nothing, version = "") -> NamedTuple

The descriptive entries of an ECCO snapshot. `folder` is reduced to its name (`ECCO4R4-stdiags`): no path of the machine goes into a file that is shared (E3).
`records` is the count of monthly records of the solution (`ECCOAdapter.record_count`), left out when `nothing`.
"""
function snapshot_meta(; solution, folder, axis::CyclicAxis, provenance, axis_source, records = nothing, version = "")
    ref = axis.reference === nothing ? nothing : [Dates.year(axis.reference[1]), Dates.year(axis.reference[2])]
    return (dataset = DATASET, solution = String(solution), folder = basename(rstrip(String(folder), '/')),
            view = "map of the climatology, and its seasonal cycle at one ocean cell (not a time series)",
            axis_kind = String(axis.kind), axis_slots = length(axis), axis_provenance = String(provenance), axis_source = String(axis_source),
            reference_years = ref, records = records,
            statistics_note = "The stored mean and std are over all records of the solution, not over the 12 values of the cycle.",
            package_version = isempty(version) ? nothing : String(version))
end

"""
    build_ecco_snapshot(; meta, map, point = nothing, request = nothing, axis, slot_names = String[], display = nothing, created = Dates.now()) -> Dict{String,Any}

The content of one ECCO data snapshot, plain data only. `map`, `request` (`(lon, lat)` asked for, becomes `selection.requested`) and `display` go through
`ExplorerCore.build_snapshot`, which also refuses anything that is not plain data. `point` is a result of `ECCOAdapter.point`: when its `cell` is not `nothing`, the
snapshot gets `selection.cell_centre` and a `cycle` section: `slot`, `slot_names`, `values`, `mean`, `std`, `std_note`, `axis_kind`, `provenance`, `product`, `units`,
`cell_centre`, and `reference_years` when the axis has a period. Over land (`cell === nothing`) there is no `cycle`, and `selection` holds the request only. A `cycle`
whose `values` are not as many as the slots is an `ArgumentError`. `"cycle"` is added to `meta["contents"]`.
"""
function build_ecco_snapshot(; meta, map, point = nothing, request = nothing, axis::CyclicAxis, slot_names = String[], display = nothing, created = Dates.now())
    pt(lon, lat) = (Float64(lon), Float64(lat))
    cell = point === nothing ? nothing : point.cell
    sel = request === nothing ? nothing : (cell === nothing ? (requested = pt(request.lon, request.lat),) :
                                           (requested = pt(request.lon, request.lat), cell_centre = pt(cell.lon, cell.lat)))
    snap = ExplorerCore.build_snapshot(; meta = meta, map = map, selection = sel, display = display, created = created)
    if cell !== nothing && point.values !== nothing
        n = length(axis)
        v = collect(Float64, point.values)
        length(v) == n || throw(ArgumentError("cycle: `values` has $(length(v)) entries, the axis has $n slots"))
        all(isfinite, v) || throw(ArgumentError("cycle: `values` must be finite numbers"))
        (isfinite(point.mean) && isfinite(point.std)) || throw(ArgumentError("cycle: `mean` and `std` must be finite numbers"))
        length(slot_names) in (0, n) || throw(ArgumentError("cycle: $(length(slot_names)) slot names for $n slots"))
        c = Dict{String,Any}("slot" => collect(1:n), "values" => v, "mean" => Float64(point.mean), "std" => Float64(point.std), "std_note" => String(point.std_note),
                             "axis_kind" => String(axis.kind), "provenance" => String(point.provenance), "product" => String(point.product), "units" => String(point.units),
                             "cell_centre" => Float64[cell.lon, cell.lat])
        isempty(slot_names) || (c["slot_names"] = String.(slot_names))
        axis.reference === nothing || (c["reference_years"] = [Dates.year(axis.reference[1]), Dates.year(axis.reference[2])])
        snap["cycle"] = c
        snap["meta"]["contents"] = sort!(vcat(snap["meta"]["contents"], ["cycle"]))
    end
    return snap
end

end
