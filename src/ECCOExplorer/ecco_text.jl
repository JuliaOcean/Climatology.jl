# Text of the ECCO explorer: the titles, the land message and the axis label, as plain functions of plain data (no Makie, no Observables), so they are tested
# on their own and the figure only places them. The words of the time axis come from the axis (`TimeAxes.unit_words`), and the names of its slots from the
# caller (`slot_names`), so nothing here knows that there are 12 months.
module ECCOText

using Dates
import ...Climatology.TimeAxes: CyclicAxis, unit_words
import ...Climatology.OISSTExplorer: ExplorerCore   # lon_label, lonlat_label (display text of longitudes and latitudes)

export statistic_words, map_title, point_title, land_text, season_xlabel, season_ylabel, time_axis_line, record_text, details_text

"The words of a statistic in a title: `mean` is the climatological mean, `std` the standard deviation, `mon` the name of the slot."
function statistic_words(statistic::AbstractString, month, slot_names)
    statistic == "mean" && return "climatological mean"
    statistic == "std" && return "standard deviation"
    statistic == "mon" && return string(slot_names[month], " climatology")
    throw(ArgumentError("statistic_words: unknown statistic $(repr(statistic))"))
end

"`map_field(...)` result to the title of the map: the product (with its units) and what is shown of it."
map_title(m, slot_names) = string(m.title, ", ", statistic_words(m.statistic, m.month, slot_names))

"The title of the seasonal panel for a `point(...)` result: the product and the resolved cell (the cell, not the requested point, is what the curve is for)."
function point_title(p)
    p.cell === nothing && return string(p.title, ": no ocean cell near ", ExplorerCore.lonlat_label(p.requested.lon, p.requested.lat))
    return string(p.title, ": seasonal cycle at ", ExplorerCore.lonlat_label(p.cell.lon, p.cell.lat))
end

"The message drawn in the empty seasonal panel over land (nothing is an error)."
land_text(p) = string("Land: no ocean cell near ", ExplorerCore.lonlat_label(p.requested.lon, p.requested.lat), ".\nThe seasonal cycle exists over the ocean only.")

"The x label of the seasonal panel, from the words of the axis: it says that the panel is a cycle, not a time series."
season_xlabel(axis::CyclicAxis) = string("calendar ", unit_words(axis).one, " (the seasonal cycle of the climatology, not a time series)")

"The y label of the seasonal panel: the units of the product."
season_ylabel(p) = isempty(p.units) ? "" : p.units

_plural(n, word) = string(n, " ", word, n == 1 ? "" : "s")
_num(x) = (r = round(Float64(x); digits = 3); r == round(r) ? string(Int(round(r))) : string(r))

"""
    time_axis_line(axis::CyclicAxis; provenance = :assumed) -> String

The "Time axis" line of Details for a cycle: the number of slots with the words of the axis, the climatology period if the axis has one (and, for an `:assumed` axis, where
its years come from), what the slots are, and the provenance, always. For example `Time axis: 12 monthly slots, climatology 1992-2017 (years taken from the solution name;
the files do not store them); calendar months, file stamps not used; provenance: assumed`. With no reference period the line says `climatology period not known`.
"""
function time_axis_line(axis::CyclicAxis; provenance::Symbol = :assumed)
    w = unit_words(axis)
    period = axis.reference === nothing ? "climatology period not known" :
             string("climatology ", Dates.year(axis.reference[1]), "-", Dates.year(axis.reference[2]),
                    provenance === :assumed ? " (years taken from the solution name; the files do not store them)" : "")
    return string("Time axis: ", length(axis), " ", w.adjective, " slots, ", period, "; calendar ", w.many, ", file stamps not used; provenance: ", provenance)
end

"""
    record_text(n) -> String

The number of monthly records of the stored series in words: `312 monthly records, 26 whole years`, `531 monthly records, 44 years and 3 months (not whole years)`,
or that the count is not known (`nothing`).
"""
function record_text(n)
    n === nothing && return "number of records not known (the folder has no THETA_glo3d series)"
    y, m = divrem(Int(n), 12)
    return m == 0 ? string(n, " monthly records, ", y, " whole years") :
           string(n, " monthly records, ", _plural(y, "year"), " and ", _plural(m, "month"), " (not whole years)")
end

"""
    details_text(; solution, folder, product, statistic, month, slot_names, grid, centre, request, point, axis, provenance, axis_source, records,
                 std_note, path_chars) -> String

The text of the Details window: a pure function of plain data. `product` is `(name, longname)`; `statistic` is `"mean"`, `"std"` or `"mon"` with `month` and the slot
names; `grid` is `(nlon, nlat, step, convention)`; `centre` is the text of the map centre; `request` is the `(lon, lat)` asked for or `nothing`; `point` is the result of
`ECCOAdapter.point` for it (its `cell` is `nothing` over land) or `nothing`; `records` is the count of monthly records or `nothing`; `output_dir`, `output_note` (who chose it, or why it was refused) and
`last_export` (a path: only its file name is shown) are the export lines. It says that the view is a seasonal
cycle and not a time series, that the stored mean and std are over **all records of the solution**, and, when the record is not whole years, which months have one record
more (so the stored mean is then a weighted average of the 12 values).
"""
function details_text(; solution, folder, product, statistic, month = nothing, slot_names = String[], grid, centre = "", request = nothing, point = nothing,
                      axis::CyclicAxis, provenance::Symbol = :assumed, axis_source = "", records = nothing, std_note = "", output_dir = "", output_note = "", last_export = "", path_chars = 40)
    L = String[]
    push!(L, string("Solution: ", solution))
    push!(L, string("Folder: ", ExplorerCore.clip_path(ExplorerCore.tilde_path(folder), path_chars), " (read only)"))
    push!(L, string("Product: ", product.name, ", ", product.longname))
    push!(L, string("Statistic: ", statistic_words(statistic, month, slot_names), statistic == "mon" ? " (one month of the climatology)" : ""))
    push!(L, string("Grid: ", grid.nlon, " x ", grid.nlat, ", ", _num(grid.step), "° steps, longitudes ", grid.convention === :signed ? "signed (-180 to 180)" : "unsigned (0 to 360)"))
    isempty(centre) || push!(L, string("Map centre: ", centre))
    if request === nothing
        push!(L, "Request: none yet")
    else
        push!(L, string("Request: ", ExplorerCore.lonlat_label(request.lon, request.lat)))
        if point !== nothing
            push!(L, point.cell === nothing ? "Ocean cell: none (land), no seasonal cycle" :
                     string("Ocean cell: ", ExplorerCore.lonlat_label(point.cell.lon, point.cell.lat), " (native grid cell nearest to the request)"))
        end
    end
    push!(L, "View: map of the climatology, and its seasonal cycle at one ocean cell; not a time series.")
    push!(L, time_axis_line(axis; provenance = provenance))
    isempty(axis_source) || push!(L, string("Axis source: ", axis_source))
    push!(L, string("Records: ", record_text(records)))
    push!(L, "Stored mean and std: over all records of the solution.")
    if records !== nothing && axis.kind === :month
        extra = Int(records) % length(axis)
        extra == 0 || length(slot_names) < extra ||
            push!(L, string(slot_names[1], extra == 1 ? "" : string(" to ", slot_names[extra]), extra == 1 ? " has" : " have", " one more record than the other months, so the stored mean is a weighted average of the 12 monthly values."))
    end
    isempty(std_note) || push!(L, std_note)
    push!(L, "Output folder: " * (isempty(output_dir) ? "not set" : ExplorerCore.clip_path(ExplorerCore.tilde_path(output_dir), path_chars)) *
             (isempty(output_note) ? "" : " (" * ExplorerCore.clip_paths_in(output_note, path_chars) * ")"))
    push!(L, "Last export: " * (isempty(last_export) ? "none yet" : ExplorerCore.clip_path(basename(last_export), path_chars)))
    return join(L, "\n")
end

end
