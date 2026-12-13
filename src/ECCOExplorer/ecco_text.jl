# Text of the ECCO explorer: the titles, the land message and the axis label, as plain functions of plain data (no Makie, no Observables), so they are tested
# on their own and the figure only places them. The words of the time axis come from the axis (`TimeAxes.unit_words`), and the names of its slots from the
# caller (`slot_names`), so nothing here knows that there are 12 months.
module ECCOText

import ...Climatology.TimeAxes: CyclicAxis, unit_words
import ...Climatology.OISSTExplorer: ExplorerCore   # lon_label, lonlat_label (display text of longitudes and latitudes)

export statistic_words, map_title, point_title, land_text, season_xlabel, season_ylabel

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

end
