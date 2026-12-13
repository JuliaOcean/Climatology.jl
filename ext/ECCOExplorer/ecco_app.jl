# The interactive ECCO Explorer figure as a function ("build_ecco_explorer"): the map of one product of the standard-analysis climatology and the seasonal cycle at the ocean cell
# nearest to a point. All the Makie wiring is here; the data access is the adapter (src/ECCOExplorer/ecco_adapter.jl) and the text is src/ECCOExplorer/ecco_text.jl, so a test can
# pass a fake adapter (see test_ecco_app.jl). Part of the extension ClimatologyOISSTExplorerExt (loaded with Makie): the name of the extension is the one the OISST code gave it,
# and it now holds the ECCO figure too (a second extension would need an [extensions] entry in Project.toml). This method extends the stub `Climatology.ECCOExplorer.build_ecco_explorer`.
#
# What the seasonal panel is: the 12 slots of a `TimeAxes.CyclicAxis`, taken from the adapter. Nothing here hard-codes 12 or the letters J to D: the count, the names and the words
# ("month") come from the axis. It is a cycle, not a time series: no date slider, no running mean, no Play. Those belong to a `TimeAxis` and are not built here.
#
# M2 is the figure and the programmatic selection (`select_at!`); the clicks, the Select point / Accept buttons and the typed location are M3, the exports and the Details text are M4.
module ECCOApp

import ..Makie   # the extension module's `using Makie` (the caller's `using WGLMakie` / `using CairoMakie` is what loads the extension)
using ..Makie
using ..ExplorerCore
using ..ExplorerMakie
import Climatology.TimeAxes: unit_words
import Climatology.ECCOExplorer: build_ecco_explorer, ECCOAdapter, ECCOText   # the stub: the function below adds its method, it does not make a new function

_num_frame(x) = (r = round(Float64(x); digits = 3); r == round(r) ? string(Int(round(r))) : string(r))   # -340, 20, 12.5

function build_ecco_explorer(; adapter, product = nothing, statistic = "mean", month = 1, lon = -30.0, lat = 40.0, centre = FRAME_CENTRE)
    A = ECCOAdapter; T = ECCOText
    explorer_core = ExplorerCore; explorer_makie = ExplorerMakie
    axis = A.time_axis(adapter)
    n = length(axis)                                                   # the number of slots: 12 for the months, from the axis
    names_short = axis.kind === :month ? A.slot_labels(axis) : string.(1:n)
    names_long = axis.kind === :month ? A.slot_labels(axis; short = false) : string.(1:n)
    prods = A.products(adapter)
    isempty(prods) && throw(ArgumentError("build_ecco_explorer: the adapter has no products"))
    ip0 = product === nothing ? A.default_product(adapter) : A.product_index(adapter, product)
    statistic in A.STATISTICS || throw(ArgumentError("build_ecco_explorer: statistic must be one of $(join(repr.(A.STATISTICS), ", ")), got $(repr(statistic))"))
    1 <= month <= n || throw(ArgumentError("build_ecco_explorer: month must lie in 1:$n, got $month"))
    (isfinite(lon) && isfinite(lat) && -90 <= lat <= 90) || throw(ArgumentError("build_ecco_explorer: lon must be finite and lat between -90 and 90 (got $lon, $lat)"))
    isfinite(centre) || throw(ArgumentError("build_ecco_explorer: centre must be finite"))

    # ---- state ----
    product_sel = Observable(ip0); stat_sel = Observable(String(statistic)); month_sel = Observable(Int(month))
    req_state = Observable{Union{Nothing,NamedTuple}}(nothing)         # the requested (lon, lat), data degrees E
    point_obs = Observable{Union{Nothing,NamedTuple}}(nothing)         # the result of `A.point` for the request (cell === nothing over land)
    map_status = Observable("")
    activity = Observable(explorer_core.ActivityEntry[])
    log_activity!(severity, message; dedupe = false) = (activity[] = explorer_core.activity_add(activity[], severity, message; dedupe = dedupe); nothing)
    notice!(severity, message; dedupe = false) = (map_status[] = String(message); log_activity!(severity, message; dedupe = dedupe))

    # ---- display frame: the same helpers as the OISST map; the ECCO grid is signed (-180 to 180) and `display_order` takes any longitudes ----
    g = A.grid(adapter)
    data_lon = collect(Float64, g.lon); map_lat = collect(Float64, g.lat)
    centre_obs = Observable(Float64(centre))
    frame_state = Observable(explorer_core.display_order(data_lon; centre = centre_obs[]))   # (perm, display longitudes ascending from centre - 180)
    map_lon_obs = lift(s -> s[2], frame_state)
    frame_edges() = (explorer_core.frame_west(centre_obs[]), explorer_core.frame_east(centre_obs[]))
    map_obs = (z = Observable(fill(NaN, length(data_lon), length(map_lat))), colorrange = Observable((0.0, 1.0)), title = Observable("Loading map…"), units = Observable(""),
               default_colormap = Observable{Any}(:turbo), cmap_choice = Observable{Any}(:default))
    cmap = Observable{Any}(:turbo)
    map!((d, c) -> c === :default ? d : c, cmap, map_obs.default_colormap, map_obs.cmap_choice)

    # ---- layout: map | controls on top, the seasonal panel below, a status line under it ----
    fig = Figure(size = (1200, 760), figure_padding = (22, 10, 10, 10))
    top = GridLayout(fig[1, 1]; tellwidth = false, tellheight = false, halign = :left)
    ax_map = Axis(top[1, 1]; title = map_obs.title, titlesize = 13, ylabel = "latitude", aspect = DataAspect())
    z_plot = lift((z, s) -> explorer_core.to_display_order(z, s[1]), map_obs.z, frame_state)     # follows the column order, so a new centre redraws it in place
    hm = heatmap!(ax_map, map_lon_obs, map_lat, z_plot; colorrange = map_obs.colorrange, colormap = cmap, nan_color = :gray80)
    explorer_makie.add_geo_frame!(ax_map)
    cbar = Colorbar(top[1, 2], hm; label = map_obs.units, size = 12)
    limits!(ax_map, frame_edges()..., -90, 90)

    # the request (a cross) and the ocean cell the curve is for (a ring), each over a halo; they move with the centre
    req_xy = lift((r, c) -> r === nothing ? Point2f[] : [Point2f(explorer_core.data_to_display(r.lon; centre = c), r.lat)], req_state, centre_obs)
    cell_xy = lift((p, c) -> (p === nothing || p.cell === nothing) ? Point2f[] : [Point2f(explorer_core.data_to_display(p.cell.lon; centre = c), p.cell.lat)], point_obs, centre_obs)
    scatter!(ax_map, req_xy; marker = :xcross, color = :white, markersize = 15, inspectable = false)
    scatter!(ax_map, req_xy; marker = :xcross, color = :black, markersize = 11, inspectable = false)
    scatter!(ax_map, cell_xy; marker = :circle, color = :transparent, strokecolor = :white, strokewidth = 4, markersize = 15, inspectable = false)
    scatter!(ax_map, cell_xy; marker = :circle, color = :transparent, strokecolor = :black, strokewidth = 2, markersize = 15, inspectable = false)

    # ---- the seasonal panel ----
    season_x = Observable(collect(Float64, 1:n)); season_y = Observable(fill(NaN, n))
    mean_y = Observable(Float64[])
    month_mark = lift((s, m) -> s == "mon" ? [Float64(m)] : Float64[], stat_sel, month_sel)      # the month of the map, marked when the map shows one month
    season_title = lift(p -> p === nothing ? "No point selected" : T.point_title(p), point_obs)
    season_ylabel = lift(p -> p === nothing ? "" : T.season_ylabel(p), point_obs)
    ax_season = Axis(fig[2, 1:2]; title = season_title, titlesize = 12, xlabel = T.season_xlabel(axis), xlabelsize = 11, ylabel = season_ylabel,
        xticks = n <= 12 ? (1:n, names_short) : Makie.automatic)
    hlines!(ax_season, mean_y; color = :gray45, linestyle = :dash, linewidth = 1.5, inspectable = false)
    vlines!(ax_season, month_mark; color = (:crimson, 0.6), linewidth = 2, inspectable = false)
    lines!(ax_season, season_x, season_y; color = :black, linewidth = 2, inspectable = false)
    scatter!(ax_season, season_x, season_y; color = :black, markersize = 7, inspectable = false)
    land_msg = lift(p -> (p === nothing || p.cell !== nothing) ? "" : T.land_text(p), point_obs)
    land_label = text!(ax_season, 0.5, 0.5; text = land_msg, space = :relative, align = (:center, :center), fontsize = 14, color = :gray30,
        visible = lift(m -> !isempty(m), land_msg), inspectable = false)
    xlims!(ax_season, 0.5, n + 0.5); ylims!(ax_season, 0, 1)

    # ---- controls: the data and the display ----
    fs, hgt = 10, 18
    LABEL_W, WIDGET_W = 92, 160
    controls = GridLayout(fig[1, 2]; tellwidth = true, tellheight = false, valign = :top, halign = :right)
    head(r, text) = Label(controls[r, 1:2], text; fontsize = 9, halign = :left, color = :gray40, tellwidth = false)
    menu(r, label, options, idx) = begin         # label === nothing: the caller has put its own label in column 1
        label === nothing || Label(controls[r, 1], label; fontsize = fs, halign = :right)
        Menu(controls[r, 2]; fontsize = fs, height = hgt, width = WIDGET_W, halign = :left, textpadding = (4, 4, 2, 2), dropdown_arrow_size = 8, options = options, default = idx)
    end
    head(1, "Data")
    Label(controls[2, 1], "Solution:"; fontsize = fs, halign = :right)
    Label(controls[2, 2], adapter.solution; fontsize = fs, halign = :left, tellwidth = false)
    product_menu = menu(3, "Product:", [(p.name, p.index) for p in prods], ip0)
    stat_menu = menu(4, "Statistic:", [("mean", "mean"), ("std", "std"), (string("one ", unit_label(axis)), "mon")], findfirst(==(statistic), collect(A.STATISTICS)))
    month_label = Label(controls[5, 1], string(titlecase(unit_label(axis)), ":"); fontsize = fs, halign = :right)
    month_menu = menu(5, nothing, [(names_long[k], k) for k in 1:n], Int(month))
    head(6, "Display")
    cmap_menu = menu(7, "Colormap:", [:default, :viridis, :inferno, :magma, :plasma, :turbo, :thermal, :balance, :curl, :RdBu], 1)
    on(cmap_menu.selection) do s
        map_obs.cmap_choice[] = s
    end
    Label(controls[8, 1], "Central longitude:"; fontsize = fs, halign = :right)
    centre_text(c) = _num_frame(explorer_core.wrap180(c))
    centre_box = Textbox(controls[8, 2]; width = WIDGET_W, halign = :left, height = hgt, fontsize = fs, textpadding = (6, 6, 4, 4), placeholder = "longitude °E",
        stored_string = centre_text(centre), displayed_string = centre_text(centre))
    colsize!(controls, 1, Fixed(LABEL_W)); colsize!(controls, 2, Fixed(WIDGET_W)); colgap!(controls, 6)   # after the content: a size of an empty column is an error
    head(9, "Locations")        # the selection tools (Select point, Accept, Location) are added below, in row 10, once `select_at!` exists
    for r in 1:9; rowsize!(controls, r, Fixed(hgt)); end
    rowgap!(controls, 3)
    set_month_visible!(v) = (explorer_makie.set_block_visible!(month_label, v); explorer_makie.set_block_visible!(month_menu, v))
    set_month_visible!(stat_sel[] == "mon")

    Label(fig[3, 1:2], map_status; halign = :left, valign = :top, justification = :left, tellwidth = false, word_wrap = true, fontsize = 10)
    # The two plot rows share what is left in proportion (about 62 / 38), the status line has a fixed height. A Fixed size counts the inside of an axis only: its title, tick labels and
    # x label come on top (about 100 px here), so fixed rows summed to more than the figure and the top and bottom were cut off. Auto rows take the decorations into account.
    rowsize!(fig.layout, 1, Auto(true, 1.65)); rowsize!(fig.layout, 2, Auto(true, 1.0)); rowsize!(fig.layout, 3, Fixed(28))
    rowgap!(fig.layout, 6)

    # ---- the map: read in place (the Observables change, nothing is rebuilt) ----
    function load_map!()
        try
            m = A.map_field(adapter, product_sel[], stat_sel[]; month = month_sel[])
            map_obs.colorrange[] = m.colorrange
            map_obs.units[] = m.units
            map_obs.title[] = T.map_title(m, names_long)
            map_obs.z[] = Float64.(m.field)
        catch e
            notice!(:warning, "Map not updated: " * first(sprint(showerror, e), 200))
        end
        return nothing
    end

    # ---- the point: the seasonal cycle at the ocean cell nearest to (lon, lat), longitude in degrees E in any range ----
    function show_point!(p)
        point_obs[] = p
        if p === nothing || p.cell === nothing
            season_y[] = fill(NaN, n); mean_y[] = Float64[]
            ylims!(ax_season, 0, 1)
        else
            season_y[] = p.values; mean_y[] = [p.mean]
            lo, hi = min(minimum(p.values), p.mean), max(maximum(p.values), p.mean)
            pad = hi > lo ? 0.1 * (hi - lo) : max(0.05 * abs(lo), 1.0)
            ylims!(ax_season, lo - pad, hi + pad)
        end
        xlims!(ax_season, 0.5, n + 0.5)
        return nothing
    end
    function select_at!(lon, lat; log = true)
        if !(lon isa Real && lat isa Real && isfinite(lon) && isfinite(lat) && -90 <= lat <= 90)
            notice!(:warning, "Location must be a longitude °E and a latitude between -90 and 90 °N (got $(lon), $(lat)).")
            return nothing
        end
        p = try
            A.point(adapter, product_sel[], lon, lat)
        catch e
            notice!(:warning, "Seasonal cycle not read: " * first(sprint(showerror, e), 200))
            return nothing
        end
        req_state[] = (lon = Float64(lon), lat = Float64(lat))
        show_point!(p)
        if log
            where_ = explorer_core.lonlat_label(lon, lat)
            log_activity!(:info, p.cell === nothing ? "Land at $(where_): no seasonal cycle" : "Seasonal cycle at the ocean cell $(explorer_core.lonlat_label(p.cell.lon, p.cell.lat)) (requested $(where_))")
        end
        return p
    end

    # ---- point selection (M3): Select point, Accept and the Location box ----
    # The tools are the OISST ones (explorer_makie.jl): outside a mode a click on the map selects nothing; in point mode a click only PROPOSES a location (a ring), and Accept
    # applies it. They also make the polygon buttons (Draw polygon, Close, Undo, Clear) and a polygon note; the polygon mean is M5, so those blocks are hidden and take no room (they stay
    # in the figure, so M5 can show them). Clicks are in display longitude (centre - 180 ... centre + 180), `select_at!` takes any range.
    g_sel = GridLayout(controls[10, 1:2]; halign = :left, tellwidth = false)
    tools = explorer_makie.add_selection_tools!(fig, ax_map, g_sel; status = map_status, fs = fs, hgt = hgt, centre = centre_obs, on_accept = (lon, lat) -> select_at!(lon, lat))
    loc_box = Textbox(tools.grid[1, 3]; width = 108, height = hgt, halign = :left, fontsize = fs, textpadding = (6, 6, 4, 4), placeholder = "lon, lat",
        stored_string = "", displayed_string = "")
    colsize!(tools.grid, 3, Fixed(108)); colgap!(tools.grid, 5)
    for b in explorer_makie.blocks_of(g_sel)
        (b isa Makie.Button && b.label[] in ("Draw polygon", "Close", "Undo", "Clear")) && explorer_makie.set_block_visible!(b, false)
        b isa Makie.Label && explorer_makie.set_block_visible!(b, false)                                # the polygon note
    end
    rowsize!(tools.grid, 2, Fixed(0)); rowsize!(tools.grid, 3, Fixed(0)); rowgap!(tools.grid, 0)
    rowsize!(g_sel, 1, Fixed(hgt)); rowsize!(g_sel, 2, Fixed(0)); rowgap!(g_sel, 0)
    rowsize!(controls, 10, Fixed(hgt))
    pending_xy = tools.pending_xy
    syncing_loc = Ref(false)
    loc_ok = Ref("")                       # the text of the location in use: a bad text puts it back
    function set_loc_text!(lon, lat)       # stored and displayed must match (else the text is drawn in the placeholder grey); `syncing_loc` stops the listener re-selecting
        str = string(_num_frame(explorer_core.wrap180(lon)), ", ", _num_frame(lat))      # longitude wrapped to -180 ... 180; whole numbers without ".0" (as the centre box)
        loc_ok[] = str
        syncing_loc[] = true
        loc_box.displayed_string[] = str
        loc_box.stored_string[] = str
        syncing_loc[] = false
        return nothing
    end
    function restore_loc_text!()
        syncing_loc[] = true
        loc_box.displayed_string[] = loc_ok[]; loc_box.stored_string[] = loc_ok[]
        syncing_loc[] = false
        return nothing
    end
    # the box shows the location in use (the request); a proposed point (point mode) shows in it until Accept; with no proposal it shows the request again
    on(req_state) do r
        r === nothing || set_loc_text!(r.lon, r.lat)
    end
    on(pending_xy) do pend
        if isempty(pend)
            r = req_state[]; r === nothing || set_loc_text!(r.lon, r.lat)
        else
            set_loc_text!(pend[1][1], pend[1][2])
        end
    end
    function go_to_location!(txt)          # two numbers, longitude °E then latitude °N; a bad text changes nothing and says why
        parts = split(strip(String(txt)), r"[,;\s]+"; keepempty = false)
        vals = length(parts) == 2 ? tryparse.(Float64, parts) : nothing
        if vals === nothing || any(isnothing, vals) || !all(isfinite, vals)
            notice!(:warning, "Location must be two numbers, longitude °E then latitude °N, e.g. -30, 40 or 150, -20 (got \"$(txt)\").")
            restore_loc_text!()
        elseif select_at!(vals[1], vals[2]) === nothing      # select_at! has said why (a latitude outside -90 ... 90)
            restore_loc_text!()
        end
        return nothing
    end
    on(loc_box.stored_string) do txt
        (syncing_loc[] || txt === nothing) && return nothing
        isempty(strip(txt)) ? restore_loc_text!() : go_to_location!(txt)       # an emptied box gets the location in use back
        return nothing
    end
    explorer_makie.commit_on_blur!(fig, loc_box, go_to_location!)

    # ---- controls to state ----
    on(product_menu.selection) do i
        i == product_sel[] && return nothing
        product_sel[] = i
        load_map!()
        r = req_state[]
        r === nothing || select_at!(r.lon, r.lat; log = false)      # the curve is that of the new product
        log_activity!(:info, "Product " * prods[i].name)
        return nothing
    end
    on(stat_menu.selection) do s
        s == stat_sel[] && return nothing
        stat_sel[] = s
        set_month_visible!(s == "mon")
        load_map!()
        return nothing
    end
    on(month_menu.selection) do k
        k == month_sel[] && return nothing
        month_sel[] = k
        stat_sel[] == "mon" && load_map!()
        return nothing
    end

    # ---- the centre of the map (the Central longitude box, or a call): the heatmap and the marks follow in place, no data are read ----
    syncing_centre = Ref(false)
    function set_centre_text!(c)    # stored and displayed must match (else the text is drawn in the placeholder grey)
        syncing_centre[] = true
        centre_box.displayed_string[] = centre_text(c)
        centre_box.stored_string[] = centre_text(c)
        syncing_centre[] = false
    end
    function set_centre!(c)
        c = Float64(c)
        (isfinite(c) && c != centre_obs[]) || return nothing
        centre_obs[] = c
        frame_state[] = explorer_core.display_order(data_lon; centre = c)
        isempty(pending_xy[]) || (pending_xy[] = [Point2f(explorer_core.data_to_display(p[1]; centre = c), p[2]) for p in pending_xy[]])   # a proposal stays at the same place on the Earth
        limits!(ax_map, frame_edges()..., -90, 90)
        log_activity!(:info, "Map centred on " * explorer_core.centre_label(c) * "; view reset")
        set_centre_text!(c)
        return nothing
    end
    function apply_centre!(txt)       # the text of the box: a longitude, or empty for the default; a bad text changes nothing and says why
        r = explorer_core.parse_centre(txt)
        if r.kind === :ok
            set_centre!(r.centre)
        else
            notice!(:warning, r.message)
        end
        set_centre_text!(centre_obs[])   # the box shows the value in use (200 typed for -160 gives -160)
        return nothing
    end
    on(centre_box.stored_string) do txt
        (syncing_centre[] || txt === nothing) || apply_centre!(txt)
    end
    explorer_makie.commit_on_blur!(fig, centre_box, apply_centre!)

    # ---- start ----
    load_map!()
    select_at!(lon, lat; log = false)

    handles = (; tools, loc_box, set_loc_text!, go_to_location!, pending_xy, g_sel, product_menu, stat_menu, month_menu, month_label, cmap_menu, centre = centre_obs, centre_box, set_centre!, apply_centre!, select_at!, load_map!, product_sel, stat_sel, month_sel,
               point_obs, req_state, req_xy, cell_xy, season_x, season_y, mean_y, month_mark, land_label, land_msg, map_status, activity, notice!, log_activity!, hm, cbar, frame_state,
               map_obs, cmap, names_short, names_long, axis, controls)
    return (; fig, ax_map, ax_season, handles)
end

# the word of the axis for the menu entry of one slot: "month" (from `unit_words`, so a daily axis says "day")
unit_label(axis) = unit_words(axis).one

end # module
