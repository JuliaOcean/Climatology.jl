# The interactive ECCO Explorer figure as a function ("build_ecco_explorer"): the map of one product of the standard-analysis climatology and the seasonal cycle at the ocean cell
# nearest to a point. All the Makie wiring is here; the data access is the adapter (src/ECCOExplorer/ecco_adapter.jl) and the text is src/ECCOExplorer/ecco_text.jl, so a test can
# pass a fake adapter (see test_ecco_app.jl). Part of the extension ClimatologyOISSTExplorerExt (loaded with Makie): the name of the extension is the one the OISST code gave it,
# and it now holds the ECCO figure too (a second extension would need an [extensions] entry in Project.toml). This method extends the stub `Climatology.ECCOExplorer.build_ecco_explorer`.
#
# What the seasonal panel is: the 12 slots of a `TimeAxes.CyclicAxis`, taken from the adapter. Nothing here hard-codes 12 or the letters J to D: the count, the names and the words
# ("month") come from the axis. It is a cycle, not a time series: no date slider, no running mean, no Play. Those belong to a `TimeAxis` and are not built here.
#
# M2 is the figure and the programmatic selection (`select_at!`); the clicks, the Select point / Accept buttons and the typed location are M3; Details and Activity (two accordion groups under
# the controls, M4a); the Export group (M4b) is the first of the three: five buttons (dashboard, clean dashboard, map, seasonal cycle, data snapshot), written to `output_dir`.
module ECCOApp

import ..Makie   # the extension module's `using Makie` (the caller's `using WGLMakie` / `using CairoMakie` is what loads the extension)
using ..Makie
using ..ExplorerCore
using ..ExplorerMakie
import Climatology
import Climatology.TimeAxes: unit_words
import Climatology.ECCOExplorer: build_ecco_explorer, ECCOAdapter, ECCOText, ECCOExport   # the stub: the function below adds its method, it does not make a new function

_num_frame(x) = (r = round(Float64(x); digits = 3); r == round(r) ? string(Int(round(r))) : string(r))   # -340, 20, 12.5

function build_ecco_explorer(; adapter, product = nothing, statistic = "mean", month = 1, lon = -30.0, lat = 40.0, centre = FRAME_CENTRE, output_dir = nothing, protected = ())
    A = ECCOAdapter; T = ECCOText; X = ECCOExport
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
    map_loaded = Ref(false)                                            # true once a map was read; an export of the map needs one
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

    status_line = Label(fig[3, 1:2], map_status; halign = :left, valign = :top, justification = :left, tellwidth = false, word_wrap = true, fontsize = 10)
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
            map_loaded[] = true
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

    # ---- Details and Activity (M4a): two accordion groups under the controls, one open at a time, a closed group takes no room ----
    # Each is a header button and a scrolling window (`add_scroll_text!`: NLINES lines of at most TEXT_PX pixels and a strip with the buttons and a hint). The column sits beside a map row of
    # about 400 px, so the windows are shorter than the OISST ones (18 lines); the number was chosen by measurement (test_ecco_app.jl checks that the column stays inside the figure).
    GROUP_NAMES = ("Export", "Details", "Activity")
    I_EXP, I_DET, I_ACT = 1, 2, 3
    NLINES = 11
    PANEL_W = LABEL_W + WIDGET_W + 6
    group_grids = GridLayout[]; group_bodies = GridLayout[]; group_btns = Makie.Button[]
    for (k, name) in enumerate(GROUP_NAMES)
        gg = GridLayout(controls[10 + k, 1:2]; halign = :left, tellwidth = false)
        push!(group_btns, Makie.Button(gg[1, 1]; label = "▸ " * name, fontsize = fs, height = 16, width = PANEL_W, padding = (4, 2, 0, 0), halign = :left))
        push!(group_bodies, GridLayout(gg[2, 1]; halign = :left))
        push!(group_grids, gg)
    end
    details_text = Observable("")
    details_lines = lift(t -> explorer_core.wrap_px(t, explorer_core.TEXT_PX, explorer_core.TEXT_FS), details_text)
    activity_lines_obs = lift(l -> explorer_core.activity_lines_px(l), activity)             # the whole log, newest first, as lines filled to the window width
    details_win = explorer_makie.add_scroll_text!(group_bodies[I_DET], details_lines; nlines = NLINES)
    activity_win = explorer_makie.add_scroll_text!(group_bodies[I_ACT], activity_lines_obs; nlines = NLINES)
    # Export (M4b): five buttons, two per row. Its folder and the last file are in Details, the results in Activity (and the status line).
    xw = (PANEL_W - 6) ÷ 2
    exg = group_bodies[I_EXP]
    xbtn(pos, label) = Makie.Button(exg[pos...]; label = label, fontsize = 9, height = hgt, width = xw, padding = (2, 2, 2, 2), halign = :center)
    export_btns = (dashboard = xbtn((1, 1), "Save dashboard as PNG"), dashboard_clean = xbtn((1, 2), "Save clean dashboard PNG"),
                   map = xbtn((2, 1), "Save map as PNG"), seasonal = xbtn((2, 2), "Save seasonal cycle as PNG"), data = xbtn((3, 1), "Save data snapshot (JLD2)"))
    for c in 1:2; colsize!(exg, c, Fixed(xw)); end
    for r in 1:3; rowsize!(exg, r, Fixed(hgt)); end
    colgap!(exg, 6); rowgap!(exg, 2)
    on(_ -> (activity_win.offset[] = 0), activity)                                             # a new entry shows at the top
    for gb in group_bodies[[I_DET, I_ACT]]; rowsize!(gb, 1, Fixed(details_win.height)); rowsize!(gb, 2, Fixed(16)); rowgap!(gb, 2); end
    body_h = [3 * hgt + 2 * 2, details_win.height + 2 + 16, details_win.height + 2 + 16]     # the height of each group when open (Export: three rows of buttons and two gaps)
    body_blocks = [explorer_makie.blocks_of(gb) for gb in group_bodies]
    # A closed group's blocks are hidden and get size 0 (a hidden block still receives mouse events, and a block of zero height keeps no room); the sizes are put back when it opens
    sizes0 = Dict(b => (b.width[], b.height[]) for bl in body_blocks for b in bl)
    open_group = Observable{Union{Nothing,Int}}(nothing)
    on(open_group) do k
        for i in eachindex(GROUP_NAMES)
            op = k == i
            group_btns[i].label[] = (op ? "▾ " : "▸ ") * GROUP_NAMES[i]
            for b in body_blocks[i]
                explorer_makie.set_block_visible!(b, op)
                w, h_ = op ? sizes0[b] : (0, 0)
                b.width[] = w; b.height[] = h_
            end
            rowsize!(group_grids[i], 2, Fixed(op ? body_h[i] : 0)); rowgap!(group_grids[i], 1, op ? 2 : 0)
            rowsize!(controls, 10 + i, Fixed(16 + (op ? 2 + body_h[i] : 0)))
        end
    end
    for i in eachindex(GROUP_NAMES)
        on(_ -> (open_group[] = open_group[] == i ? nothing : i), group_btns[i].clicks)
    end
    open_group[] = nothing                                                                    # sets the sizes of the closed groups
    rowgap!(controls, 3)

    # ---- output folder (M4b): a request, checked before anything is created; the diagnostics folder is always protected ----
    out_dir, out_by = output_dir === nothing ? X.resolve_output_dir() : (String(output_dir), "argument of build_ecco_explorer")
    protected_dirs = String[adapter.folder; String.(collect(protected))]
    out_check = explorer_core.validate_output_dir(out_dir; protected = protected_dirs)
    last_export = Observable("")                    # the path of the last successful export, "" = none yet
    export_busy = Ref(false)

    # the Details text: a function of the state (ECCOText.details_text); it follows the product, the statistic, the month, the request, the point and the centre in place
    nrec = try A.record_count(adapter) catch e; notice!(:warning, "Record count not read: " * first(sprint(showerror, e), 160)); nothing end
    grid_info = (nlon = length(data_lon), nlat = length(map_lat), step = length(data_lon) > 1 ? abs(data_lon[2] - data_lon[1]) : NaN, convention = A.lon_convention(adapter))
    function update_details!()
        p = prods[product_sel[]]
        details_text[] = T.details_text(; solution = adapter.solution, folder = adapter.folder, product = (name = p.name, longname = p.longname), statistic = stat_sel[], month = month_sel[],
            slot_names = names_long, grid = grid_info, centre = explorer_core.centre_label(centre_obs[]), request = req_state[], point = point_obs[], axis = axis,
            provenance = A.axis_provenance(adapter), axis_source = A.axis_source(adapter), records = nrec, std_note = A.ECCO_STD_NOTE,
            output_dir = out_check.ok ? out_check.dir : out_dir, output_note = out_check.ok ? out_by : "refused: " * out_check.message, last_export = last_export[])
        return nothing
    end
    onany((args...) -> update_details!(), product_sel, stat_sel, month_sel, req_state, point_obs, centre_obs, last_export)
    update_details!()

    # ---- exports (M4b) ----
    # `run_export(kind)` -> (ok, message, file, refused) never throws. Order: check the folder (nothing is created), compute the file name and, for data, the snapshot (no map, or no
    # cycle for the seasonal PNG, stops here), then `prepare_output` (re-checks the folder and the file name, and only then creates the folder), then write. The PNGs are rendered once
    # from the live figure; only the clean dashboard hides the controls and the status line while it renders, and puts them back, also after an error.
    jld2 = Climatology.JLD2
    pname() = prods[product_sel[]].name
    function cycle_point()
        p = point_obs[]
        p === nothing && error("there is no seasonal cycle to save yet: no point is selected")
        p.cell === nothing && error("there is no seasonal cycle to save: the selected point is on land")
        return p
    end
    function need_map()
        map_loaded[] || error("there is no map to save yet")
        return nothing
    end
    names_args() = (solution = adapter.solution, product = pname(), statistic = stat_sel[], month = month_sel[], slot_names = names_long)
    export_map_name() = (need_map(); X.map_name(; names_args()...))
    export_seasonal_name() = (p = cycle_point(); X.seasonal_name(; solution = adapter.solution, product = pname(), cell = p.cell))
    export_dashboard_name(; clean = false) = (need_map(); X.dashboard_name(; names_args()..., clean = clean))
    export_data_name() = (need_map(); p = point_obs[]; X.data_name(; names_args()..., cell = p === nothing ? nothing : p.cell))
    function data_snapshot()
        need_map()
        m = (field = map_obs.z[], lon = data_lon, lat = map_lat, colorrange = map_obs.colorrange[], product = pname(), title = map_obs.title[], units = map_obs.units[],
             statistic = stat_sel[], month = stat_sel[] == "mon" ? month_sel[] : nothing, slot_name = stat_sel[] == "mon" ? names_long[month_sel[]] : nothing, colormap = string(cmap[]))
        meta = X.snapshot_meta(; solution = adapter.solution, folder = adapter.folder, axis = axis, provenance = A.axis_provenance(adapter), axis_source = A.axis_source(adapter),
                               records = nrec, version = string(pkgversion(Climatology)))
        return X.build_ecco_snapshot(; meta = meta, map = m, point = point_obs[], request = req_state[], axis = axis, slot_names = names_long,
                                     display = (centre = centre_obs[], statistic = stat_sel[], month = month_sel[], product = pname(), colormap_choice = map_obs.cmap_choice[]))
    end
    function save_clean(file)
        # the controls and the status line are hidden while the figure renders: `save_dashboard` does the controls and the column, the saver does the status line
        sl = status_line
        was = explorer_makie.block_visible(sl)
        saver = (f, fg) -> try
            explorer_makie.set_block_visible!(sl, false); Makie.save(f, fg)
        finally
            explorer_makie.set_block_visible!(sl, was)
        end
        explorer_makie.save_dashboard(file, fig; clean = true, grids = (controls,), cols = (2,), saver = saver)
    end
    function run_export(kind::Symbol, dir = out_dir)
        fail(m; refused = false) = (ok = false, message = m, file = "", refused = refused)
        try
            v = explorer_core.validate_output_dir(dir; protected = protected_dirs)
            v.ok || return fail("Not saved: " * v.message; refused = true)
            name = kind === :map ? export_map_name() : kind === :seasonal ? export_seasonal_name() : kind === :data ? export_data_name() :
                   kind === :dashboard ? export_dashboard_name() : kind === :dashboard_clean ? export_dashboard_name(clean = true) : error("unknown export $(kind)")
            snap = kind === :data ? data_snapshot() : nothing
            r = explorer_core.prepare_output(dir, name; protected = protected_dirs)
            r.ok || return fail("Not saved: " * r.message; refused = true)
            kind === :map && explorer_makie.save_cropped(r.file, fig, (ax_map, cbar))
            kind === :seasonal && explorer_makie.save_cropped(r.file, fig, (ax_season,))
            kind === :dashboard && explorer_makie.save_dashboard(r.file, fig)
            kind === :dashboard_clean && save_clean(r.file)
            kind === :data && explorer_core.write_snapshot(r.file, snap, jld2)
            return (ok = true, message = "Saved " * basename(r.file), file = r.file, refused = false)
        catch e
            return fail("Not saved: " * first(sprint(showerror, e), 200))
        end
    end
    for k in keys(export_btns)
        on(export_btns[k].clicks) do _
            if export_busy[]
                notice!(:refusal, export_btns[k].label[] * ": an export is already running.")
                return nothing
            end
            export_busy[] = true; map_status[] = "Saving ..."
            @async try      # a task of its own: rendering a WGL figure waits for the browser, which must not block this callback
                res = run_export(k); label = export_btns[k].label[]
                if res.ok
                    last_export[] = res.file; map_status[] = res.message
                    log_activity!(:info, "saved " * explorer_core.clip_path(basename(res.file), 40))      # the file name only; Details has the folder
                else
                    notice!(res.refused ? :refusal : :warning, label * ": " * explorer_core.clip_paths_in(res.message, 40))
                end
            finally
                export_busy[] = false
            end
            return nothing
        end
    end
    update_details!()                                                                               # now that the output folder and the last export exist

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

    handles = (; export_btns, run_export, export_map_name, export_seasonal_name, export_dashboard_name, export_data_name, data_snapshot, last_export, export_busy, out_check, protected_dirs, status_line,
               group_index = (exports = I_EXP, details = I_DET, activity = I_ACT), group_btns, open_group, details_text, details_win, activity_win, activity_lines_obs, update_details!, nrec, tools, loc_box, set_loc_text!, go_to_location!, pending_xy, g_sel, product_menu, stat_menu, month_menu, month_label, cmap_menu, centre = centre_obs, centre_box, set_centre!, apply_centre!, select_at!, load_map!, product_sel, stat_sel, month_sel,
               point_obs, req_state, req_xy, cell_xy, season_x, season_y, mean_y, month_mark, land_label, land_msg, map_status, activity, notice!, log_activity!, hm, cbar, frame_state,
               map_obs, cmap, names_short, names_long, axis, controls)
    return (; fig, ax_map, ax_season, handles)
end

# the word of the axis for the menu entry of one slot: "month" (from `unit_words`, so a daily axis says "day")
unit_label(axis) = unit_words(axis).one

end # module
