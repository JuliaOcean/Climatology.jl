# The interactive OISST Explorer figure as a function ("build_explorer"): all the Makie wiring (map, series, density, the eight control groups,
# selection tools, exports), with no data access of its own. The data come in as arguments, so a test can pass fakes (see test_explorer_app.jl) and the
# `define_explorer` passes the real ones. Part of the extension ClimatologyOISSTExplorerExt (loaded with Makie): this method extends the stub
# `Climatology.OISSTExplorer.build_explorer`, whose docstring describes the arguments.
module ExplorerApp

using Dates
import ..Makie   # the extension module's `using Makie` (the caller's `using WGLMakie` / `using CairoMakie` is what loads the extension)
using ..Makie
using ..ExplorerCore
using ..ExplorerMakie
import Climatology.TimeAxes: decimal_year, unit_words
import Climatology.OISSTExplorer: build_explorer   # the stub: the function below adds its method, it does not make a new function

_num_frame(x) = (r = round(Float64(x); digits = 3); r == round(r) ? string(Int(round(r))) : string(r))   # -340, 20, 12.5

function build_explorer(; days, adapter, native, source, input_path, output_request, protected_dirs, jld2, version = "", env = ENV, centre = FRAME_CENTRE)
    oisst_adapter = adapter; oisst_source = source   # the names the body below uses
    oisst_axis = oisst_adapter.mod.time_axis(oisst_adapter.data)   # the time axis of the files, built once in the adapter data
    words = unit_words(oisst_axis)                                 # (one, many, adjective) of the axis' step: "day", "days", "daily" for OISST; the step is declared, so a record with missing days still has it
    oisst_dates = oisst_axis.stamps                                # the day of each slider position (a sorted Vector{Date}); the `days` argument is no longer read here
    explorer_core = ExplorerCore; explorer_makie = ExplorerMakie
    # Layout: a landscape 2x2 dashboard, 1200 x 776, about 60 / 40 in width and in height.
    #   top left: the map and its colorbar          top right: the eight control groups (Data, Time, Locations, Display, Analysis, Export, Details, Activity)
    #   bottom left: the time series, with the narrow vertical date slider at its right edge     bottom right: probability density
    # Under the plots: a short status line (progress and transient messages only; third row). The full provenance and the activity log are the Details and
    # Activity groups of the control column. The map is DataAspect (2:1), so its column is sized 2:1 against the row height.
    fig = Figure(size = (1200, 776), figure_padding = (22, 10, 10, 10))   # left, right, bottom, top: room for the latitude label
    # Map content lives in Observables so that a new day / variable updates the existing
    # heatmap in place. This cell must NOT read sst_date, sst_variable or sst_map_data,
    # otherwise Pluto rebuilds the whole figure (the "white-out") on every date change.
    # Display frame (explorer_core.jl): the data stay on 0-360 degE, in the map_obs.z order; the map shows `centre - 180 ... centre + 180` degE
    # (default centre -160: -340...20 degE), so the plotted copies of fields and masks have their columns rotated (map_perm).
    # The centre can change while the figure is open (the Centre box, `set_centre!`): it and the column order are Observables, and the code below reads them
    # at the moment of use (`centre_obs[]`, `map_perm()`, `map_lon()`), never a copy taken at build time.
    centre_obs = Observable(Float64(centre))
    data_lon = collect(range(0.125, 359.875; length = 1440))
    frame_state = Observable(explorer_core.display_order(data_lon; centre = centre_obs[]))   # (perm, display longitudes ascending from centre - 180)
    map_perm() = frame_state[][1]
    map_lon() = frame_state[][2]
    map_lon_obs = lift(s -> s[2], frame_state)
    map_lat = collect(range(-89.875, 89.875; length = 720))
    z_display(z) = explorer_core.to_display_order(z, map_perm())
    frame_edges() = (explorer_core.frame_west(centre_obs[]), explorer_core.frame_east(centre_obs[]))
    map_obs = (
        z = Observable(fill(NaN32, 1440, 720)),
        colorrange = Observable((-4.0, 4.0)),
        default_colormap = Observable{Any}(:curl),   # per-variable default, set by the data cell
        cmap_choice = Observable{Any}(:default),     # user's pick from the menu; :default = use the above
        title = Observable("Loading map…"),   # replaced by the data cell once a map is drawn
        units = Observable("degC"),
    )
    map_shown = Observable{NamedTuple{(:date, :variable),Tuple{Union{Nothing,Date},String}}}((date = nothing, variable = ""))   # the day and field of the map on screen; set just before map_obs.z
    map_status = Observable("")
    # Activity log: what happened, newest first, in memory only (never in a snapshot): exports, warnings, refusals, data and source
    # changes. `log_activity!` is the one way in; `notice!` also writes the status line. Nothing here is called for pointer, hover, slider or date moves.
    activity = Observable(explorer_core.ActivityEntry[])
    activity_lines_obs = lift(l -> explorer_core.activity_lines_px(l), activity)   # the whole log as lines filled to the window width (up to 3 lines per entry)
    function log_activity!(severity, message; dedupe = false)
        activity[] = explorer_core.activity_add(activity[], severity, message; dedupe = dedupe)
        return nothing
    end
    function notice!(severity, message; dedupe = false)
        map_status[] = message
        log_activity!(severity, message; dedupe = dedupe)
    end
    log_activity!(:info, "Data source: " * (oisst_source.mode === :demo ? "temporary demo files (short_demo)" : "local OISST files, read only"))
    # Zarr coverage (strict sources): the map comes from the selected source only. Days after the end of the Zarr store exist only as NetCDF files.
    zarr_cov = oisst_adapter.mod.zarr_coverage(oisst_adapter.data)           # (first, last) date of the Zarr store, or nothing
    n_newer = oisst_adapter.mod.newer_file_days(oisst_adapter.data)
    n_newer > 0 && log_activity!(:info, "Zarr store covers $(zarr_cov[1]) to $(zarr_cov[2]); $(n_newer) newer $(words.many) exist only as NetCDF files.")
    map_used = Observable(:none)   # the source the map on screen was read from (:zarr or :files), for Details and the provenance text
    # The four quantities have fixed names (explorer_core.NAME_*): no label calls two of them "SST anomaly".
    ANOM_YLABEL = explorer_core.NAME_ANOM_DAILY * "\n(degC, vs 1992–2011 mean)"          # two rows, so the label stays inside the panel
    SST_YLABEL = explorer_core.NAME_SST * "\n(degC)"
    SST_YLABEL_R = explorer_core.NAME_SST * " (degC), right axis\n(scale differs from the anomaly)"
    series_title = Observable("")
    initial_lon, initial_lat = 205.0, 25.0   # the figure never reads sst_lon / sst_lat
    req_xy = Observable(Point2f(explorer_core.data_to_display(initial_lon; centre = centre_obs[]), initial_lat))   # display longitude
    box_xy = Observable(Point2f[])
    # Fixed-value contour overlays (independent of the base map field). `nothing` = Off. Each overlay has its own
    # field (monthly-climatology anomaly, absolute SST), level, data and visibility; they are updated in place.
    # Their colours, and the polygon's, follow the colormap (explorer_core.mark_colors, set after the map is built); the start values are only placeholders.
    anom_color, sst_color, poly_color = Observable{Any}(:black), Observable{Any}(:white), Observable{Any}(:magenta)
    anom_level = Observable{Union{Nothing,Float64}}(nothing)
    sst_level = Observable{Union{Nothing,Float64}}(nothing)
    # The map's x label names the active contours (and their colours), so the picture explains itself.
    anom_info, sst_info = Observable(""), Observable("")   # "" or a short note, e.g. level outside the data range
    map_xlabel = lift(anom_level, sst_level, anom_info, sst_info, anom_color, sst_color) do a, s, ai, si, ac, sc
        explorer_core.contour_xlabel(((explorer_core.NAME_ANOM_MONTHLY, a, ac, ai), ("SST", s, sc, si)))
    end

    top = GridLayout(fig[1, 1:2]; tellwidth = false, tellheight = false, halign = :left)   # map | colorbar (top left)
    ax_map = Axis(top[1, 1]; title = map_obs.title,
        xlabel = map_xlabel, xlabelsize = 12, ylabel = "latitude", aspect = DataAspect())
    cmap = Observable{Any}(:curl)
    map!((d, c) -> c === :default ? d : c, cmap, map_obs.default_colormap, map_obs.cmap_choice)
    z_plot = lift((z, s) -> explorer_core.to_display_order(z, s[1]), map_obs.z, frame_state)   # follows the column order, so a new centre redraws it in place
    hm = heatmap!(ax_map, map_lon_obs, map_lat, z_plot;
        colorrange = map_obs.colorrange, colormap = cmap, nan_color = :gray80)
    explorer_makie.add_geo_frame!(ax_map)   # ticks (45° / 10°, labels wrapped to -180...180) and grid lines at the ticks
    # Contour overlays: one fixed-colour line plot each (never swapped), fed by observables. The data starts as an
    # all-NaN grid and the plots start hidden; they are filled only when a level is entered.
    ov = explorer_makie.add_contour_overlays!(ax_map, map_lon_obs, map_lat, ((:anom, anom_color), (:sst, sst_color)))
    # Controls: one compact column in the top right cell, in eight groups stacked as rows (Data, Time, Locations,
    # Display, Analysis, Export, Details, Activity), each a small header bar and then (label | widget) lines. The vertical day slider sits at the
    # right edge of the time series (bottom left). Everything lives in the figure (no Pluto @bind), so using a control
    # never reruns a notebook cell.
    fs, hgt = 10, 18
    # One width for the whole column: the header bars and the Locations and Export rows are PANEL_W wide, the labels take LABEL_W and every menu and text box starts at the same
    # x (left aligned) and is WIDGET_W wide (the longest menu entry, "Monthly-climatology anomaly", is about 133 px at this font size).
    PANEL_W, LABEL_W, WIDGET_W = 260, 92, 160
    PAUSE_LABEL = "Pause"             # not "⏸ Pause": Makie's fonts have no ⏸ and drawing it raises an error (▶ is fine)
    controls = GridLayout(fig[1, 1:3]; tellwidth = false, tellheight = false, valign = :top, halign = :right)   # top right, over the width of the density column and beyond
    group_grids = GridLayout[]
    GROUP_NAMES = ("Data", "Time", "Locations", "Display", "Analysis", "Export", "Details", "Activity")   # Details and Activity stay the last two
    group_btns = Makie.Button[]
    function control_group(i, name)      # -> the grid for the (label | widget | extra) lines of group `i`
        g = GridLayout(controls[i, 1]; halign = :left, tellwidth = true)
        push!(group_btns, Makie.Button(g[1, 1]; label = "▸ " * name, fontsize = fs, height = 16, width = PANEL_W,
            padding = (4, 2, 0, 0), halign = :left))
        body = GridLayout(g[2, 1]; halign = :left)
        colsize!(body, 1, Fixed(LABEL_W))
        push!(group_grids, g)
        return body
    end
    bodies = [control_group(i, n) for (i, n) in enumerate(GROUP_NAMES)]   # the (label | widget | extra) grid of every group, in order; the accordion loops run over these
    g_data, g_time, g_sel, g_disp, g_ana, g_exp, g_det, g_act = bodies    # names for the groups that the code below fills
    # What is where: Data = Field, Map, Shows, Time series (the choices of what is shown and where it is read from); Time = the Dates range and the running mean, then the
    # animation (Play, Cycle, Speed); Locations = point, polygon and the location box (g_sel); Display = Colormap, Central longitude, Marks; Analysis = marine
    # extremes, Classify and the two contour levels.

    ndays = length(oisst_dates)
    start_day = oisst_adapter.mod.start_index(oisst_adapter.data)   # the last Zarr day when the store opened, else the newest day
    # Vertical date slider (narrow column at the right edge of the time series): the oldest date at the bottom, the newest at the
    # top. ▲ ▼ step one day.
    slider_grid = GridLayout(fig[2, 2]; tellheight = false)
    next_btn = Makie.Button(slider_grid[2, 1]; label = "▲", fontsize = fs, height = 20, width = 28, padding = (2, 2, 2, 2))
    day_slider = Makie.Slider(slider_grid[3, 1]; range = 1:ndays, startvalue = start_day, horizontal = false, linewidth = 14,
        update_while_dragging = false)   # `value` (the committed day) changes on release; `selected_index` follows the drag
    prev_btn = Makie.Button(slider_grid[4, 1]; label = "▼", fontsize = fs, height = 20, width = 28, padding = (2, 2, 2, 2))
    # `selected_index` counts positions in the slider's range; with a restricted date range it is not the day
    # number, so the day shown while dragging is range[selected_index].
    day_live = lift((i, r) -> r[clamp(i, 1, length(r))], day_slider.selected_index, day_slider.range)
    # End labels: the first and last date the slider covers (they follow the "Dates" range).
    slider_end(r, f) = string(oisst_dates[f(r)])
    Label(slider_grid[1, 1], lift(r -> "newest\n" * slider_end(r, last), day_slider.range); fontsize = 9, halign = :center, justification = :center)
    Label(slider_grid[5, 1], lift(r -> slider_end(r, first) * "\noldest", day_slider.range); fontsize = 9, halign = :center, justification = :center)
    rowgap!(slider_grid, 4)
    on(_ -> set_close_to!(day_slider, day_slider.value[] - 1), prev_btn.clicks)
    on(_ -> set_close_to!(day_slider, day_slider.value[] + 1), next_btn.clicks)
    Label(g_data[1, 1], "Field:"; fontsize = fs, halign = :right)
    var_menu = Menu(g_data[1, 2]; fontsize = fs, height = hgt, width = WIDGET_W, halign = :left, textpadding = (4, 4, 2, 2),
        dropdown_arrow_size = 8, default = 1,   # (label, value) tuples: the menu's selection stays the internal variable name
        options = [(explorer_core.NAME_ANOM_MONTHLY, "anom_recompute"), (explorer_core.NAME_ANOM_PROVIDED, "anom"), (explorer_core.NAME_SST, "sst")])
    Label(g_disp[1, 1], "Colormap:"; fontsize = fs, halign = :right)
    cmap_menu = Menu(g_disp[1, 2]; fontsize = fs, height = hgt, width = WIDGET_W, halign = :left, textpadding = (4, 4, 2, 2),
        dropdown_arrow_size = 8, prompt = "default",
        options = [:default, :viridis, :inferno, :magma, :plasma, :turbo, :thermal, :balance, :curl, :RdBu])
    on(cmap_menu.selection) do s
        map_obs.cmap_choice[] = s isa Pair ? last(s) : s   # plain names; unwrap a pair just in case
    end
    # Centre of the map: the longitude (degE) in the middle of the 360 degrees shown, typed like the date range or the location: a value, then Enter (or a click elsewhere).
    # Empty = the default. The text is always the wrapped value (-160, 20, 180), whatever was typed. Changing it is `set_centre!` (below), which moves
    # everything drawn on the map.
    Label(g_disp[2, 1], "Central longitude:"; fontsize = fs, halign = :right)
    centre_text(c) = _num_frame(explorer_core.wrap180(c))
    centre_box = Textbox(g_disp[2, 2]; width = WIDGET_W, halign = :left, height = 18, fontsize = fs, textpadding = (6, 6, 4, 4), placeholder = "longitude °E",
        stored_string = centre_text(centre), displayed_string = centre_text(centre))
    syncing_centre = Ref(false)
    function set_centre_text!(c)    # stored and displayed must match (else the text is drawn in the placeholder grey)
        syncing_centre[] = true
        centre_box.displayed_string[] = centre_text(c)
        centre_box.stored_string[] = centre_text(c)
        syncing_centre[] = false
    end
    # Animation: play the days on the map and the date rule, one frame after another, from the committed day to the last day of the "Dates" range
    # (under the Zarr source: the last day the store covers; the newest files exist only as NetCDF). With Cycle on (the default) it goes back to the first day
    # at the end and keeps playing until Stop; with it off it stops there. Each
    # frame is the same step as the ▲ button (set_close_to! on the date slider), so the map, the contours, the cursor and the rule follow exactly as they do
    # for a click, and nothing else changes (the series is the full record). One task steps the slider, waits what is left of 1/fps, and re-reads the
    # speed box every frame (a new speed applies at once). It ends at the last day (unless Cycle is on), at Stop, or when a frame does not show the day asked for (the end of the
    # Zarr store, a refused field): the Activity says which. ▶ at the last day starts again from the first day of the range.
    Label(g_time[5, 1], "Play:"; fontsize = fs, halign = :right)
    play_btn = Makie.Button(g_time[5, 2]; label = "▶ Play", fontsize = fs, height = hgt, width = 90, padding = (2, 2, 2, 2), halign = :left)
    Label(g_time[6, 1], "Cycle:"; fontsize = fs, halign = :right)
    cycle_toggle = Toggle(g_time[6, 2]; active = true, height = 14, width = 28, halign = :left)   # at the last day, go back to the first and keep playing
    Label(g_time[7, 1], "Speed:"; fontsize = fs, halign = :right)   # "frames per second, days per frame"
    speed_box = Textbox(g_time[7, 2]; width = WIDGET_W, halign = :left, height = 18, fontsize = fs, textpadding = (6, 6, 4, 4), placeholder = "fps, $(words.many)/frame",
        stored_string = explorer_core.PLAY_DEFAULT_TEXT, displayed_string = explorer_core.PLAY_DEFAULT_TEXT)
    playing = Observable(false)
    play_speed = Observable((fps = 5.0, step = 1))                  # what the speed box says now (always a valid pair)
    # The two numbers in words, under the box: what is in use ("5 fps, 1 day per frame"), so a typed "10, 7" is never a guess.
    # Marks: the selected point, its 10° box and the polygon on the map. Off hides them (also in the PNGs); while a drawing mode is on the polygon and the
    # proposed point stay visible, so nobody draws blind.
    Label(g_disp[3, 1], "Marks:"; fontsize = fs, halign = :right)
    marks_toggle = Toggle(g_disp[3, 2]; active = true, height = 14, width = 28, halign = :left)
    marks_on = marks_toggle.active
    speed_hint = Label(g_time[8, 2], lift(s -> explorer_core.play_speed_text(s.fps, s.step; words = words), play_speed); fontsize = 9, halign = :left, color = :gray40, tellwidth = false)
    play_epoch = Ref(0)                                             # counts starts, so a task that was stopped cannot go on
    syncing_speed = Ref(false)
    speed_text(s) = string(_num_frame(s.fps), ", ", s.step)
    function set_speed_text!(str)   # stored and displayed must match (else the text is drawn in the placeholder grey)
        syncing_speed[] = true
        speed_box.displayed_string[] = str
        speed_box.stored_string[] = str
        syncing_speed[] = false
    end
    function apply_speed!(txt)       # a bad text changes nothing, says why, and the box goes back to the speed in use
        r = explorer_core.parse_play_speed(txt; words = words)
        if r.kind === :ok
            play_speed[] = (fps = r.fps, step = r.step)
        else
            notice!(:warning, r.message)
        end
        set_speed_text!(speed_text(play_speed[]))
        return nothing
    end
    on(speed_box.stored_string) do txt
        (syncing_speed[] || txt === nothing) || apply_speed!(txt)
    end
    explorer_makie.commit_on_blur!(fig, speed_box, apply_speed!)    # Enter or leaving the box applies it; Escape cancels
    function play_bounds()           # the first and the last day the animation runs over, as day indices
        r = day_slider.range[]
        lo, hi = first(r), last(r)
        cl = oisst_adapter.mod.zarr_clamp(oisst_adapter.data, hi, sel_variable[], map_source[])   # beyond the Zarr store: the last Zarr day is the end
        cut = cl !== nothing && cl.index in r
        cut && (hi = cl.index)
        return lo, hi, cut
    end
    finish_text(hi, cut) = "Animation finished at $(oisst_dates[hi])" * (cut ? " (the Zarr store ends there; choose NetCDF files for later dates)" : "")
    export_busy = Ref(false)         # true while an export runs (the MP4 steps the day slider, so Play must not run then)
    resumable = Ref(false)           # true after a Pause in the middle of the range: the button then says Resume
    on(playing) do p
        play_btn.label[] = p ? PAUSE_LABEL : resumable[] ? "▶ Resume" : "▶ Play"
        play_btn.buttoncolor[] = p ? RGBf(0.8, 1.0, 0.8) : RGBf(0.94, 0.94, 0.94)
    end
    function stop_play!(why = "")
        playing[] || return nothing
        resumable[] = isempty(why)
        playing[] = false
        isempty(why) && log_activity!(:info, "Animation paused at $(oisst_dates[day_slider.value[]])")
        return nothing
    end
    function start_play!()
        if playing[]
            return nothing
        end
        if export_busy[]
            notice!(:refusal, "Animation: an export is running, wait for it to end.")
            return nothing
        end
        lo, hi, _ = play_bounds()
        if lo >= hi
            notice!(:refusal, "Animation: fewer than two $(words.many) to play ($(oisst_dates[lo]) to $(oisst_dates[hi])).")
            return nothing
        end
        day_slider.value[] >= hi && set_close_to!(day_slider, lo)   # at the end: start from the first day of the range
        play_epoch[] += 1; epoch = play_epoch[]
        was_paused = resumable[]
        resumable[] = false; playing[] = true
        log_activity!(:info, "Animation $(was_paused ? "resumed" : "started") at $(oisst_dates[day_slider.value[]]): $(explorer_core.play_speed_text(play_speed[].fps, play_speed[].step; words = words))")
        @async try
            while playing[] && play_epoch[] == epoch
                t0 = time()
                fps, step = play_speed[].fps, play_speed[].step
                lo, hi, cut = play_bounds()
                a, target = explorer_core.play_next(day_slider.value[], step, lo:hi)
                if a === :finished
                    if cycle_toggle.active[] && lo < hi
                        target = lo        # back to the first day (logged once per run: the same message in a row is not repeated)
                        log_activity!(:info, "Animation cycles back to $(oisst_dates[lo])"; dedupe = true)
                    else
                        resumable[] = false; playing[] = false
                        log_activity!(:info, finish_text(day_slider.value[], cut))
                        break
                    end
                end
                set_close_to!(day_slider, target)   # commits the day and loads its map in this call
                shown = map_shown[].date
                if day_slider.value[] != target || shown != oisst_dates[day_slider.value[]]
                    why = map_status[]          # the clamp or the refusal message of that frame
                    resumable[] = false; playing[] = false
                    log_activity!(:warning, "Animation stopped at $(shown === nothing ? "no map" : shown)" * (isempty(why) ? "" : ": " * why))
                    break
                end
                sleep(max(0.0, 1 / fps - (time() - t0)))
            end
        catch e
            resumable[] = false; playing[] = false
            notice!(:warning, "Animation stopped: " * first(sprint(showerror, e), 150))
        end
        return nothing
    end
    on(_ -> (playing[] ? stop_play!() : start_play!()), play_btn.clicks)   # one button: Play, then Pause, then Resume (no reset; a new Play at the last day starts again)

    # Two day observables. `day_live` (the day under the handle) follows the slider while it is dragged (date label and time-series date rule,
    # cheap). `day_commit` changes only when the day is committed: on release after a drag, or at once for a click
    # on the track, the ◀ ▶ buttons and set_close_to! (the slider has update_while_dragging = false). The map
    # and the contour overlays follow `day_commit`, so no file is read while the user is still choosing.
    day_commit = day_slider.value
    # Reads the committed day from the daily file (or the Zarr store) and pushes it into the existing heatmap.
    sel_variable = Observable("anom_recompute")
    on(var_menu.selection) do s
        sel_variable[] = s isa Pair ? last(s) : s
    end
    # Map source: Zarr (native store, same 0.25° values as the files) or the daily NetCDF files. The source is strict: Zarr means the Zarr
    # store only and NetCDF the files only, there is no silent fallback. Zarr holds the absolute SST only, so "anom_recompute" is SST minus the monthly
    # climatology file (the same arithmetic as SST_FILES.read_map); the provided "anom" field (OISST anomaly (provided)) is only in the NetCDF files,
    # and a day after the end of the Zarr store has no Zarr map. Under Zarr, a day after the end of the store moves the slider (and so the cursor) to the last
    # Zarr day and loads that map (oisst_adapter.zarr_clamp), so the map, the cursor and the slider always agree. Any other request the selected source cannot
    # serve is refused (oisst_adapter.map_check): the map, its title and the contours stay as they are, the status line says why and Activity gets one entry per
    # refusal reason.
    map_sources = oisst_adapter.mod.map_sources(oisst_adapter.data)     # [:zarr, :files] (Zarr is the default), or [:files] without a Zarr store
    map_source = Observable{Symbol}(first(map_sources))
    refusal = Ref{Union{Nothing,Symbol}}(nothing)   # the reason of the refusal in force (explorer_core.refusal_transition): one Activity entry per reason, not one per date
    refusal_msg = Ref("")
    clamp_text = Ref("")                            # the status message of the last clamp: it goes away with the next map that loads, like a refusal message
    read_error_msg = Ref("")                        # the status message of the last failed map read: it goes away with the next map that loads
    clamping = Ref(false)                          # true while load_day! moves the slider to the last Zarr day (the move calls load_day! again, which must not clamp again)
    map_loaded = Observable{Any}(nothing)           # (day index, source) of the map on screen, set only after that map loaded: the contours follow it, so map and contours show the same day
    function load_day!(i, variable, source)
        if clamping[] && map_shown[] == (date = oisst_dates[i], variable = variable) && map_used[] === source
            refusal[] = explorer_core.refusal_transition(refusal[], nothing)[2]   # the map asked for is already on screen (a clamp back to the last Zarr day): no second read
            return nothing
        end
        cl = clamping[] ? nothing : oisst_adapter.mod.zarr_clamp(oisst_adapter.data, i, variable, source)
        if cl !== nothing && cl.index in day_slider.range[]   # a "Dates" range without the last Zarr day cannot be clamped into: refuse below, move nothing
            clamping[] = true
            try
                set_close_to!(day_slider, cl.index)   # slider and cursor together (day_live follows); the slider commits that day, which loads its map (a nested call)
            finally
                clamping[] = false
            end
            if map_shown[].date == oisst_dates[cl.index]   # the nested call loaded it; otherwise leave the message it wrote (a read error)
                map_status[] = cl.message; clamp_text[] = cl.message
                log_activity!(:info, cl.message; dedupe = true)
            end
            return nothing
        end
        c = oisst_adapter.mod.map_check(oisst_adapter.data, i, variable, source)
        if !c.ok   # refused: map, title and contours stay; the status line follows each request, Activity hears of a reason once
            map_status[] = c.message; refusal_msg[] = c.message
            logit, refusal[] = explorer_core.refusal_transition(refusal[], c.reason)
            logit && log_activity!(:refusal, c.message)
            return nothing
        end
        loaded = false
        try
            r = oisst_adapter.mod.map_field(oisst_adapter.data, i, variable, source)   # the OISST-specific read (oisst_adapter.jl)
            map_obs.colorrange[] = r.colorrange
            map_obs.default_colormap[] = r.colormap   # a colormap menu choice still takes precedence
            map_obs.units[] = "degC"
            map_obs.title[] = explorer_core.map_title(variable, oisst_dates[i])   # quantity and day; the source and definition are in Details
            map_used[] = r.used
            map_shown[] = (date = oisst_dates[i], variable = variable)
            map_obs.z[] = r.field   # last: data arrives with its range
            refusal[] = explorer_core.refusal_transition(refusal[], nothing)[2]   # a loaded map ends the refusal state
            (map_status[] == refusal_msg[] || map_status[] == clamp_text[] || map_status[] == read_error_msg[]) && (map_status[] = "")   # a refusal, clamp or read-error message goes away with the map that replaces it
            loaded = true
        catch e   # a real read error (the only warning left): the map on screen stays, and so do the contours
            read_error_msg[] = "Could not read $(oisst_dates[i]) ($(variable)) from $(source === :zarr ? "the Zarr store" : "the NetCDF files"): " * first(sprint(showerror, e), 150)
            notice!(:warning, read_error_msg[]; dedupe = true)
        end
        loaded && (map_loaded[] = (i, source))   # outside the try: a contour problem is reported as one, not as a failed map
        return nothing
    end
    onany(load_day!, day_commit, sel_variable, map_source)

    # Contour overlays. Only the fields of the active overlays are read (Off = nothing loaded, nothing drawn). A
    # field is read through the same map_field as the base map (same strict source), then kept in a small cache so changing
    # the level, or revisiting a day, does not read it again. The contours follow the base map (`map_loaded`, set by load_day! only after that map
    # loaded): the map and the contours always show the same day and source. A refused or failed map load changes neither; a level can still change.
    overlay_fields = explorer_makie.OverlayFields((:anom, :sst); maxfields = 8)   # 8 fields x 4 MB at most
    function overlay_field(kind, (i, source))      # the OISST-specific part: one overlay field, read like the base map
        variable = kind === :anom ? "anom_recompute" : "sst"   # both are allowed under Zarr; map_field never reads the other source
        z_display(oisst_adapter.mod.map_field(oisst_adapter.data, i, variable, source).field)   # plotted in display order
    end
    function update_overlays!(_...)
        map_loaded[] === nothing && return nothing   # no map yet: nothing to draw contours on
        i, src = map_loaded[]
        for (o, level, info) in ((ov[1], anom_level[], anom_info), (ov[2], sst_level[], sst_info))
            err = explorer_makie.update_overlay!(overlay_fields, o, level, info, (i, src), overlay_field)
            err === nothing ||
                notice!(:warning, "Contour field for $(oisst_dates[i]) could not be read: " * first(sprint(showerror, err), 150); dedupe = true)
        end
        return nothing
    end
    onany(update_overlays!, map_loaded, anom_level, sst_level)
    cbar = Colorbar(top[1, 2], hm; label = map_obs.units, size = 12)   # 25% narrower than the default 16
    limits!(ax_map, frame_edges()..., -90, 90)
    # The plain wheel must not zoom: zoom needs Ctrl or Cmd (right-click without moving resets the map view).
    zoom_keys = Makie.Keyboard.left_control | Makie.Keyboard.right_control | Makie.Keyboard.left_super | Makie.Keyboard.right_super
    ax_map.zoombutton = zoom_keys
    lines!(ax_map, box_xy; color = :black, linewidth = 2, visible = marks_on, inspectable = false)
    # Two-layer marker, readable on every colormap: a black disc under a white one with a black ring around it.
    scatter!(ax_map, req_xy; marker = :circle, color = :black, markersize = 15, visible = marks_on, inspectable = false)
    scatter!(ax_map, req_xy; marker = :circle, color = :white, markersize = 8, visible = marks_on, inspectable = false)

    # Time axis ticks: explorer_core.year_ticks (whole years, 5 years apart at most); a view of a few weeks or months holds fewer than 3 of them, then Makie's own ticks are used.
    function series_xticks(a, b)
        t = explorer_core.year_ticks(a, b)
        return length(t[1]) >= 3 ? t : Makie.get_ticks(LinearTicks(5), identity, Makie.automatic, a, b)
    end
    series_ylabel = Observable(ANOM_YLABEL)
    series_ylabel_r = Observable("")
    # Two axes share the one time-series panel (same grid cell, linked x): `ax_sst` (underneath, right-hand
    # y axis) only carries the absolute SST in the "Anomaly + SST" mode; `ax_ts` (on top, transparent) carries
    # the primary series, the zero line and the selected-date rule, and receives the mouse. Neither is ever
    # rebuilt when the display mode changes: only data, visibility and labels are updated.
    # The y label of the series panel: `series_ylabel` is the text with its two rows (what the panel shows); it is drawn on one line at the largest font size that fits the
    # height of the panel (explorer_core.ylabel_fit), and on two rows only when no size from 16 down to 10 fits. It follows the panel when its height changes.
    ts_height = Observable(0.0)                       # the height of the series panel in pixels, set once the axis exists (below)
    ylabel_both = lift((t, h) -> explorer_core.ylabel_fit(t, h), series_ylabel, ts_height)
    ylabel_text = lift(f -> f.text, ylabel_both); ylabel_size = lift(f -> f.fontsize, ylabel_both)
    ax_sst = Axis(fig[2, 1]; yaxisposition = :right, ylabel = series_ylabel_r, ylabelsize = 10,
        yticklabelsize = 10, ygridvisible = false, xgridvisible = false)
    hidexdecorations!(ax_sst); hidespines!(ax_sst)
    ax_ts = Axis(fig[2, 1];   # below the map, left of the date slider
         title = series_title, xlabel = "year", ylabel = ylabel_text, ylabelsize = ylabel_size, backgroundcolor = :transparent,
         xticks = series_xticks)   # a tick every 1, 2 or 5 years (never more than 5 years apart); Makie's own ticks for a view too short for that
    on(vp -> (h = Float64(vp.widths[2]) - 8; ts_height[] == h || (ts_height[] = h)), ax_ts.scene.viewport; update = true)   # 8 px of margin; only a change is passed on
    linkxaxes!(ax_ts, ax_sst)
    # Probability-density panel (bottom right): the estimated density of the raw daily values of the series on screen, over
    # the plotted date range, drawn horizontally. Its value axis is the time series' (linked), so the value ranges line up and
    # the tick labels are not repeated. It is filled in place by `update_density!` (never rebuilt) and takes no mouse input.
    # In the "Anomaly + SST" mode there are two panels side by side, each on the value axis of its own series (the anomaly on the
    # left axis, the SST on the right one), so each has its own scale; in the other modes the second one is collapsed.
    density_title_obs = Observable("Density")
    density_title2_obs = Observable("")
    g_pdf = GridLayout(fig[2, 3])
    ax_pdf = Axis(g_pdf[1, 1]; title = density_title_obs, titlesize = 11, xlabel = "density (1/degC)", xlabelsize = 9,
        xticklabelsize = 9, xticks = LinearTicks(3))
    ax_pdf2 = Axis(g_pdf[1, 2]; title = density_title2_obs, titlesize = 11, xlabel = "density (1/degC)", xlabelsize = 9,
        xticklabelsize = 9, xticks = LinearTicks(3))
    linkyaxes!(ax_ts, ax_pdf); linkyaxes!(ax_sst, ax_pdf2)
    for ax in (ax_pdf, ax_pdf2)
        hideydecorations!(ax; grid = false)
        for k in (:rectanglezoom, :scrollzoom, :dragpan, :limitreset); deregister_interaction!(ax, k); end
    end
    function density_panel!(ax)   # the observables of one panel and its plots (filled in place by `fill_density!`)
        d = (neutral = Observable(Point2f[]),   # the whole density as one grey area (no classes), or
             blue = Observable(Point2f[]),      # its blue part (days below the threshold) ...
             red = Observable(Point2f[]),       # ... and its red part (days at or above it), stacked on the blue one
             total = Observable(Point2f[]),     # the outline of the whole density, always drawn
             classed = Observable(false), unclassed = Observable(true),   # which of the two drawings is visible
             note = Observable(""))             # what is plotted, smoothing, dates, number of days, red share: small text inside the panel
        # visible only with an outline to draw: CairoMakie fails on a visible polygon without points (the collapsed second panel is never filled)
        poly!(ax, d.neutral; color = (:gray50, 0.45), visible = lift((on, pts) -> on && !isempty(pts), d.unclassed, d.neutral))
        poly!(ax, d.blue; color = (:blue, 0.45), visible = lift((on, pts) -> on && !isempty(pts), d.classed, d.blue))
        poly!(ax, d.red; color = (:red, 0.45), visible = lift((on, pts) -> on && !isempty(pts), d.classed, d.red))
        lines!(ax, d.total; color = :black, linewidth = 1)
        # the note sits at the top right of the panel, where the density is smallest
        note_pos = lift(vp -> Point2f(vp.widths[1] - 5, vp.widths[2] - 4), ax.scene.viewport)
        text!(ax.scene, note_pos; text = d.note, fontsize = 8, color = :black, align = (:right, :top), justification = :right,
            space = :pixel, inspectable = false)
        return d
    end
    pdf1 = density_panel!(ax_pdf); pdf2 = density_panel!(ax_pdf2)
    # The second panel is shown in the combined mode only: collapsed, it has no width, no decoration and no hit area.
    PDF_W, PDF_W2 = 160, 250          # column width of the density area: one panel, two panels
    density_two = Ref(false)
    fit_map_row_hook = Ref{Any}(nothing)   # set to `fit_map_row!` once the layout is final (below); the density panels widen column 3
    function show_pdf2!(on)
        explorer_makie.set_block_visible!(ax_pdf2, on)
        ax_pdf2.titlevisible = on; ax_pdf2.xlabelvisible = on; ax_pdf2.xticklabelsvisible = on; ax_pdf2.xticksvisible = on
        colsize!(g_pdf, 2, on ? Relative(0.5) : Fixed(0)); colgap!(g_pdf, 1, on ? 6 : 0)
        colsize!(fig.layout, 3, Fixed(on ? PDF_W2 : PDF_W)); density_two[] = on
        return nothing
    end
    show_pdf2!(false)
    ax_ts.zoombutton = zoom_keys; ax_sst.zoombutton = zoom_keys
    # Right axis decorations are shown only while the SST is plotted on it.
    ax_sst.ylabelvisible = false; ax_sst.yticklabelsvisible = false; ax_sst.yticksvisible = false
    # Series plotted like SST_plots.MHW in sst_anomaly_notebook.jl: one line, red where the anomaly
    # (sst - clim) is >= the day-of-year 90th percentile (ts.high), blue elsewhere.
    # `raw_series` holds the unsmoothed series of the selected location: `sst` (absolute), and, when the
    # climatology could be computed, `an` (anomaly) and `high` (daily 90th-percentile threshold of the
    # anomaly). The plotted lines and their colours are derived from it, so changing the running mean,
    # the display mode or the classification never re-reads any data.
    raw_series = Observable((tx = Float64[], sst = Float64[], an = Float64[], high = Float64[]))
    ext_label = Observable("Marine extremes:")
    Label(g_ana[1, 1], ext_label; fontsize = fs, halign = :right)
    extremes_on = Toggle(g_ana[1, 2]; active = true, height = 14, width = 28, halign = :left)
    # How the red/blue colouring classifies a day: each day on its own, or the running-mean series.
    Label(g_ana[2, 1], "Classify:"; fontsize = fs, halign = :right)
    class_menu = Menu(g_ana[2, 2]; fontsize = fs, height = hgt, width = WIDGET_W, halign = :left, textpadding = (4, 4, 2, 2),
        dropdown_arrow_size = 8, default = 1, options = [("Daily values", :raw), ("Smoothed series", :smooth)])
    classify = Observable{Symbol}(:raw)
    on(class_menu.selection) do sel
        s = sel isa Pair ? last(sel) : sel
        s === nothing || (classify[] = Symbol(s))
    end
    # (the Location box and the Polygon series button sit in column 3 of the selection tools' grid, created below)
    Label(g_data[3, 1], "Shows:"; fontsize = fs, halign = :right)
    mode_menu = Menu(g_data[3, 2]; fontsize = fs, height = hgt, width = WIDGET_W, halign = :left, textpadding = (4, 4, 2, 2),
        dropdown_arrow_size = 8, default = 1,
        options = [("Daily anomaly", :anom), ("SST", :sst), ("Anomaly + SST", :both)])
    series_mode = Observable{Symbol}(:anom)   # requested; what is actually drawn can fall back to :sst
    on(mode_menu.selection) do sel
        s = sel isa Pair ? last(sel) : sel
        s === nothing || (series_mode[] = Symbol(s))
    end
    Label(g_time[3, 1], "Running mean:"; fontsize = fs, halign = :right)
    nday_menu = Menu(g_time[3, 2]; fontsize = fs, height = hgt, width = WIDGET_W, halign = :left, textpadding = (4, 4, 2, 2),
        dropdown_arrow_size = 8, default = 1,
        options = [("off ($(words.adjective) values)", 1), ("120 $(words.many)", 120), ("1 year", 365), ("2 years", 730),
                   ("3 years", 1095), ("4 years", 1460), ("5 years", 1825), ("10 years", 3650)])   # (label, value) tuples; a Pair would print as "label" => value
    nday = Observable(1)
    on(nday_menu.selection) do sel
        n = sel isa Pair ? last(sel) : sel
        n === nothing || (nday[] = Int(n))
    end
    # Date range of the time series and of the day slider ("Dates:"). Empty = the full record. Accepts
    # "2010, 2020", "2015-06, 2016-05" or "2015-06-01, 2016-05-31" (a bare year or month covers the whole period).
    # The series is plotted for these dates only, the y range fits what is visible, and the day slider is limited to
    # the same days (the map follows the slider as before).
    view_range = Observable{Union{Nothing,Tuple{Date,Date}}}(nothing)
    Label(g_time[1, 1:2], "Series range"; fontsize = 9, halign = :left, color = :gray40, tellwidth = false)   # sub-headings of the Time group
    Label(g_time[4, 1:2], "Animation"; fontsize = 9, halign = :left, color = :gray40, tellwidth = false)
    Label(g_time[2, 1], "Dates:"; fontsize = fs, halign = :right)
    range_box = Textbox(g_time[2, 2]; width = WIDGET_W, halign = :left, height = 18, fontsize = fs, textpadding = (6, 6, 4, 4),
        placeholder = "full record")
    syncing_range = Ref(false)
    range_ok = Ref("")              # the text of the range in use: a bad text puts it back
    function set_range_text!(str)   # stored and displayed must match (else the text is drawn in the placeholder grey)
        range_ok[] = str
        syncing_range[] = true
        range_box.displayed_string[] = str
        range_box.stored_string[] = str
        syncing_range[] = false
    end
    function apply_range!(txt)
        r = explorer_core.resolve_range(txt, oisst_dates; words = words)   # the rules live in explorer_core.jl
        if r.kind === :full
            view_range[] = nothing
            day_slider.range[] = 1:ndays
            set_range_text!("")
        elseif r.kind === :range
            days = oisst_dates
            view_range[] = (days[r.lo], days[r.hi])
            day_slider.range[] = r.lo:r.hi      # the committed day moves to the nearest end if it falls outside
            set_range_text!("$(days[r.lo]), $(days[r.hi])")
        else
            notice!(:warning, r.message)
            set_range_text!(range_ok[])      # back to the last valid range
            return nothing
        end
        # A new range can lift the cause of a refusal (a day the Zarr store lacks) while the slider value stays put, so `day_commit` does not fire:
        # ask for the day on the slider again, so that slider, cursor and map agree (a clamp into the store, or the same refusal, written once)
        refusal[] === nothing || load_day!(day_commit[], sel_variable[], map_source[])
        return nothing
    end
    on(range_box.stored_string) do txt
        (syncing_range[] || txt === nothing) || apply_range!(txt)
    end
    explorer_makie.commit_on_blur!(fig, range_box, apply_range!)
    # Series source. Native = nearest 0.25° cell of the full-record Zarr store (absolute SST only);
    # box = the 10° box mean of the coarse table (anomaly and marine extremes available).
    series_sources = oisst_adapter.mod.point_series_sources(oisst_adapter.data)   # [:native, :box], or [:box] without a Zarr store
    Label(g_data[4, 1], "Time series:"; fontsize = fs, halign = :right)
    series_menu = Menu(g_data[4, 2]; fontsize = fs, height = hgt, width = WIDGET_W, halign = :left, textpadding = (4, 4, 2, 2),
        dropdown_arrow_size = 8, default = 1,   # option 1 = native when the Zarr store opened, else the 10° box
        options = [(s === :native ? "Native 0.25° cell" : "10° box mean", s) for s in series_sources])
    # Must start with the same source as the menu's first option (the menu listener only fires on later changes).
    series_source = Observable{Symbol}(first(series_sources))
    on(series_menu.selection) do sel
        s = sel isa Pair ? last(sel) : sel
        s === nothing || (series_source[] = Symbol(s))
    end
    # Map source (same rule: Zarr first and the start-up default when the store opened, else the NetCDF files).
    Label(g_data[2, 1], "Map:"; fontsize = fs, halign = :right)
    map_menu = Menu(g_data[2, 2]; fontsize = fs, height = hgt, width = WIDGET_W, halign = :left, textpadding = (4, 4, 2, 2),
        dropdown_arrow_size = 8, default = 1,
        options = [(s === :zarr ? "Zarr store" : "NetCDF files", s) for s in map_sources])
    on(map_menu.selection) do sel
        s = sel isa Pair ? last(sel) : sel
        s === nothing || (map_source[] = Symbol(s))
    end
    on(map_source) do s
        log_activity!(:info, "Map: " * (s === :zarr ? "Zarr store" : "NetCDF files"))
    end
    # centred running mean over n days; the window shrinks at the two ends; missing (NaN) values are skipped
    function runmean(v, n)
        n <= 1 && return Float64.(v)
        h = n ÷ 2; N = length(v)
        x = Float64.(v); ok = .!isnan.(x)
        c = [0.0; cumsum(ifelse.(ok, x, 0.0))]
        k = [0; cumsum(ok)]
        [(hi = min(N, i + n - 1 - h); lo = max(1, i - h); m = k[hi+1] - k[lo]; m == 0 ? NaN : (c[hi+1] - c[lo]) / m) for i in 1:N]
    end
    # y limits such that the plotted values fill the band [b0, b1] of the axis height (0 = bottom, 1 = top).
    # In "Anomaly + SST" the SST gets the upper band and the anomaly the lower one, so the two full curves
    # never overlap.
    function place_band!(ax, pts, b0, b1)
        y = [p[2] for p in pts if isfinite(p[2])]
        isempty(y) && return nothing
        lo, hi = extrema(y)
        S = max(hi - lo, eps(Float32)) / (b1 - b0)
        ylims!(ax, lo - b0 * S, lo - b0 * S + S)
        return nothing
    end
    xr(d) = decimal_year(d)      # decimal year, as used for the series x axis (one definition, shared with the series)
    series_both = Ref(false)                            # "Anomaly + SST" is what is drawn
    series_pts = Observable(Point2f[])
    series_col = Observable{Any}(Symbol[])   # always a per-point vector: WGL fails when switching between a vector and a single colour
    sst_pts = Observable(Point2f[])          # absolute SST on the right-hand axis ("Anomaly + SST" only)
    zero_visible = Observable(true)
    # The title (explorer_core.series_title: the quantity and its source) and the status are composed from what is actually displayed (set here) and
    # from what the series is (set by apply_point_series!). The place goes into the insert box (series_insert), so no label can describe a field that is not plotted.
    series_where = Observable("")
    series_tag = Observable("")      # file-name piece for the series on screen ("" = none), set with each series
    series_shown = Observable(:anom)  # what the series panel draws: :anom, :sst or :both
    series_kind = Ref(:none)          # what the raw series is: :native cell, 10° :box, :polygon mean, or :none (kept for the data export)
    selection_info = Ref{Any}(nothing)  # the location of the series: (requested, cell_centre) (kept for the data export)
    region_info = Ref{Any}(nothing)     # the polygon series' cells and the vertices it was made with (kept for the data export)
    series_ref = Observable("the location's own")   # whose calendar-day mean the anomaly is taken against (a cell, or the polygon mean)
    details_text = Observable("")    # the text of the Details panel (explorer_core.details_text), updated in place
    series_desc = Observable("")     # what the series panel draws and how it is made (refresh_series! writes it); shown in Details, no longer in the status line
    # Provenance line (explorer_core.provenance_text): which quantity the map and the series are, how each is made, where the
    # data come from. It follows the map on screen and the series on screen, so it can never describe something that is not plotted.
    provenance = Observable("")        # the full text (Details, the snapshot's meta); there is no one-line version under the figure any more
    clim_version = version
    series_kind_text() = series_kind[] === :native ? "native 0.25° cell" : series_kind[] === :box ? "10° box mean" :
                         series_kind[] === :polygon ? "mean of native cells in the polygon" : ""
    function update_provenance!(_...)
        sh = map_shown[]
        ser = series_kind_text()
        src = map_used[] === :zarr ? "Zarr store" : map_used[] === :files ? "NetCDF files" : ""
        provenance[] = explorer_core.provenance_text(; mode = string(oisst_source.mode), map_variable = sh.variable, map_source = src,
            map_date = sh.date, series = ser, series_shown = series_kind[] === :none ? nothing : series_shown[],
            version = isempty(clim_version) ? "" : "Climatology.jl v" * clim_version, centre = centre_obs[])
        return nothing
    end
    onany(update_provenance!, map_shown, series_shown, map_used, centre_obs)   # series_kind is set before series_shown on every series refresh
    # Fit both axes to the plotted (windowed) data and apply the date range on x. Used after every data or
    # display change and by a right-click on the series panel.
    function reset_series_view!()
        autolimits!(ax_ts)   # anomaly (~±2) and absolute SST (~10-30) need different y ranges; also follows the running mean
        autolimits!(ax_sst)
        if series_both[]   # SST in the upper part of the panel, anomaly in the lower part
            place_band!(ax_ts, series_pts[], 0.04, 0.46); place_band!(ax_sst, sst_pts[], 0.54, 0.96)
        end
        rng = view_range[]
        rng === nothing || xlims!(ax_ts, xr(rng[1]) - 0.5 / 365.25, xr(rng[2]) + 0.5 / 365.25)   # linked: ax_sst follows
        return nothing
    end
    # The density panel: the estimated density of the values the series panel draws (the running mean when one is chosen),
    # over the plotted dates, with the same per-day red / blue classes as the line. Written into existing observables;
    # the value axis follows the series'.
    function fill_density!(d, ax, b)
        d.classed[] = b.classed; d.unclassed[] = !b.classed
        z = zeros(length(b.y))
        d.neutral[] = Point2f.(explorer_core.band_outline(b.y, z, b.total))
        d.blue[] = b.classed ? Point2f.(explorer_core.band_outline(b.y, z, b.low)) : Point2f[]
        d.red[] = b.classed ? Point2f.(explorer_core.band_outline(b.y, b.low, b.total)) : Point2f[]
        d.total[] = Point2f[Point2f(x, y) for (x, y) in zip(b.total, b.y)]
        ax.limits[] = ((0.0, b.xmax > 0 ? 1.08 * b.xmax : 1.0), nothing)   # x only: the value axis stays the series' (a pinned y would be re-applied on a layout change)
        return nothing
    end
    # `vals2` (the SST in the combined mode) gets the second panel, with its own scale and no classes; `nothing` collapses it.
    function update_density!(vals, hot, shown, n, rng, tx, vals2 = nothing)
        b = explorer_core.density_bands(vals, hot)
        smooth_text = n > 1 ? "$n-$(words.one) running mean" : "$(words.adjective) values"
        range_text = rng !== nothing ? "$(rng[1]) to $(rng[2])" :
                     isempty(tx) ? "" : "full record $(floor(Int, first(tx)))–$(floor(Int, last(tx)))"
        both = vals2 !== nothing
        density_title_obs[] = explorer_core.density_title()
        pdf1.note[] = explorer_core.density_note(smooth_text, range_text, b.n;
            share = b.classed ? b.share_high : nothing, extra = explorer_core.series_quantity(shown === :both ? :anom : shown), words = words)
        fill_density!(pdf1, ax_pdf, b)
        if both
            b2 = explorer_core.density_bands(vals2)
            density_title2_obs[] = explorer_core.density_title()
            pdf2.note[] = explorer_core.density_note("", "", b2.n; extra = explorer_core.NAME_SST * "\n(right axis)", words = words)   # two lines: the panel is narrow
            fill_density!(pdf2, ax_pdf2, b2)
        end
        show_pdf2!(both); fit_map_row_hook[] === nothing || fit_map_row_hook[](fig.scene.viewport[])
        return nothing
    end
    function refresh_series!(r, n, mode, cls, show_ext, rng)
        # Running mean and classification use the whole record; only the plotted points are cut to the date range.
        mask = rng === nothing ? (:) : ((r.tx .>= xr(rng[1]) - 1e-6) .& (r.tx .<= xr(rng[2]) + 1e-6))
        have_an = !isempty(r.an) && length(r.an) == length(r.sst)
        shown = mode === :sst || !have_an ? :sst : mode   # :anom, :sst or :both; anomaly falls back to SST if unavailable
        series_shown[] = shown
        prim = shown === :sst ? r.sst : r.an
        series_pts[] = Point2f.(r.tx, runmean(prim, n))[mask]
        sst_pts[] = shown === :both ? Point2f.(r.tx, runmean(r.sst, n))[mask] : Point2f[]
        # Marine-extremes colouring follows the anomaly threshold whichever field is drawn (needs the climatology).
        hot = if show_ext && have_an && length(r.high) == length(r.sst) && !isempty(r.sst)   # per day: at or above the threshold?
            if cls === :smooth   # smoothed anomaly against the threshold smoothed with the same window
                [a >= h for (a, h) in zip(runmean(r.an, n), runmean(r.high, n))]
            else                 # each day on its own: unsmoothed anomaly against that day's threshold
                [a >= h for (a, h) in zip(r.an, r.high)]
            end
        else
            nothing
        end
        col = hot === nothing ? fill(:gray40, length(r.sst)) : [h ? :red : :blue for h in hot]
        series_col[] = col[mask]
        update_density!(runmean(prim, n)[mask], hot === nothing ? nothing : hot[mask], shown, n, rng, r.tx,
                        shown === :both ? runmean(r.sst, n)[mask] : nothing)
        zero_visible[] = shown !== :sst
        series_ylabel[] = shown === :sst ? SST_YLABEL : ANOM_YLABEL
        series_ylabel_r[] = SST_YLABEL_R
        both = shown === :both
        ax_sst.ylabelvisible = both; ax_sst.yticklabelsvisible = both; ax_sst.yticksvisible = both
        ax_sst.rightspinevisible = both
        if !isempty(r.tx)   # empty = nothing selectable (land, read error): apply_point_series! already wrote title and status
            series_title[] = explorer_core.series_title(shown, series_kind[])   # the quantity and, in brackets, its source; the place is in the insert
            smooth = n > 1 ? " ($n-$(words.one) running mean)" : ""
            kind = shown === :anom ? explorer_core.NAME_ANOM_DAILY : shown === :sst ? explorer_core.NAME_SST :
                   "$(explorer_core.NAME_ANOM_DAILY) and $(lowercase(explorer_core.NAME_SST))"
            miss = isempty(r.sst) ? 0 : count(isnan, r.sst[mask])
            fallback = mode !== :sst && !have_an ? "Anomaly could not be computed here, so SST is shown." : ""
            # Short: quantity, place, running mean, missing days. The marine-extremes definition is in docs/src/OISST_explorer.md; the source and the date range are their own Details lines.
            series_desc[] = kind * (isempty(series_where[]) ? "" : ", " * series_where[]) * smooth * explorer_core.missing_days_text(miss; words = words) * "." *
                (isempty(fallback) ? "" : " " * fallback)
            isempty(fallback) ? (map_status[] = "") : notice!(:warning, fallback; dedupe = true)   # a series refresh replaces an older message, as before
        end
        series_both[] = both
        reset_series_view!()
        return nothing
    end
    onany(refresh_series!, raw_series, nday, series_mode, classify, extremes_on.active, view_range)
    lines!(ax_sst, sst_pts; linewidth = 0.5, color = (:gray50, 0.8))
    lines!(ax_ts, series_pts; linewidth = 0.7, color = series_col)
    hlines!(ax_ts, 0; color = :gray50, visible = zero_visible)   # zero line only while an anomaly is the primary series
    # Selected-date rule: follows the day slider live (also while dragging, before the map is read), so it persists
    # across location, smoothing, field and source changes.
    date_x = lift(i -> [decimal_year(oisst_dates[i])], day_live)
    vlines!(ax_ts, date_x; color = :black, linewidth = 1.5, linestyle = :dash)
    # In-plot readout of the cursor date (top left of the series panel, on a light background). Whenever the map on screen is of another day (the
    # handle is being dragged, a request was refused, a read failed) the readout also names the day the map shows.
    cursor_text = lift(day_live, map_shown) do i, sh   # compared with the map ON SCREEN (map_shown), so a refused or failed load shows too
        explorer_core.cursor_readout(oisst_dates[i], sh.date)
    end
    cursor_inset = explorer_makie.add_inset_text!(ax_ts, cursor_text; row = 1, min_chars = 42)   # 42 = the long form, "Cursor: <date>  (map shows <date>)": the box does not change width while a day loads (Play), so the next box stays
    # Where the series is (explorer_core.series_insert): a second small box on the same line, to the right of the cursor readout (so it covers no more of the
    # curve than a single box does), the same style. The full provenance is in Details.
    # It is written with each series (apply_point_series! / apply_region_series!), in place; an empty text hides the box.
    series_insert_obs = Observable("")
    series_inset = explorer_makie.add_inset_text!(ax_ts, series_insert_obs; after = cursor_inset)
    # Fixed-value contour levels (°C). Empty or "off" = no contour; any other text must be a number. The anomaly
    # contour is the monthly-climatology anomaly, the SST contour the absolute SST, whichever field the base map shows.
    function level_box!(row, name, target)
        Label(g_ana[row, 1], name; fontsize = fs, halign = :right)
        tb = Textbox(g_ana[row, 2]; width = WIDGET_W, halign = :left, height = 18, fontsize = fs, textpadding = (6, 6, 4, 4), placeholder = "off")
        syncing = Ref(false); ok = Ref("")      # `ok`: the text of the level in use; a bad text puts it back
        function set_text!(str)
            ok[] = str
            syncing[] = true; tb.displayed_string[] = str; tb.stored_string[] = str; syncing[] = false
        end
        function apply!(txt)
            t = lowercase(strip(txt))
            if isempty(t) || t == "off"
                target[] = nothing; set_text!(String(t))
            elseif (v = tryparse(Float64, t)) !== nothing && isfinite(v)
                target[] = v; set_text!(String(t))
            else
                notice!(:warning, "Contour level must be a number in °C, or empty / off (got \"$(txt)\"); the level stays $(isempty(ok[]) ? "off" : ok[]).")
                set_text!(ok[])
            end
            return nothing
        end
        on(tb.stored_string) do txt
            (syncing[] || txt === nothing) || apply!(txt)
        end
        explorer_makie.commit_on_blur!(fig, tb, apply!)
        tb
    end
    anom_level_box = level_box!(3, "Mon. anom. (°C):", anom_level)
    sst_level_box = level_box!(4, "SST contour (°C):", sst_level)
    # Point selection and polygon drawing (explorer_makie.jl): the buttons, the ring and polygon plots and the left-click
    # handling live there; the notebook only says what Accept does and reacts to a proposed point. Outside a mode a
    # map click does nothing. Clicks and vertices are in display longitude (centre - 180 ... centre + 180); a polygon may cross 0°E, not the edge of the map.
    tools = explorer_makie.add_selection_tools!(fig, ax_map, g_sel; status = map_status, fs = fs, hgt = hgt, centre = centre_obs,
        on_accept = (lon, lat) -> select_at!(lon, lat), show = marks_on, color = poly_color)
    # Location: the box next to Select point / Accept (the same select_at! as a map click), no label and no Go: Enter or a click elsewhere goes there.
    loc_box = Textbox(tools.grid[1, 3]; width = 110, height = 18, halign = :left, fontsize = fs, textpadding = (6, 6, 4, 4), placeholder = "lon, lat",
        stored_string = "-155, 25", displayed_string = "-155, 25")
    colsize!(tools.grid, 3, Fixed(110))
    colgap!(tools.grid, 5); rowgap!(tools.grid, 2)       # 84 + 5 + 56 + 5 + 110 = the 260 px of the panel
    # The colours of the two contours and of the polygon outline follow the colormap (explorer_core.mark_colors: the contrast with the colormap, near the level
    # of a contour when the map shows the same field). Recomputed when the colormap, the colour range, a level or the field on the map changes.
    function update_mark_colors!(_...)
        cm = try Makie.to_colormap(cmap[]) catch; return nothing end
        lums = [explorer_core.relative_luminance(c.r, c.g, c.b) for c in cm]
        v = map_shown[].variable
        mc = explorer_core.mark_colors(lums, map_obs.colorrange[]; anom_level = anom_level[], anom_same = v in ("anom", "anom_recompute"),
                                       sst_level = sst_level[], sst_same = v == "sst")
        anom_color[] == mc.anom || (anom_color[] = mc.anom)
        sst_color[] == mc.sst || (sst_color[] = mc.sst)
        poly_color[] == mc.polygon || (poly_color[] = mc.polygon)
        return nothing
    end
    onany(update_mark_colors!, cmap, map_obs.colorrange, anom_level, sst_level, map_shown)
    update_mark_colors!()
    pending_xy = tools.pending_xy
    explorer_makie.log_polygon_events!(tools.poly_closed, tools.poly_verts, log_activity!)   # "Polygon closed: N vertices" / "Polygon reopened or cleared"; only a change of `closed` logs
    # Polygon mean (explorer_core.jl): the area-weighted mean of the plotted map field inside a closed polygon, for the day
    # on screen. It follows the polygon and the map (map_obs.z is written last by load_day!), in place; the mask is kept
    # while only the field changes.
    poly_stat_text = Observable("")
    poly_mask_cache = Ref{Any}(nothing)      # (vertices, mask) of the last closed polygon
    function poly_mask_for(v)               # the mask of the polygon `v`, computed again only when the vertices changed
        mc = poly_mask_cache[]
        if mc === nothing || mc[1] != v
            poly_mask_cache[] = (copy(v), explorer_core.polygon_mask(map_lon(), map_lat, v))   # display order, like map_lon()
        end
        return poly_mask_cache[][2]
    end
    function update_poly_stat!(_...)
        v, c, sh = tools.poly_verts[], tools.poly_closed[], map_shown[]
        ck = explorer_core.polygon_check(v, c; centre = centre_obs[])
        st = if ck !== :ok
            (status = ck, mean = NaN, n_valid = 0, n_inside = 0)
        else
            explorer_core.polygon_stat(v, c, map_lon(), map_lat, z_display(map_obs.z[]); mask = poly_mask_for(v), centre = centre_obs[])
        end
        fname = isempty(sh.variable) ? "" : explorer_core.quantity_name(sh.variable)
        poly_stat_text[] = explorer_core.polygon_stat_text(st, sh.date === nothing ? "no map yet" : sh.date, fname, map_obs.units[]; centre = centre_obs[],
            signed = sh.variable != "sst")
        return nothing
    end
    onany(update_poly_stat!, tools.poly_verts, tools.poly_closed, map_obs.z)
    Label(g_sel[3, 1:3], poly_stat_text; fontsize = 9, halign = :left, justification = :left, tellwidth = false)
    update_poly_stat!()
    # Polygon series: the full-record series of the native cells inside the polygon as drawn when the button is pressed (a
    # fixed mask, area-weighted mean SST). The read runs in a task that yields between blocks, so the figure stays alive; the
    # result replaces the series in place, and a later location selection replaces it again.
    poly_series_btn = Makie.Button(tools.grid[2, 3]; label = "Polygon series", fontsize = fs, height = hgt, width = 110,
        padding = (2, 2, 2, 2), halign = :left)
    poly_series_busy = Ref(false)
    on(poly_series_btn.clicks) do _
        if poly_series_busy[]
            notice!(:refusal, "Polygon series: a read is already running.")
            return nothing
        end
        v = copy(tools.poly_verts[]); ck = explorer_core.polygon_check(v, tools.poly_closed[]; centre = centre_obs[])   # the polygon as it is now
        if ck !== :ok
            notice!(:refusal, "Polygon series: " * explorer_core.polygon_reason(ck; centre = centre_obs[]) * ".")
            return nothing
        end
        mask_disp = poly_mask_for(v)
        if explorer_core.mask_spans(mask_disp, map_lon(), explorer_core.data_to_display(0.0; centre = centre_obs[]))   # the Zarr read takes one block of longitudes, and 0°E is where the data order breaks
            notice!(:refusal, "Polygon series: a polygon across 0°E is not supported yet (the polygon mean on the map works); draw it on one side of 0°E.")
            return nothing
        end
        mask = explorer_core.from_display_order(mask_disp, map_perm())   # data order, as the adapter and the store expect
        chk = oisst_adapter.mod.region_series_check(oisst_adapter.data, mask)
        if !chk.ok
            notice!(:refusal, chk.message)
            return nothing
        end
        poly_series_busy[] = true; epoch = select_epoch[]
        reading(pct) = "Reading the polygon series: $(chk.cells) native cells (bounding box $(chk.bbox_cells)), full record … $(pct)%"
        map_status[] = reading(0)
        @async try
            r = oisst_adapter.mod.region_series(oisst_adapter.data, mask; progress = f -> (map_status[] = reading(round(Int, 100f))))
            if select_epoch[] != epoch
                notice!(:warning, "Polygon series discarded: another location was selected while it was being read.")
            else
                apply_region_series!(r, v)
            end
        catch e
            notice!(:warning, "Polygon series failed: " * first(sprint(showerror, e), 150))
        finally
            poly_series_busy[] = false
        end
        return nothing
    end
    # Export group: four PNG buttons, one data button, one MP4 button and one GeoJSON (polygon) button. The output folder and the last export are in Details, the results in Activity (and the status line).
    # The buttons only call `run_export` (end of this cell); the folder is checked before anything is created.
    exg = GridLayout(g_exp[1, 1:3]; halign = :left, tellwidth = false)       # six buttons, two per row, in the width of the panel (the hidden MP4 button is in row 2 of g_exp)
    xbtn(g, label, w) = Makie.Button(g; label = label, fontsize = 9, height = hgt, width = w, padding = (2, 2, 2, 2), halign = :center)
    xw = (PANEL_W - 6) ÷ 2
    export_btns = (
        dashboard = xbtn(exg[1, 1], "Save dashboard as PNG", xw),
        dashboard_clean = xbtn(exg[1, 2], "Save clean dashboard PNG", xw),
        map = xbtn(exg[2, 1], "Save map as PNG", xw),
        series = xbtn(exg[2, 2], "Save series as PNG", xw),
        data = xbtn(exg[3, 1], "Save data snapshot (JLD2)", xw),
        polygon = xbtn(exg[3, 2], "Save polygon as GeoJSON", xw),
        video = Makie.Button(g_exp[2, 1:3]; label = "Save animation as MP4", fontsize = fs, height = hgt, width = 150, padding = (2, 2, 2, 2), halign = :left))
    for c in 1:2; colsize!(exg, c, Fixed(xw)); end
    for r in 1:3; rowsize!(exg, r, Fixed(hgt)); end
    colgap!(exg, 6); rowgap!(exg, 2)
    # The MP4 button is hidden for now (the recording is too slow to be useful through the browser): it stays in the figure, so the code and its tests keep working,
    # but it is not drawn, takes no room (row 2 has height 0) and is left out of the accordion's blocks.
    explorer_makie.set_block_visible!(export_btns.video, false)
    last_export = Observable("")   # the path of the last successful export ("" = none yet); shown in Details
    # Details and Activity (groups 6 and 7 of the column): a scrolling window each (add_scroll_text!): 18 lines of at most TEXT_PX pixels and a 16 px
    # strip with the buttons ▲ ▼ and a hint of the hidden lines. The text is wrapped here (wrap_lines), so the line count is known. All blocks have an explicit size, which
    # the accordion (sizes0 below) sets to 0 while the group is closed and puts back when it opens. No wheel scrolling (Pluto page scroll, map zoom).
    details_lines = lift(t -> explorer_core.wrap_px(t, explorer_core.TEXT_PX, explorer_core.TEXT_FS), details_text)
    details_win = explorer_makie.add_scroll_text!(g_det, details_lines; nlines = 18)        # Details keeps its offset (clamped) when the text changes
    activity_win = explorer_makie.add_scroll_text!(g_act, activity_lines_obs; nlines = 18)
    on(_ -> (activity_win.offset[] = 0), activity)                                           # a new entry shows at the top (newest first)
    # Set after the rows exist (gap/size calls on an empty grid do nothing): uniform, compact rows. Locations rows:
    # 1 the buttons and the Location box (3 rows of the tools' grid), 2 polygon note (small text), 3 polygon mean (three small lines).
    for g in (g_data, g_time, g_disp, g_ana), r in 1:size(g)[1]; rowsize!(g, r, Fixed(18)); end
    rowsize!(g_sel, 1, Fixed(3 * hgt + 2 * 2)); rowsize!(g_sel, 2, Fixed(13)); rowsize!(g_sel, 3, Fixed(36))
    rowsize!(g_exp, 1, Fixed(3 * hgt + 2 * 2)); rowsize!(g_exp, 2, Fixed(0))   # six buttons shown (3 rows of 2), the hidden MP4 button in a row of no height
    rowsize!(g_time, 8, Fixed(12))                             # the small text that says what the Speed numbers are
    rowsize!(g_time, 1, Fixed(12)); rowsize!(g_time, 4, Fixed(12))   # the two sub-headings
    for (g, w) in ((g_det, details_win), (g_act, activity_win)); rowsize!(g, 1, Fixed(w.height)); rowsize!(g, 2, Fixed(16)); end   # text window and button strip
    for g in bodies; rowgap!(g, 2); colgap!(g, 6); end
    # Accordion: each group header is a toggle and at most one group is open (Locations at the start), so the column
    # is never taller than one group plus seven headers. A closed group has its blocks hidden (not drawn, no mouse
    # events) and its rows at height 0; widgets keep their values. Each group has a fixed open height (lines + gaps).
    set_block_visible! = explorer_makie.set_block_visible!    # these helpers live in explorer_makie.jl
    rowgap!(g_exp, 1, 0)                       # no gap above the hidden row
    body_h = [sum(g.rowsizes[r] isa Fixed ? g.rowsizes[r].x : 18 for r in 1:size(g)[1]) + 2 * (size(g)[1] - 1) for g in bodies]
                                               # the hidden row has no height and no gap: the sum above counts one gap more than there is
    body_h[6] -= 2
    body_blocks = [explorer_makie.blocks_of(g) for g in bodies]
    body_blocks[6] = filter(b -> b !== export_btns.video, body_blocks[6])   # the hidden button is never shown or sized by the accordion
    # A hidden block still receives mouse events, and the blocks of a closed group lie over those of the open one (the
    # row height is 0 but the widgets keep their size). So a closed group's blocks also get size 0, and their sizes are
    # put back when the group opens.
    sizes0 = Dict(b => (b.width[], b.height[]) for bl in body_blocks for b in bl)
    function set_block_size!(b, open)
        w, h = open ? sizes0[b] : (0, 0)
        b.width[] = w; b.height[] = h
    end
    open_group = Observable{Union{Nothing,Int}}(nothing)
    on(open_group) do k
        for i in eachindex(GROUP_NAMES)
            op = k == i
            group_btns[i].label[] = (op ? "▾ " : "▸ ") * GROUP_NAMES[i]
            foreach(b -> (set_block_visible!(b, op); set_block_size!(b, op)), body_blocks[i])
            rowsize!(group_grids[i], 2, Fixed(op ? body_h[i] : 0)); rowgap!(group_grids[i], 1, op ? 2 : 0)
            rowsize!(controls, i, Fixed(16 + (op ? 2 + body_h[i] : 0)))
        end
    end
    for i in eachindex(GROUP_NAMES)
        on(_ -> (open_group[] = open_group[] == i ? nothing : i), group_btns[i].clicks)
    end
    rowgap!(controls, 6)                       # between the groups
    open_group[] = 3                           # Locations open at the start
    colsize!(fig.layout, 3, Fixed(density_two[] ? PDF_W2 : PDF_W))   # density panel: narrow (a third of the width it had), so the time series gets the rest; wider with two panels
    colsize!(fig.layout, 2, Fixed(60))         # vertical date slider, at the right edge of the time series
    colgap!(fig.layout, 1, 12); colgap!(fig.layout, 2, 14)
    rowgap!(fig.layout, 1, 8)
    colsize!(top, 1, Aspect(1, 2.0))           # map: 2:1 of the first row's height, so no gap before the colorbar
    rowsize!(fig.layout, 1, Fixed(370))        # map row (a 2:1 map about 740 wide); the title and axis label add to this. The row below takes what is left
    # If the figure's width changes (a resized scene, or a container-following canvas, see the first cell), the map row is fitted to the width: the map keeps its 2:1 shape
    # and the colorbar, its label and the controls never overlap. The 460 is what lies beside the map at the design width (figure
    # padding, latitude label, colorbar with label, gaps and the 260 px control bars: 1200 - 740 = 460); the row is 370 at 1200 px and
    # shrinks with the width, down to 100 (a 200 px map, which fits a figure about 650 px wide; narrower overlaps). The bottom row takes what is left. Only an existing row size is set.
    MAP_ROW_MAX, MAP_ROW_MIN, WIDTH_BESIDE_MAP = 370, 100, 460
    function fit_map_row!(vp)
        h = clamp(round((vp.widths[1] - WIDTH_BESIDE_MAP - (density_two[] ? PDF_W2 - PDF_W : 0)) / 2), MAP_ROW_MIN, MAP_ROW_MAX)   # the second density panel widens column 3
        fig.layout.rowsizes[1] == Fixed(h) || rowsize!(fig.layout, 1, Fixed(h))
        return nothing
    end
    on(fit_map_row!, fig.scene.viewport); fit_map_row_hook[] = fit_map_row!
    Label(fig[3, 1:3], map_status; halign = :left, valign = :top, justification = :left, tellwidth = false,
        word_wrap = true, fontsize = 10)
    rowsize!(fig.layout, 3, Fixed(28))   # the short status line: two wrapped lines (the long series sentence is in Details)
    rowgap!(fig.layout, 2, 4)   # between the plots and the status line (the last row); the bottom row takes the height the old provenance line and Details/Activity buttons had
    out_check = explorer_core.validate_output_dir(output_request.dir; protected = protected_dirs)
    out_check.ok || log_activity!(:refusal, "Output folder refused: " * explorer_core.clip_paths_in(out_check.message, 40) * ". Nothing will be written.")
    # Details wraps its text to the window width (`wrap_px` cuts a word that is too wide), so a folder is shown whole, over as many lines as it needs. Activity and the
    # status line stay short: their paths are clipped in the middle at 40 characters.
    DETAILS_PATH_CHARS = 200
    function update_details!(_...)
        sh = map_shown[]
        details_text[] = explorer_core.details_text(; mode = string(oisst_source.mode), oisst_path_env = get(env, "OISST_PATH", ""),
            input_path = input_path, zarr_dir = oisst_source.zarr_dir, zarr_coverage = zarr_cov,
            map_source = map_used[] === :zarr ? "Zarr store" : map_used[] === :files ? "NetCDF files" : "",   # the source of the map on screen
            series_source = series_kind_text(), series_range = view_range[],
            nday = nday[], words = words, map_variable = sh.variable, map_date = sh.date, polygon_vertices = length(tools.poly_verts[]),
            polygon_closed = tools.poly_closed[], series = series_desc[],
            output_dir = out_check.ok ? out_check.dir : output_request.dir,
            output_note = out_check.ok ? output_request.chosen_by : "refused: " * out_check.message,
            last_export = last_export[], provenance = provenance[], path_chars = DETAILS_PATH_CHARS)
        return nothing
    end
    onany(update_details!, map_shown, series_shown, map_used, nday, view_range, tools.poly_verts, tools.poly_closed, series_desc, last_export, provenance)
    update_details!()

    syncing_loc = Ref(false)
    loc_ok = Ref("-155, 25")        # the text of the location in use: a bad text puts it back
    last_req = Ref((initial_lon, initial_lat))   # what the user asked for, kept so a source switch re-selects the same request
    set_loc_text!(str::AbstractString) = (loc_ok[] = str; syncing_loc[] = true; loc_box.displayed_string[] = str; loc_box.stored_string[] = str; syncing_loc[] = false; nothing)
    function set_loc_text!(lon, lat)
        # Stored and displayed strings must match, otherwise the text is drawn in the grey placeholder
        # colour; `syncing_loc` stops the stored_string listener from re-selecting.
        str = string(round(explorer_core.wrap180(lon); digits = 3), ", ", round(lat; digits = 3))   # longitude wrapped to -180...180
        loc_ok[] = str
        syncing_loc[] = true
        loc_box.displayed_string[] = str
        loc_box.stored_string[] = str
        syncing_loc[] = false
    end

    # What the series is and where the marker goes comes from the adapter (oisst_adapter.jl, `point_series`: plain data
    # and strings); this only writes the observables. A result without a location changes the status line only.
    function apply_point_series!(r)
        if r.xy === nothing
            notice!(:warning, r.message)
            return nothing
        end
        series_ref[] = "the location's own"
        series_kind[] = r.ok ? (isempty(r.box) ? :native : :box) : :none
        selection_info[] = (requested = last_req[], cell_centre = isempty(r.box) ? r.xy : nothing)
        region_info[] = nothing
        series_tag[] = r.ok ? explorer_core.export_slug(isempty(r.box) ? "native" : "box", "$(round(r.xy[1]; digits = 3))E", "$(round(r.xy[2]; digits = 3))N") : ""
        req_xy[] = Point2f(explorer_core.data_to_display(r.xy[1]; centre = centre_obs[]), r.xy[2])   # marker and location box follow the selected cell (display longitude)
        box_xy[] = Point2f.(explorer_core.display_path(r.box; centre = centre_obs[]))
        set_loc_text!(r.xy...)
        if r.ok
            series_where[] = r.place   # before raw_series, which composes the title and the Details text from it
            ctr = isempty(r.box) ? (lon = r.xy[1], lat = r.xy[2]) : explorer_core.box_centre(r.box)   # for a box series `r.xy` is the requested point; the centre is the box's
            series_insert_obs[] = explorer_core.series_insert(series_kind[], ctr)
            raw_series[] = r.series
        else
            series_insert_obs[] = ""
            series_where[] = ""; series_desc[] = ""   # no series: Details must not keep the sentence of the previous one
            raw_series[] = r.series
            series_title[] = r.title; notice!(:warning, r.message)
        end
        return nothing
    end

    # A polygon series (adapter `region_series`): the marker, the location box and the 10° box outline stay where they are;
    # a failed read leaves the series on screen and only writes the message.
    function apply_region_series!(r, region_verts)
        if r.ok
            series_ref[] = "the polygon mean's own"
            series_kind[] = :polygon
            region_info[] = (; r.region..., verts = [Point2f(explorer_core.data_to_display(p[1]; centre = centre_obs[]), p[2]) for p in region_verts])   # the frame of the map now (a read can end after a re-centre)
            g = r.region; rd(x) = round(x; digits = 1)
            series_tag[] = explorer_core.export_slug("polygon", "$(g.cells)cells", "$(rd(g.lon[1]))to$(rd(g.lon[2]))E", "$(rd(g.lat[1]))to$(rd(g.lat[2]))N")
            series_where[] = r.place
            series_insert_obs[] = explorer_core.series_insert(:polygon, (cells = g.cells, lon = g.lon, lat = g.lat))
            raw_series[] = r.series
            log_activity!(:info, "Polygon series read: " * r.place)
        else
            notice!(:warning, r.message)
        end
        return nothing
    end

    select_epoch = Ref(0)   # counts location selections, so a polygon series that finishes late can tell it is out of date
    function select_at!(lon0, lat0; log = true)   # log = false for the startup selection and the series-source switch (not user clicks)
        select_epoch[] += 1
        lon = mod(lon0, 360)
        last_req[] = (lon, lat0)
        log && log_activity!(:info, "Point selected: " * explorer_core.lonlat_label(lon, lat0))
        apply_point_series!(oisst_adapter.mod.point_series(oisst_adapter.data, lon, lat0, series_source[]))
        return nothing
    end

    # Location field: validate, then use the same select_at! as a map click.
    function go_to_location!(txt)
        parts = split(strip(txt), r"[,;\s]+"; keepempty = false)
        vals = length(parts) == 2 ? tryparse.(Float64, parts) : nothing
        if vals === nothing || any(isnothing, vals) || !all(isfinite, vals)
            notice!(:warning, "Location must be two numbers, longitude °E then latitude °N, e.g. -155, 25 or 205, 25 (got \"$(txt)\").")
            set_loc_text!(loc_ok[])
        elseif !(-89 <= vals[2] <= 89)
            notice!(:warning, "Latitude must be between -89 and 89 (got $(vals[2])).")
            set_loc_text!(loc_ok[])
        else
            select_at!(mod(vals[1], 360), vals[2])
        end
        return nothing
    end
    on(loc_box.stored_string) do txt
        (syncing_loc[] || txt === nothing) || go_to_location!(txt)
    end
    explorer_makie.commit_on_blur!(fig, loc_box, go_to_location!)
    # Series source: re-select the last request with the other source, in place.
    on(series_source) do _
        log_activity!(:info, "Time series: " * (series_source[] === :native ? "native 0.25° cell" : "10° box mean"))
        select_at!(last_req[]...; log = false)
    end

    # A proposed point (point mode) is shown in the Location box; with no proposal (Accept, or the mode left) the box
    # shows the accepted location (the marker) again. The series does not change until Accept.
    on(pending_xy) do pend
        isempty(pend) ? set_loc_text!(req_xy[][1], req_xy[][2]) : set_loc_text!(pend[1][1], pend[1][2])
    end
    # Re-centre the map (the Centre box, or a call). Everything drawn in the display frame follows, in place and without reading any data:
    # the heatmap and the contour fields (a new column order), the marker, the cell box and a pending proposal (the same place, in the new frame), and the
    # verts the polygon series was made with. A polygon moves with the map unless the new edge of the map (the seam) would cut it: then it is cleared
    # and the Activity says so. The view is reset to the whole window (a zoom in the old frame means nothing in the new one).
    function set_centre!(c)
        c = Float64(c)
        (isfinite(c) && c != centre_obs[]) || return nothing
        old_perm = map_perm()
        pstatus, shift = explorer_core.reframe_polygon([v[1] for v in tools.poly_verts[]], c)
        centre_obs[] = c
        frame_state[] = explorer_core.display_order(data_lon; centre = c)   # the heatmap and its longitudes follow this
        new_perm = map_perm()
        poly_mask_cache[] = nothing                                          # the mask is in display order
        explorer_makie.reorder_overlays!(overlay_fields, ov, z -> explorer_core.to_display_order(explorer_core.from_display_order(z, old_perm), new_perm))
        req_xy[] = Point2f(explorer_core.data_to_display(req_xy[][1]; centre = c), req_xy[][2])
        isempty(box_xy[]) || (box_xy[] = Point2f.(explorer_core.display_path(box_xy[]; centre = c)))
        isempty(pending_xy[]) || (pending_xy[] = [Point2f(explorer_core.data_to_display(p[1]; centre = c), p[2]) for p in pending_xy[]])
        ri = region_info[]
        ri === nothing || (region_info[] = merge(ri, (verts = [Point2f(explorer_core.data_to_display(p[1]; centre = c), p[2]) for p in ri.verts],)))
        if pstatus === :straddles
            tools.poly_closed[] = false; tools.poly_verts[] = Point2f[]; tools.poly_note[] = ""
            notice!(:warning, "Polygon cleared: the new edge of the map, " * explorer_core.lon_label(explorer_core.frame_east(c)) * ", would cut it.")
        elseif pstatus === :shift && shift != 0
            tools.poly_verts[] = [Point2f(v[1] + shift, v[2]) for v in tools.poly_verts[]]
        end
        update_poly_stat!()
        limits!(ax_map, frame_edges()..., -90, 90)
        log_activity!(:info, "Map centred on " * explorer_core.centre_label(c) * "; view reset")
        set_centre_text!(c)
        return nothing
    end
    function apply_centre!(txt)       # the text of the box: a longitude, or empty for the default; a bad text changes nothing and says why
        r = explorer_core.parse_centre(txt)
        if r.kind === :ok
            set_centre!(r.centre)
            set_centre_text!(centre_obs[])   # the same centre typed another way (200 for -160): the box shows the value in use
        else
            notice!(:warning, r.message)
            set_centre_text!(centre_obs[])
        end
        return nothing
    end
    on(centre_box.stored_string) do txt
        (syncing_centre[] || txt === nothing) || apply_centre!(txt)
    end
    explorer_makie.commit_on_blur!(fig, centre_box, apply_centre!)
    right_down = Ref{Any}(nothing)
    # Right-click without moving resets the view of the map or of the series (left clicks: see the selection tools).
    on(Makie.events(fig).mousebutton, priority = 2) do event
        if event.button == Makie.Mouse.right && event.action == Makie.Mouse.press
            where = Makie.is_mouseinside(ax_map.scene) ? :map : Makie.is_mouseinside(ax_ts.scene) ? :series : nothing
            right_down[] = where === nothing ? nothing : (where, Makie.events(fig).mouseposition[])
        elseif event.button == Makie.Mouse.right && event.action == Makie.Mouse.release
            # right button is also the pan drag, so reset only on a click that did not move
            d = right_down[]; right_down[] = nothing
            if d !== nothing && sum(abs2, Makie.events(fig).mouseposition[] .- d[2]) < 9
                if d[1] === :map
                    limits!(ax_map, frame_edges()..., -90, 90)   # reset the view to the full globe
                else
                    reset_series_view!()               # fit the plotted series again (inside the date range, if set)
                end
            end
        end
    end

    load_day!(start_day, "anom_recompute", map_source[])   # first map: the last Zarr day (the newest day without a Zarr store)
    select_at!(initial_lon, initial_lat; log = false)
    # After the first selection: say why the Series menu has no native option (Activity only, info; no temporary folder in the text).
    native.store === nothing && log_activity!(:info, explorer_core.native_unavailable_text(oisst_source.mode, native.error))
    # Clean export ("Save clean dashboard PNG"): hide every control (and the panel's width) while saving, so the PNG keeps the maps, axes,
    # colorbar, titles (they carry the date and location), legend text and the status line. Whatever the
    # outcome (also an error), each control gets back exactly the visibility it had and the layout is restored (try/finally in with_controls_hidden).
    save_clean(file; saver = save) =
        explorer_makie.save_dashboard(file, fig; clean = true, grids = (controls, slider_grid), cols = (2,), saver = saver)   # Details and Activity are groups of `controls`
    # Separate exports of the map and of the series. Each saves the part of one render of the live figure that holds the
    # map (axis, colorbar, title, selection marks and contours) or the series (axes, labels, cursor readout): the controls,
    # the date slider, the status line and the other panel are not in the file. Nothing is hidden, moved or resized, so a
    # failed save leaves the figure as it was. Names carry the map day and field, or the series place, display and range.
    function export_map_name()
        sh = map_shown[]
        sh.date === nothing && error("there is no map to save yet")
        return explorer_core.export_slug("oisst_map", sh.variable, sh.date) * ".png"
    end
    function export_series_name()
        isempty(series_tag[]) && error("there is no series to save yet")
        rng = view_range[]
        return explorer_core.export_slug("oisst_series", series_tag[], series_shown[], nday[] > 1 ? "rm$(nday[])d" : "",
            rng === nothing ? "" : "$(rng[1])to$(rng[2])") * ".png"
    end
    # One data snapshot (.jld2): the whole series on screen, the map on screen, the selection and the polygon, as plain copies
    # (no observables, no figure). The map date is the committed one; the slider's live date is stored next to it.
    function data_snapshot()
        pt(p) = (Float64(p[1]), Float64(p[2]))
        rs = raw_series[]; sh = map_shown[]; kind = series_kind[]
        series = if kind === :none || isempty(rs.tx)
            nothing
        else
            reg = region_info[]
            cands = native.store === nothing ? [oisst_dates] : [native.store.dates, oisst_dates]   # dates only when they reproduce `tx`
            (; rs..., dates = explorer_core.dates_for_series(rs.tx, cands), kind = kind, place = series_where[], tag = series_tag[],
               reference = series_ref[],
               region = kind === :polygon && reg !== nothing ?
                   (cells = reg.cells, n_valid = reg.n_valid, lon = reg.lon, lat = reg.lat, anomaly = reg.anomaly,
                    verts = Float64[p[j] for p in reg.verts, j in 1:2]) : nothing)
        end
        map = sh.date === nothing ? nothing :
            (field = map_obs.z[], lon = data_lon, lat = map_lat, colorrange = map_obs.colorrange[], date = sh.date, variable = sh.variable,
             source = map_used[], units = map_obs.units[], title = map_obs.title[], colormap = string(cmap[]))
        v = tools.poly_verts[]
        sel = selection_info[]
        return explorer_core.build_snapshot(;
            meta = merge(oisst_adapter.mod.snapshot_meta(oisst_adapter.data, series_source[], map_used[], kind),
                         (map_quantity = isempty(sh.variable) ? "" : explorer_core.quantity_name(sh.variable),
                          map_definition = isempty(sh.variable) ? "" : explorer_core.quantity_definition(sh.variable),
                          series_anomaly_quantity = explorer_core.NAME_ANOM_DAILY,
                          series_anomaly_definition = explorer_core.quantity_definition("series_anomaly"),
                          provenance = provenance[])),
            series = series, map = map,
            selection = sel === nothing ? nothing : (requested = sel.requested, cell_centre = sel.cell_centre),
            polygon = (verts = pt.(v), closed = tools.poly_closed[], frame = "display longitude, $(_num_frame(frame_edges()[1])) to $(_num_frame(frame_edges()[2])) degE, centre $(_num_frame(centre_obs[])) (map lon is the data longitude, 0 to 360 degE)"),
            cursor = (day_commit = oisst_dates[day_commit[]], day_live = day_live[] isa Integer ? oisst_dates[day_live[]] : nothing),
            display = (view_range = view_range[], nday = nday[], series_mode = series_mode[], series_shown = series_shown[],
                       classify = classify[], extremes_on = extremes_on.active[], map_variable = sel_variable[],
                       colormap_choice = map_obs.cmap_choice[], contour_anomaly = anom_level[], contour_sst = sst_level[]))
    end
    # The MP4 of the animation: the map (axis, colorbar, title, marks, contours) for the days Play would show (same Dates range, same days per frame,
    # same end under the Zarr source), at the frames per second of Speed. The figure is stepped like Play steps it (set_close_to! on the date slider, so map,
    # contours and everything that follows the day behave as for a click), and the day on the slider is put back at the end, also after an error.
    function video_plan()
        lo, hi, _ = play_bounds()
        sp = play_speed[]
        vd = explorer_core.video_days(lo, hi, sp.step; words = words)
        vd.ok || error(vd.message)
        name = explorer_core.export_slug("oisst_anim", sel_variable[], oisst_dates[first(vd.days)], "to", oisst_dates[last(vd.days)],
            "$(_num_frame(sp.fps))fps", sp.step > 1 ? "$(sp.step)d" : "") * ".mp4"
        return (days = vd.days, fps = sp.fps, name = name)
    end
    function save_video_file(file, plan)
        playing[] && error("stop the animation first")
        orig = day_slider.value[]
        function set_frame!(k)
            target = plan.days[k]
            set_close_to!(day_slider, target)
            want = oisst_dates[target]
            (day_slider.value[] == target && map_shown[].date == want) || error("frame $(k) ($(words.one) $(want)) could not be shown: " * (isempty(map_status[]) ? "no reason given" : map_status[]))
        end
        try
            explorer_makie.save_video(file, fig, (ax_map, cbar), length(plan.days), set_frame!; framerate = plan.fps)
        finally
            set_close_to!(day_slider, orig)
        end
    end
    # The drawn polygon as GeoJSON (checked first: closed, 3 or more vertices, inside the map, not crossing itself; the same checks as the polygon mean)
    function polygon_geojson_plan()
        v = [(Float64(p[1]), Float64(p[2])) for p in tools.poly_verts[]]
        g = explorer_core.polygon_geojson(v, tools.poly_closed[]; centre = centre_obs[])
        g.ok || error("polygon not saved: " * g.message)
        return (text = g.text, name = explorer_core.polygon_geojson_name(v))
    end
    function write_text_atomic(file, text)      # a temporary file next to it, moved into place when complete
        tmp = joinpath(dirname(file), ".tmp_" * basename(file))
        try
            write(tmp, text); mv(tmp, file; force = true)
        catch
            rm(tmp; force = true); rethrow()
        end
    end
    export_data_name() = explorer_core.snapshot_name(series_tag[], map_shown[].variable, map_shown[].date === nothing ? "" : map_shown[].date)
    export_dashboard_name(; clean = false) = explorer_core.dashboard_name(map_shown[].variable, map_shown[].date === nothing ? "" : map_shown[].date, series_tag[]; clean = clean)
    # Export. `run_export(kind, dir)` -> (ok, message, file) never throws. Order: check the folder (nothing created), compute the
    # file name and, for data, the snapshot (a missing map or series stops here), then `prepare_output` (re-checks the folder and
    # the file name, and only then creates the folder), then write. Nothing is hidden or resized for the dashboard, map and series PNGs
    # (the dashboard keeps its controls); only the clean dashboard hides them while it renders and puts them back. PNGs are rendered once, from the live figure.
    function run_export(kind::Symbol, dir = output_request.dir)
        fail(m; refused = false) = (ok = false, message = m, file = "", refused = refused)   # refused: the folder or file name was not accepted (nothing was written)
        try
            v = explorer_core.validate_output_dir(dir; protected = protected_dirs)
            v.ok || return fail("Not saved: " * v.message; refused = true)
            vplan = kind === :video ? video_plan() : nothing
            gplan = kind === :polygon ? polygon_geojson_plan() : nothing
            name = kind === :video ? vplan.name : kind === :polygon ? gplan.name : kind === :map ? export_map_name() : kind === :series ? export_series_name() :
                   kind === :data ? export_data_name() : kind === :dashboard ? export_dashboard_name() :
                   kind === :dashboard_clean ? export_dashboard_name(clean = true) : error("unknown export $(kind)")
            snap = kind === :data ? data_snapshot() : nothing
            r = explorer_core.prepare_output(dir, name; protected = protected_dirs)
            r.ok || return fail("Not saved: " * r.message; refused = true)
            kind === :map && explorer_makie.save_cropped(r.file, fig, (ax_map, cbar))
            kind === :series && explorer_makie.save_cropped(r.file, fig, (ax_ts, ax_sst))
            kind === :dashboard && explorer_makie.save_dashboard(r.file, fig)   # as displayed, controls included
            kind === :dashboard_clean && save_clean(r.file)                      # controls hidden while it renders, then restored
            kind === :data && explorer_core.write_snapshot(r.file, snap, jld2)
            kind === :video && save_video_file(r.file, vplan)
            kind === :polygon && write_text_atomic(r.file, gplan.text)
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
            if k === :video && playing[]
                notice!(:refusal, export_btns[k].label[] * ": stop the animation first.")
                return nothing
            end
            export_busy[] = true; map_status[] = k === :video ? "Recording the animation (one frame per $(words.one)) ..." : "Saving ..."
            @async try      # a task of its own: rendering a WGL figure waits for the browser, which must not block this callback
                res = run_export(k); label = export_btns[k].label[]
                if res.ok
                    last_export[] = res.file; map_status[] = res.message
                    log_activity!(:info, "saved " * explorer_core.clip_path(basename(res.file), 40))   # the file name only; Details has the folder
                else
                    notice!(res.refused ? :refusal : :warning, label * ": " * explorer_core.clip_paths_in(res.message, 40))
                end
            finally
                export_busy[] = false
            end
            return nothing
        end
    end
    export_png = (run = run_export, map_name = export_map_name, series_name = export_series_name, data_name = export_data_name,
                  dashboard_name = export_dashboard_name, snapshot = data_snapshot, buttons = export_btns, status = map_status,
                  activity = activity, log = log_activity!)
    handles = (; series_ylabel, ts_height, ylabel_text, ylabel_size, marks_toggle, anom_color, sst_color, poly_color, cursor_inset, play_btn, cycle_toggle, speed_hint, speed_box, playing, play_speed, start_play!, stop_play!, apply_speed!, centre = centre_obs, centre_box, set_centre!, apply_centre!, day_slider, day_commit, day_live, next_btn, prev_btn, var_menu, cmap_menu, map_menu, series_menu, mode_menu, nday_menu, class_menu, range_box, loc_box, extremes_on, anom_level_box, sst_level_box, group_btns, open_group, tools, poly_series_btn, poly_series_busy, export_btns, load_day!, select_at!, go_to_location!, apply_range!, apply_point_series!, apply_region_series!, refresh_series!, update_details!, run_export, log_activity!, notice!, map_shown, map_used, map_source, map_sources, sel_variable, map_status, map_loaded, refusal, clamping, activity, activity_lines_obs, series_source, series_mode, nday, classify, raw_series, series_shown, series_kind, series_title, series_insert_obs, series_desc, series_where, series_tag, details_text, details_win, activity_win, view_range, anom_level, sst_level, ov, poly_stat_text, select_epoch, cursor_text, last_export, provenance, zarr_cov, req_xy, box_xy, controls, ax_ts, ax_sst, ax_pdf2, cbar, hm, cmap, series_pts, sst_pts, series_col, pdf1, pdf2, density_two)
    return (; fig, ax_map, map_obs, save_clean, export_png, ax_pdf, handles)
end

end # module
