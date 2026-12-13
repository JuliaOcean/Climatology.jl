# ECCO dataset adapter for the interactive explorer (S4, M1): the ECCO-specific data access, with no Makie, no Observables and no
# status text. It reads the standard-analysis folder (the jld2 files) through the tested `ECCO_procs` functions and hands back plain data.
#   * ECCOAdapterData(folder; ...): the folder must already exist; a missing folder is an error and NOTHING is downloaded. The adapter never
#     calls `ECCOdiags_add`, `diagnostic_path`, `resolve_request` or `parameters(path = nothing)` (a source test below keeps it so).
#   * the time axis: the 12 months of the climatology are a `TimeAxes.CyclicAxis(:month)`, declared here, never detected. The files carry no
#     time label, so the axis has no labels, and its provenance is `:assumed` (calendar months; record 1 is taken to be January; the
#     reference years are those of `ECCO_procs.years_min_max` for the solution, which the files do not store).
#   * products, map_field: the products of the folder and one map (field, colour range, title, units) for a statistic ("mean", "std", or
#     "mon" for one month); point: the cell nearest to a longitude and latitude and its seasonal cycle (cell and values are `nothing` over land)
#   * slot_labels, lon_convention: the names of the slots, and whether the grid longitudes are signed (-180 to 180) or unsigned (0 to 360)
# The count of slots (12) and their names come from the axis; nothing here hard-codes either.
# Read only: nothing is downloaded or written. The ECCO functions it calls are keywords, so that tests can pass fakes in (nothing in
# Climatology is ever redefined).
module ECCOAdapter

using Dates
import ...Climatology.TimeAxes: CyclicAxis
import ...Climatology: ECCOdiag, ECCO_procs, load   # three dots: ECCOAdapter -> ECCOExplorer -> Climatology (the package being loaded)

export ECCOAdapterData, ECCO_STD_NOTE, STATISTICS, DEFAULT_PRODUCT, time_axis, axis_provenance, axis_source, products, default_product, map_field, point, slot_labels, lon_convention, grid,
       solution_of, reference_years, record_count, RECORD_PRODUCT

"The sentence to keep wherever a standard-deviation band is shown."
const ECCO_STD_NOTE = "The stored std is the standard deviation of the full-length series, not of the 12 monthly values."

"The statistics of a map: the climatological `mean`, the `std`, and `mon`, the value of one month."
const STATISTICS = ("mean", "std", "mon")

"""
    ECCOAdapterData(folder; solution, P, axis, load_parameters, map_data, point_series, nearest)

`folder` is a standard-analysis folder that already exists (for example `.../ECCO4R4-stdiags`); anything else is an `ErrorException` and nothing is
downloaded. `P` is the shared grid and metadata object of `ECCO_procs.parameters(path = folder)`; if it is not given it is made by calling
`load_parameters(; path = folder)` (that call loads the LLC90 grid and the half-degree interpolation file, which must already be on disk: the
adapter does not check this, the M0 script did). `solution` (default: the folder name without `-stdiags`) gives the reference years for the axis:
`ECCO_procs.years_min_max` for ECCO4R1 to R5 and OCCA2HR1 and R2, and no reference period for any other name.

`axis` is the time axis of the stored months; by default `CyclicAxis(:month; reference = years)`. It is declared by the caller and never detected.
The keywords `map_data`, `point_series` and `nearest` are the `ECCO_procs` functions the adapter calls (`ECCO_map_data`, `map_point_series`,
`nearest_wet_cell`), named so that tests can pass fakes in.
"""
struct ECCOAdapterData
    folder::String
    solution::String
    P::Any
    axis::CyclicAxis
    provenance::Symbol                   # of the axis: `:assumed` (the files carry no time label)
    axis_source::String
    map_data::Any
    point_series::Any
    nearest::Any
    record_reader::Any                   # folder -> number of records of the stored series, or nothing (see `record_count`)
end

"The solution name of a folder: its name without `-stdiags` (`.../ECCO4R4-stdiags` gives `\"ECCO4R4\"`)."
solution_of(folder::AbstractString) = replace(basename(rstrip(String(folder), '/')), r"-stdiags$" => "")

const KNOWN_SOLUTION = r"^(ECCO4R[1-5]|ECCOV4R[1-5]|OCCA2HR[12])$"

"""
    reference_years(solution) -> Union{Nothing,Tuple{Int,Int}}

`ECCO_procs.years_min_max(solution)` for the names it knows, `nothing` for any other (a custom folder), so that no period is invented. The files do
not store the period of the climatology: this is an assumption, shown with the provenance `:assumed`.
"""
reference_years(solution::AbstractString) = occursin(KNOWN_SOLUTION, uppercase(solution)) ? ECCO_procs.years_min_max(uppercase(solution)) : nothing

function month_axis(solution)
    yrs = reference_years(solution)
    yrs === nothing ? CyclicAxis(:month) : CyclicAxis(:month; reference = (Date(yrs[1], 1, 1), Date(yrs[2], 12, 31)))
end

const AXIS_SOURCE = "declared by the explorer: calendar months; the files carry no time label, record 1 is taken to be January, and the reference years are those of the solution name"

function check_parameters(P)
    for f in (:λ, :clim_name, :clim_longname, :clim_colors1, :clim_colors2)
        hasproperty(P, f) || error("ECCOAdapterData: the parameters object has no field $(f); it must be the result of ECCO_procs.parameters(path = folder)")
    end
    (hasproperty(P.λ, :lon) && hasproperty(P.λ, :lat)) || error("ECCOAdapterData: P.λ must have the fields lon and lat")
    length(P.clim_name) == length(P.clim_longname) || error("ECCOAdapterData: clim_name and clim_longname differ in length")
    return P
end

"The series whose length is the record count of the solution: the global mean temperature, one value per month of the record (read from one small file, `THETA_glo3d/glo3d.jld2`)."
const RECORD_PRODUCT = "THETA_glo3d"

function default_record_reader(folder)
    isfile(joinpath(folder, RECORD_PRODUCT, "glo3d.jld2")) || return nothing
    return length(load(ECCOdiag(path = folder, name = RECORD_PRODUCT)))
end

function ECCOAdapterData(folder::AbstractString; solution = solution_of(folder), P = nothing, axis = nothing,
                         load_parameters = ECCO_procs.parameters, map_data = ECCO_procs.ECCO_map_data,
                         point_series = ECCO_procs.map_point_series, nearest = ECCO_procs.nearest_wet_cell, record_reader = default_record_reader)
    dir = abspath(expanduser(String(folder)))
    isdir(dir) || error("ECCO diagnostics folder not found: $dir. The explorer reads a folder that already exists on disk and downloads nothing.")
    PP = check_parameters(P === nothing ? load_parameters(; path = dir) : P)
    ax = axis === nothing ? month_axis(String(solution)) : axis
    return ECCOAdapterData(dir, String(solution), PP, ax, :assumed, AXIS_SOURCE, map_data, point_series, nearest, record_reader)
end

"""
    time_axis(a) -> TimeAxes.CyclicAxis
    axis_provenance(a) -> Symbol
    axis_source(a) -> String

The axis of the stored months, how its facts are known (`:assumed`: nothing was decoded from the files), and the text saying so.
"""
time_axis(a::ECCOAdapterData) = a.axis
axis_provenance(a::ECCOAdapterData) = a.provenance
axis_source(a::ECCOAdapterData) = a.axis_source

"""
    record_count(a) -> Union{Nothing,Int}

The number of monthly records the stored series of the solution hold (312 for ECCO4R4: 26 whole years; 531 for OCCA2HR1: 44 years and 3 months), read from the length of one
small series file (`THETA_glo3d/glo3d.jld2`, read only), or `nothing` when the folder has no such file. The climatology files do not store it. It explains the stored mean
(a mean over all records, which for a record that is not whole years is not the plain average of the 12 months). The reader is the keyword `record_reader` of the constructor.
"""
function record_count(a::ECCOAdapterData)
    n = a.record_reader(a.folder)
    n === nothing && return nothing
    n isa Integer && n >= 0 || error("record_count: the reader gave $(repr(n)), not a count")
    return Int(n)
end

"""
    slot_labels(axis; short = true) -> Vector{String}

The names of the slots of a monthly cyclic axis, one per slot: `"J"`, `"F"`, ... (`short`), or `"Jan"`, `"Feb"`, ... Any other kind is an `ArgumentError`.
"""
function slot_labels(ax::CyclicAxis; short::Bool = true)
    ax.kind === :month || throw(ArgumentError("slot_labels: no names for slots of kind $(repr(ax.kind)); only :month"))
    return [short ? first(monthabbr(k), 1) : monthabbr(k) for k in 1:length(ax)]
end

"""
    lon_convention(a) -> Symbol

`:signed` when the longitudes of the regular grid run from -180 (`P.λ.lon` has negative values), `:unsigned` for 0 to 360.
"""
lon_convention(a::ECCOAdapterData) = minimum(a.P.λ.lon) < 0 ? :signed : :unsigned

"""
    grid(a) -> (lon, lat)

The longitudes (first row of the grid, as stored: signed or unsigned, see [`lon_convention`](@ref)) and latitudes of the regular grid the maps are on: the axes of `map_field(a, ...).field`.
"""
grid(a::ECCOAdapterData) = (lon = a.P.λ.lon[:, 1], lat = a.P.λ.lat[1, :])

colorrange_of(rng) = (Float64(rng[1]), Float64(rng[2]))

function units_of(longname)
    m = match(r"\(([^()]*)\)", longname)
    m === nothing ? "" : String(m.captures[1])
end

"""
    products(a) -> Vector{NamedTuple}

The map products of the folder: `(index, name, longname, units, colorrange_mean, colorrange_std)`. The `mean` ranges also serve the `mon` statistic.
"""
function products(a::ECCOAdapterData)
    P = a.P
    return [(index = i, name = String(P.clim_name[i]), longname = String(P.clim_longname[i]), units = units_of(P.clim_longname[i]),
             colorrange_mean = colorrange_of(P.clim_colors1[P.clim_name[i]]), colorrange_std = colorrange_of(P.clim_colors2[P.clim_name[i]]))
            for i in eachindex(P.clim_name)]
end

"The product the explorer starts on when none is asked for: the surface potential temperature, which anyone can read at first sight."
const DEFAULT_PRODUCT = "THETA_k01"

"""
    default_product(a) -> Int

The index of the product to start on: `DEFAULT_PRODUCT` (`"THETA_k01"`) if the folder has it, else the first product.
"""
function default_product(a::ECCOAdapterData)
    i = findfirst(==(DEFAULT_PRODUCT), a.P.clim_name)
    return i === nothing ? 1 : i
end

# the index of a product given by its short name ("THETA_k01"), its long name, or its index
function product_index(a::ECCOAdapterData, p)
    P = a.P
    n = length(P.clim_name)
    if p isa Integer
        1 <= p <= n || throw(ArgumentError("product index $p is outside 1:$n"))
        return Int(p)
    end
    i = findfirst(==(String(p)), P.clim_name)
    i === nothing && (i = findfirst(==(String(p)), P.clim_longname))
    i === nothing && throw(ArgumentError("unknown product $(repr(p)); there are $n, for example $(join(repr.(first(P.clim_name, min(3, n))), ", "))"))
    return i
end

"""
    map_field(a, product, statistic = "mean"; month = 1) -> NamedTuple

One map of the climatology: `(field, lon, lat, colorrange, title, units, product, statistic, month)`. `product` is a short name, a long name or an
index (see [`products`](@ref)); `statistic` is `"mean"`, `"std"` or `"mon"`, and `month` (a slot of the axis, 1 to `length(time_axis(a))`) is used by `"mon"`
only and is `nothing` in the result for the others. `field` is on the regular grid `(lon, lat)` with `NaN` over land. The colour range is the package's
own for the product (the std range for `"std"`).
"""
function map_field(a::ECCOAdapterData, product, statistic::AbstractString = "mean"; month::Integer = 1)
    statistic in STATISTICS || throw(ArgumentError("statistic must be one of $(join(repr.(STATISTICS), ", ")), got $(repr(statistic))"))
    n = length(a.axis)
    statistic == "mon" && !(1 <= month <= n) && throw(ArgumentError("month must lie in 1:$n, got $month"))
    ip = product_index(a, product)
    P = a.P
    longname = String(P.clim_longname[ip]); short = String(P.clim_name[ip])
    X = ECCOdiag(a.folder, longname, :ECCO_map; P = P, statistic = String(statistic), time = statistic == "mon" ? Int(month) : 1)
    d = a.map_data(X)
    rng = colorrange_of(statistic == "std" ? P.clim_colors2[short] : P.clim_colors1[short])
    return (field = d.field, lon = P.λ.lon[:, 1], lat = P.λ.lat[1, :], colorrange = rng, title = longname, units = units_of(longname),
            product = short, statistic = String(statistic), month = statistic == "mon" ? Int(month) : nothing)
end

"""
    point(a, product, lon, lat) -> NamedTuple

The seasonal cycle at the wet native cell nearest to `(lon, lat)` (longitude in any range, wrapped by `ECCO_procs.nearest_wet_cell`). The result has
`(requested, product, title, units, axis, slots, provenance, cell, values, mean, std, std_note)`: `values` has one value per slot of the axis, `mean` is the
stored mean at the cell and `std` the stored std, which is that of the full-length series (`std_note` says so). Over land `cell`, `values`, `mean` and `std`
are `nothing`; no error. If the file holds a different number of records than the axis has slots, that is an error that says so.
"""
function point(a::ECCOAdapterData, product, lon::Real, lat::Real)
    ip = product_index(a, product)
    P = a.P
    longname = String(P.clim_longname[ip])
    base = (requested = (lon = Float64(lon), lat = Float64(lat)), product = String(P.clim_name[ip]), title = longname, units = units_of(longname),
            axis = a.axis, slots = 1:length(a.axis), provenance = a.provenance)
    cell = a.nearest(P, lon, lat)
    cell === nothing && return merge(base, (cell = nothing, values = nothing, mean = nothing, std = nothing, std_note = ECCO_STD_NOTE))
    s = a.point_series(ECCOdiag(a.folder, longname, :ECCO_map; P = P), cell)
    nv = length(s.values)
    nv == length(a.axis) ||
        error("the file holds $nv records at the cell, but the time axis has $(length(a.axis)) slots ($(a.axis.kind)); the axis is declared by the caller, check it against the files")
    return merge(base, (cell = s.cell, values = collect(Float64, s.values), mean = Float64(s.mean), std = Float64(s.std), std_note = ECCO_STD_NOTE))
end

end
