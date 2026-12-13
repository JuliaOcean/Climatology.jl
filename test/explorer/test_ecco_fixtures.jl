# Shared fakes for the ECCO Explorer tests (no data, no downloads, nothing written). Included, not run: after
# `using Climatology.ECCOExplorer.ECCOAdapter`, a test file does `include(joinpath(@__DIR__, "test_ecco_fixtures.jl"))`.
# A 6 x 4 regular grid with signed longitudes, two land cells, three products, fake `ECCO_map_data`, `nearest_wet_cell` and `map_point_series`.
# The field encodes what was asked for (mean 100, std 200, month m 300 + m), and the series at a cell encodes its column, so a test can see what reached what.
using Dates

const LON = [-150.0 + 60.0 * (i - 1) for i in 1:6, j in 1:4]      # -150 ... 150 (signed)
const LAT = [-45.0 + 30.0 * (j - 1) for i in 1:6, j in 1:4]       # -45, -15, 15, 45
const LAND = Set([(2, 3), (5, 1)])                                  # two land cells on the regular grid

const NAMES = ["THETA_k01", "SSH", "BSF"]
const LONGNAMES = ["Potential Temperature (degree C) at level 01", "Free Surface Height (m)", "Horizontal Streamfunction (m3/s)"]
fake_P(; lon = LON, order = 1:3) = (        # `order` permutes the products (a real folder lists them alphabetically, so THETA_k01 is not first)
    λ = (lon = lon, lat = LAT),
    clim_name = NAMES[order],
    clim_longname = LONGNAMES[order],
    clim_colors1 = Dict("THETA_k01" => [-2.0, 30.0], "SSH" => [-1.5, 1.5], "BSF" => [-8.0e7, 1.8e8]),
    clim_colors2 = Dict("THETA_k01" => [0.0, 4.0], "SSH" => [0.0, 0.2], "BSF" => [0.0, 4.0e7]),
)

# a fake `ECCO_map_data`: the field encodes the statistic and the month, so the test can see what was asked for
const CALLS = Ref(NamedTuple[])
function fake_map_data(X)
    push!(CALLS[], (name = X.name, statistic = X.options.statistic, time = X.options.time, path = X.path))
    k = X.options.statistic == "mean" ? 100.0 : X.options.statistic == "std" ? 200.0 : 300.0 + X.options.time
    f = fill(k, 6, 4)
    for (i, j) in LAND; f[i, j] = NaN; end
    (field = f,)
end
# a fake `nearest_wet_cell`: the nearest regular grid point; land gives `nothing`
function fake_nearest(P, lon, lat)
    lon = mod(lon + 180.0, 360.0) - 180.0
    i = argmin(abs.(P.λ.lon[:, 1] .- lon)); j = argmin(abs.(P.λ.lat[1, :] .- lat))
    (i, j) in LAND ? nothing : (f = 1, i = i, j = j, lon = P.λ.lon[i, j], lat = P.λ.lat[i, j], weight = 1.0)
end
fake_series(n) = (X, cell) -> (month = 1:n, values = [10.0 + k + cell.i for k in 1:n], mean = 10.0 + (n + 1) / 2 + cell.i, std = 2.5,
                              cell = (f = cell.f, i = cell.i, j = cell.j, lon = cell.lon, lat = cell.lat), metadata = (path = X.path,))

mk(dir; n = 12, records = 312, kw...) = ECCOAdapterData(dir; solution = "ECCO4R4", P = fake_P(), map_data = fake_map_data, point_series = fake_series(n), nearest = fake_nearest, record_reader = _ -> records, kw...)

