# ECCO Explorer, part 1 (no Makie): the ECCO data access and text for the interactive explorer. The figure lives in the extension ClimatologyOISSTExplorerExt
# (ext/ECCOExplorer/ecco_app.jl), which adds the method of `build_ecco_explorer`.
# Experimental (0.x): names and signatures here may change in a minor version.
module ECCOExplorer

include("ecco_adapter.jl")      # module ECCOAdapter
include("ecco_text.jl")         # module ECCOText
include("ecco_export.jl")       # module ECCOExport: output folder, file names, snapshot content (plain data)

"""
    build_ecco_explorer(; adapter, product = nothing, statistic = "mean", month = 1, lon = -30.0, lat = 40.0, centre = -160.0, output_dir = nothing, protected = ()) -> NamedTuple

The interactive figure of the ECCO standard-analysis climatology: a map of one product, and the seasonal cycle at the ocean cell nearest to a point. It needs Makie
(`using WGLMakie` or `using CairoMakie`: the method is in the extension); without it this is a stub and calling it is an error. Nothing is downloaded or written.

- `adapter`: an [`ECCOAdapter.ECCOAdapterData`](@ref), made from a folder that exists on disk.
- `product`: the product to start with (a short name such as `"THETA_k01"`, a long name, or an index); the first product by default.
- `statistic` (`"mean"`, `"std"` or `"mon"`) and `month` (a slot of the axis, used by `"mon"`): the start values of the controls.
- `lon`, `lat`: the point the seasonal cycle starts at (the nearest ocean cell is used).
- `centre`: the longitude at the middle of the map, as for `build_explorer`.
- `output_dir`: the folder the exports are written to (nothing is created until an export is made). Default: `ENV["ECCO_EXPLORER_OUTPUT"]`, else `~/ECCO_explorer_output`. It is refused if it is, lies inside, or contains the diagnostics folder or a folder of `protected`.
- `protected`: more folders the exports must stay away from (the diagnostics folder is always protected).

Returns `(; fig, ax_map, ax_season, handles)`. `handles` holds the controls and Observables the tests and the caller read (`select_at!`, `set_centre!`, the menus, ...).
"""
function build_ecco_explorer end

"""
    define_ecco_explorer(; folder, kw...) -> NamedTuple

`build_ecco_explorer` for the standard-analysis folder `folder` (for example `.../ECCO4R4-stdiags`). The folder must already exist: **nothing is downloaded** (a missing
folder is an error), so the caller prepares the data. The keywords `kw` are those of [`build_ecco_explorer`](@ref) except `adapter`.
"""
define_ecco_explorer(; folder, kw...) = build_ecco_explorer(; adapter = ECCOAdapter.ECCOAdapterData(folder), kw...)

end
