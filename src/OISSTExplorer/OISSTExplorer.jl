# OISST Explorer, part 1 (no Makie, no Zarr needed): the generic rules, the data-source decision and the OISST data access.
# The figure itself (`build_explorer`) needs Makie and lives in an extension; the Zarr reader needs Zarr and lives in another.
# Experimental (0.x): names and signatures here may change in a minor version.
module OISSTExplorer

include("explorer_core.jl")     # module ExplorerCore
include("oisst_source.jl")      # module OISSTSource
include("oisst_adapter.jl")     # module OISSTAdapter
include("oisst_native_series.jl")   # module OISSTNative (no Zarr); open_store is a stub, its method is in ClimatologyZarrExt
include("entry_points.jl")      # define_explorer, explorer_stats (the figure from files on disk) and the build_explorer stub (its method is in ClimatologyOISSTExplorerExt)

end
