# The OISST Explorer figure (Makie wiring). Loaded when Makie is: `using WGLMakie` or `using CairoMakie`.
# Kept apart from ClimatologyMakieExt so that a fault here cannot stop the ECCO and SST plots from loading.
# Experimental (0.x). The helpers of ExplorerMakie are internal: reach them with
# `Base.get_extension(Climatology, :ClimatologyOISSTExplorerExt).ExplorerMakie`.
module ClimatologyOISSTExplorerExt

using Makie
using Dates
import Climatology.OISSTExplorer: ExplorerCore   # the package's module, imported once: the two files below read it as ..ExplorerCore

include("OISSTExplorer/explorer_makie.jl")     # module ExplorerMakie: helpers shared by the explorers (no data access)
include("OISSTExplorer/explorer_app.jl")       # module ExplorerApp: adds the method of `build_explorer`
include("ECCOExplorer/ecco_app.jl")            # module ECCOApp: adds the method of `build_ecco_explorer` (ECCO code in an extension named for OISST; see that file)

end
