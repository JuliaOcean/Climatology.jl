
# -------------------------------------------------------------------
# OISST Explorer static documentation preview.
#
# Built here, not from the Pluto notebook: the package function
# `OISSTExplorer.define_explorer` makes the figure from the demo files and
# the 10x10 degree averages downloaded above (no native Zarr store, no
# WGLMakie, no PlutoUI) and CairoMakie saves it.
# The app is interactive only when run locally (docs/src/OISST_explorer.md).
# -------------------------------------------------------------------

using NCDatasets, CairoMakie
png_wgl = joinpath(pth_out, "OISST_explorer_wgl.png")   # file name kept: docs/src/OISST_explorer.md embeds it

println("OISST Explorer Cairo preview started")
oisst_docs = Climatology.OISSTExplorer.define_explorer(; data_path = input_path, stats_path = path_OISST_stats, output_dir = mktempdir())

CairoMakie.save(png_wgl, oisst_docs.figure)
stats_wgl = joinpath(pth_out, "OISST_explorer_wgl_stats.txt")   # linked from docs/src/OISST_explorer.md
write(stats_wgl, Climatology.OISSTExplorer.explorer_stats(oisst_docs))
println(read(stats_wgl, String))
isfile(png_wgl) || error("OISST Explorer preview was not written: $png_wgl")
println("OISST Explorer Cairo preview saved: $png_wgl ($(length(oisst_docs.days.dates)) days, $(first(oisst_docs.days.dates)) to $(last(oisst_docs.days.dates)); $(oisst_docs.n_cells) box cells)")

deploydocs(;
    repo="github.com/JuliaOcean/Climatology.jl",
)


