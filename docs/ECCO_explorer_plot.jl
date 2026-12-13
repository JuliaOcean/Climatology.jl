# -------------------------------------------------------------------
# ECCO Explorer static documentation preview.
#
# Included by make.jl after the downloads there: `ecco_occa_path` is the standard-analysis folder of OCCA2HR1 (from `Climatology.ECCOdiags_add("OCCA2HR1")`)
# and `pth_out` is the folder of the built examples. The explorer reads that folder and downloads nothing; the LLC90 grid and the half-degree
# interpolation file that `ECCO_procs.parameters` needs are the ones the ECCO notebooks of this build already use (see make.jl).
# CairoMakie saves the figure; the app is interactive only when run locally (docs/src/ECCO_explorer.md).
# -------------------------------------------------------------------

using CairoMakie
png_ecco = joinpath(pth_out, "ECCO_explorer_cairo.png")          # file name used by docs/src/ECCO_explorer.md
txt_ecco = joinpath(pth_out, "ECCO_explorer_cairo_stats.txt")    # linked from docs/src/ECCO_explorer.md

println("ECCO Explorer Cairo preview started")
# the solution is given by name: it does not depend on how the data folder is called (it sets the reference years of the axis)
ecco_adapter = Climatology.ECCOExplorer.ECCOAdapter.ECCOAdapterData(ecco_occa_path; solution = "OCCA2HR1")
ecco_docs = Climatology.ECCOExplorer.build_ecco_explorer(; adapter = ecco_adapter, output_dir = joinpath(mktempdir(), "exports"))

CairoMakie.save(png_ecco, ecco_docs.fig)
write(txt_ecco, "Details\n=======\n" * ecco_docs.handles.details_text[] * "\n\nActivity (newest first)\n=======================\n" * join(ecco_docs.handles.activity_lines_obs[], "\n") * "\n")
println(read(txt_ecco, String))
isfile(png_ecco) || error("ECCO Explorer preview was not written: $png_ecco")
println("ECCO Explorer Cairo preview saved: $png_ecco ($(length(ecco_docs.handles.axis)) slots, $(length(Climatology.ECCOExplorer.ECCOAdapter.products(ecco_adapter))) products)")
