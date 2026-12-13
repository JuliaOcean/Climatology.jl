using Documenter, Climatology
import MITgcm, MeshArrays, NCDatasets, Pkg
import PlutoSliderServer, CairoMakie
import Climatology: Downloads, DataDeps

Pkg.precompile()

const ClimatologyMakieExt = Base.get_extension(Climatology, :ClimatologyMakieExt)
const ClimatologyNCDatasetsExt = Base.get_extension(Climatology, :ClimatologyNCDatasetsExt)

makedocs(;
    modules=[Climatology, ClimatologyMakieExt],
    format=Documenter.HTML(),
    pages=[
        "Home" => "index.md",
        "Guide" => "Guide.md",
        "Examples" => "examples.md",
        "ECCO" => "ECCO.md",
        "ECCO Explorer" => "ECCO_explorer.md",
        "SST" => "SST.md",
        "OISST Explorer" => "OISST_explorer.md",
        "API" => "API.md",
    ],
    repo="https://github.com/JuliaOcean/Climatology.jl/blob/{commit}{path}#L{line}",
    sitename="Climatology.jl",
    

authors="JuliaOcean <gforget@mit.edu>",
    warnonly = [:cross_references,:missing_docs],
)

Climatology.CBIOMESclim_download()
Climatology.ECCOdiags_add("release2")
ecco_occa_path = Climatology.ECCOdiags_add("OCCA2HR1")      # the folder the ECCO Explorer preview reads (docs/ECCO_explorer_plot.jl)

withenv(MeshArrays.interpolation_setup,"DATADEPS_ALWAYS_ACCEPT"=>true)
earth_jpg=joinpath(MeshArrays.mydatadep("basemap_jpg1"),
       "Blue_Marble_Next_Generation_%2B_topography_%2B_bathymetry.jpg")
fil=Climatology.MeshArrays.demo.download_polygons("countries.geojson")

ENV["OISST_PATH"]=joinpath(tempdir(),"OISST_PATH")
input_path = get(ENV, "OISST_PATH", "files")
files_list=SST_processing.download_files(path=input_path,short_demo=true)
path_OISST_stats=Climatology.downloads.OISST_stats_download()

lst=("ECCO/ECCO_standard_plots.jl","OISST/sst_anomaly_notebook.jl",
    "apps/ECCO_explorer.jl","apps/OISST_explorer.jl",
    "CBIOMES/CBIOMES_climatology_plot.jl",
    "SSH/SatelliteAltimetry.jl","SurfaceFluxes/AirSeaHeatFlux.jl",     
     "OptimalTransport/OptimalTransport_demo.jl","HadIOD/HadIOD_viz.jl")
#"NSLCT/NSLCT_notebook.jl",

pth_out=joinpath(@__DIR__,"build", "examples")
!isdir(pth_out) ? mkdir(pth_out) : nothing

#lst=lst[3:4]
#lst=[]
for i in lst
    println("PlutoSliderServer($i) started")
    fil_in=joinpath(@__DIR__,"..", "examples",i)
    fil_out=joinpath(pth_out,basename(i)[1:end-2]*"html")
    PlutoSliderServer.export_notebook(fil_in)
    mv(fil_in[1:end-2]*"html",fil_out)
    cp(fil_in,fil_out[1:end-4]*"jl")
    println("PlutoSliderServer($i) completed")
end

include("OISST_explorer_plot.jl")
include("ECCO_explorer_plot.jl")

deploydocs(;
    repo="github.com/JuliaOcean/Climatology.jl",
)
