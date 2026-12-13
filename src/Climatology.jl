module Climatology

pkg_pth=dirname(pathof(Climatology))

## functions that extensions define more specifically

#e.g. read_Dataset : Placeholder to allow NCDatasets extension, which is activated by `using NCDatasets`.
#e.g. read_nctiles_alias : Placeholder to allow MITgcmTools extension, which is activated by `using MITgcmTools`.

"""
    read_Dataset

alias for NCDatasets.Dataset that is defined by NCDatasets.jl extension
"""
function read_Dataset end
function ECCOdiags_to_nc end
function write_SST_climatology end
function to_monthly_file end
function plot_examples end
function read_nctiles_alias end
function read_mdsio_alias end
function file_IAP end
function read_IAP end
function write_H_to_T end
function write_SLA_PODAAC end
function write_SLA_CMEMS end

## packages that extensions import from Climatology

import Glob, RollingFunctions, JLD2, Statistics, MeshArrays, Printf, Dates, DataStructures
import Dataverse.downloads: Downloads

## main set of functions provided by this package

include("types.jl")
include("TimeAxes.jl")   # module TimeAxes (Dates only); before OISSTExplorer, which will use it
include("downloads.jl")
include("OISST.jl")
include("OISSTExplorer/OISSTExplorer.jl")   # after OISST.jl: the adapter imports SST_FILES, SST_coarse_grain, SST_timeseries
include("SSH.jl")
include("ECCO.jl")
include("ECCOExplorer/ECCOExplorer.jl")   # after ECCO.jl: the adapter calls ECCO_procs
include("GLM.jl")
include("SurfaceFluxes.jl")

import Climatology.downloads: get_ecco_files, get_ecco_variable_if_needed, get_ecco_velocity_if_needed
import Climatology.downloads: get_occa_variable_if_needed, get_occa_velocity_if_needed
import Climatology.downloads: ECCOdiags_add, CBIOMESclim_download, MITPROFclim_download
import DataDeps; import DataDeps: @datadep_str

"""
   examples()

List of examples provided in Climatology.jl (full paths)
"""
function examples()
    nb=joinpath(abspath("/"),split(pathof(Climatology),"/")[2:end-2]...,"examples")
#    ex=glob("*/*.jl",nb)
    ex_known=("CBIOMES_climatology_plot.jl","ECCO_standard_plots.jl",
    "HadIOD_viz.jl","NSLCT_notebook.jl","OptimalTransport_demo.jl")
    ex=[glob("*/"*e,nb)[1] for e in ex_known]
end

## export functionalities

export ECCOdiag, SSTdiag, SeaLevelAnomaly

export @datadep_str, ECCOdiags_add
export ECCOdiags_to_nc, write_SST_climatology
export get_ecco_variable_if_needed, get_ecco_velocity_if_needed
export get_occa_variable_if_needed, get_occa_velocity_if_needed

export ECCO, ECCO_helpers, ECCO_io, ECCO_diagnostics, ECCO_procs
export SST_FILES, SST_coarse_grain, SST_processing, SST_timeseries, SST_scenarios
export ScratchSpaces, read_Dataset, plot_examples

export SLA_PODAAC, SLA_CMEMS, SLA_MAIN

export fit_time_series, simple_monthly_climatology

export SurfaceFluxDiag, ERA5

## initialize data deps

__init__() = begin
    ScratchSpaces.__init__scratch()
    downloads.__init__standard_diags()
    OISSTExplorer._register_hints()
end

end # module
