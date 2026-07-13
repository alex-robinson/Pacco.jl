# =============================
#     Program: Pacco.jl
#     Aim: prepare Julia for simulations of PACCO (default_params.jl)
# =============================
source_parameter_file = "default_params.jl"  # Params struct to use

println("Getting Julia ready to run PACCO ...")
using Pkg
Pkg.activate(".")                            # -- activate pacco virtual environment
global pacco_path = pwd()                    # -- determine pacco path. This line assumes we are working from the main PACCO directory

# -- import dependencies
# ---- pacco
using NCDatasets                             # to make outputs and manage inputs (?)
using Insolation                             # to load orbital parameters
using OrdinaryDiffEqLowOrderRK               # solver for ODEs
using JLD2                                   # to save Julia objects
using NaNMath

# ---- plotting
using CairoMakie                             # plotting interface
using DSP                                    # spectral analysis 
using Wavelets                               # wavelet analysis
using ContinuousWavelets                     # ""
using Statistics                             # to make some minor calculations
using StatsBase                              # ""
using Interpolations                         # ""

# -- import model libraries and functions
include("./par/$(source_parameter_file)")    # -- includes source parameter file, loads Params() struct template 

include("./libs/misc.jl")                    # -- includes libraries
include("./libs/nc.jl")
include("./libs/plot_lib.jl")
include("./libs/analysis.jl")

include("./src/lib_pacco.jl")                # -- includes pacco functions
include("./src/pacco_defs.jl")
include("./src/forcing/orbital.jl")          # -- forcing functions
include("./src/physics/climate.jl")          # -- climate functions         
include("./src/physics/geometry.jl")         # -- cryosphere functions
include("./src/physics/dynamics.jl")         # 
include("./src/physics/thermodynamics.jl")   #

println("Done!")

# PACCO header
printstyled("================================================================== \n", color=:light_blue)
printstyled("| PACCO v1.0                                                     | \n", color=:bold)
printstyled("|----------------------------------------------------------------| \n")
printstyled("|    To run model:                                               | \n")
printstyled("|      --> run_pacco(experiment; p)                              | \n")
printstyled("|                                                                | \n")
printstyled("|    To plot results:                                            | \n")
printstyled("|      --> plot_pacco(experiment; vars2plot)                     | \n")
printstyled("|      --> plot_wavelet(experiment; vars2plot)                   | \n")
printstyled("|                                                                | \n")
printstyled("|    Help:                                                       | \n")
printstyled("|      --> `display_pacco_states()` info about `u` states        | \n")
printstyled("================================================================== \n", color=:light_blue)