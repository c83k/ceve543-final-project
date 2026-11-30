# 00_setup.jl
#
# Loads every package this project uses. Run it first in a fresh Julia session,
# or put this line at the top of any other script:
#
#     include(joinpath(@__DIR__, "00_setup.jl"))
#
# What it does:
#   1. Switches to this project's own package environment (Project.toml in the repo root)
#   2. Installs any package on the list below that the project doesn't have yet
#   3. Pins OrderedCollections to 1.x (version 2 breaks FlexiChains; see below)
#   4. Loads all the packages
#
# The first run after adding a package can take several minutes (download + compile).
# After that it only takes as long as loading the packages (Turing is the slow one).

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

# ---------------------------------------------------------------------------
# Packages to install from the internet (if the project doesn't have them yet)
# ---------------------------------------------------------------------------
project_packages = [
    # Bayesian modeling and HMMs
    "Turing",              # Bayesian models: @model, sample(...)
    "Bijectors",           # maps constrained parameters (e.g. probabilities) to unconstrained ones
    "HiddenMarkovModels",  # fast HMM forward algorithm and Viterbi
    "FlexiChains",         # the chain object that sample() returns
    "FillArrays",          # memory-light arrays, e.g. Fill(x, n)
    "LogExpFunctions",     # numerically safe log/exp helpers (softmax, logsumexp)
    "MCMCDiagnosticTools", # convergence checks: R-hat and effective sample size (ess_rhat)
    # Data
    "NCDatasets",          # read the CPC NetCDF (.nc) files
    "CSV",                 # read/write .csv files
    "DataFrames",          # tables
    # Plots
    "Plots",               # plotting
    "StatsPlots",          # Plots + statistics plots (distributions, chains)
]

already_have = keys(Pkg.project().dependencies)
to_install = filter(p -> !(p in already_have), project_packages)
if !isempty(to_install)
    println("Installing: ", join(to_install, ", "))
    Pkg.add(to_install)
end

# Fix: FlexiChains 0.6 breaks with OrderedCollections 2.x (sample() ends with
# "MethodError: no method matching OrderedDict..."), so require 1.x.
# Only does anything the first time; after that the pin is saved in Project.toml.
if !haskey(Pkg.project().dependencies, "OrderedCollections")
    Pkg.add(name="OrderedCollections", version="1")
    Pkg.compat("OrderedCollections", "1")
end

Pkg.instantiate()   # makes sure everything in Project.toml is installed on this computer

# ---------------------------------------------------------------------------
# Load packages
# ---------------------------------------------------------------------------

# Built into Julia (nothing to install)
using Random           # random seed
using Statistics       # mean, quantile, ...
using LinearAlgebra    # identity matrix I, etc.
using Dates            # Date, Day
using Printf           # @printf for formatted printing
using Downloads        # downloading files
using Serialization    # save/load Julia objects to disk (serialize / deserialize)

# Installed above
using Turing
using Bijectors
using HiddenMarkovModels
using FlexiChains
using FillArrays
using LogExpFunctions
using MCMCDiagnosticTools
using NCDatasets
using CSV
using DataFrames
using Plots
using StatsPlots

println("Setup done: all packages loaded (environment: ", Base.active_project(), ")")
