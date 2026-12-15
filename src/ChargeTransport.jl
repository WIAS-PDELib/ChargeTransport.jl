"""
Simulation of charge transport in semiconductors. The drift-diffusion equations are discretized with the
Voronoi finite volume method as implemented in [VoronoiFVM.jl](https://github.com/WIAS-PDELib/VoronoiFVM.jl).
"""
module ChargeTransport
# for @compat
using Compat: @compat
# for documentation
using DocStringExtensions: DocStringExtensions, SIGNATURES, TYPEDEF,
    TYPEDFIELDS, TYPEDSIGNATURES
# grid initializer
using ExtendableGrids: ExtendableGrids, BFaceNodes, BFaceRegions, CellNodes,
    CellRegions, Coordinates, ExtendableGrid,
    NumBFaceRegions, NumCellRegions, append!, dim_space,
    num_cellregions, num_nodes, subgrid
using ExtendableGrids: TokenStream, gettoken, expecttoken
using ForwardDiff: ForwardDiff
# visualizer wrapper
using GridVisualize: GridVisualize, GridVisualizer, reveal, scalarplot!
# for interpolation of data
using Interpolations: Interpolations, Gridded, Linear
# for latex labels
using LaTeXStrings: @L_str, LaTeXString
# local units and constants
using LessUnitful: @local_unitfactors, @ufac_str, @ph_str
# printing
using Printf: @printf
# for interpolation of data
using Roots: Roots, find_zero
# for using in computation of distribution functions
using SpecialFunctions: erfc, erfcinv
# PDE solver with a FVM spatial discretization
using VoronoiFVM: VoronoiFVM, ContinuousQuantity, DiscontinuousQuantity,
    TestFunctionFactory, boundary_dirichlet!, fbernoulli_pm, physics!,
    unknown_indices, value

# for internal data handling (naming "inspired" by DrWatson)
# we do not export these functions
datadir(args...) = joinpath(pkgdir(ChargeTransport), "data", args...)
examplesdir(args...) = joinpath(pkgdir(ChargeTransport), "examples", args...)
parametersdir(args...) = joinpath(pkgdir(ChargeTransport), "parameter_files", args...)

# re-export LessUnitful macros
export @local_unitfactors, @ufac_str, @ph_str

include("ct_constants.jl")

# mark public, but do not export (compat needed for julia < 1.11)
@compat public constants, teSCA_constants, pdelib_constants, unity_constants

##################################################################

export tiny_penalty_value
##################################################################

include("ct_distributions.jl")

export Boltzmann, Blakemore, FermiDiracMinusOne, FermiDiracOneHalfBednarczyk, GaussFermiPaasch, GaussFermiSimpson13, FermiDiracZero
export FermiDiracOneHalfTeSCA
##################################################################

include("ct_datatypes.jl")

export StandardFuncSet
export QType
export QFModelType, DiscontQF, ContQF

export OuterBoundaryModelType, OuterBoundaryModelType, InterfaceModelType
export OhmicContact, SchottkyContact, SchottkyBarrierLowering, MixedOhmicSchottkyContact
export GateContact
export InterfaceNone, InterfaceRecombination

export OhmicContactModelType, OhmicContactDirichlet, OhmicContactRobin

export ModelType, Transient, Stationary

export FluxApproximationType
export ScharfetterGummel, ExcessChemicalPotential, DiffusionEnhanced, DiffusionEnhancedModifiedDrift, GeneralizedSG
export ScharfetterGummelGraded, ExcessChemicalPotentialGraded
export ExcessChemicalPotentialDiffusive, ConcentrationGradient, DensityProduct

export InEquilibrium, OutOfEquilibrium

export GenerationModelType
export GenerationNone, GenerationBeerLambert, GenerationUniform, GenerationUserDefined
export LaserModelType, LaserModelOff, LaserModelOn
export BarrierLoweringType
export BarrierLoweringOn, BarrierLoweringOff
##################################################################

include("physics/density.jl")
include("physics/storage.jl")
include("physics/flux.jl")
include("physics/reaction.jl")
include("physics/recombination.jl")
include("physics/generation.jl")
include("physics/boundary.jl")
include("physics/postprocessing.jl")

export get_BEE, get_DOS, etaFunction, get_density
export breaction!, bstorage!, reaction!, storage!, flux!
export zeroVoltage
export BeerLambert
export storage!
export reaction!, SRHRecombination!, RadiativeRecombination!, SRRecombination!, Photogeneration!
##################################################################

include("system/species.jl")
include("system/params.jl")
include("system/data.jl")
include("system/build.jl")
include("system/solve.jl")

export Params, ParamsNodal, ParamsOptical, Data, System
export BulkRecombination, set_bulk_recombination

export enable_ionic_carrier!
export enable_trap_carrier!, constructGaussFermiSimpson13!

export equilibrium_solve!
export enable_species!, enable_boundary_species!
export solve
export unknowns, NewtonControl, SolverControl
export TestFunctionFactory, integrate, testfunction

export gridplot

export set_contact!
export compute_open_circuit_voltage
export electroNeutralSolution
export electroNeutralSolutionBisection
export show_params, show_paramsoptical, trap_density
export get_current_val, charge_density, integrated_density

##################################################################

include("ct_plotting.jl")

export set_plotting_labels
export plot_densities, plot_energies, plot_doping, plot_electroNeutralSolutionBoltzmann
export plot_solution, plot_IV
export plot_densities!, plot_energies!, plot_doping!, plot_electroNeutralSolutionBoltzmann!
export plot_solution!, plot_IV!
#################################################################
include("ct_io.jl")
export read_diodat

#################################################################

# parameter set (add new sets to the list below)
for parameter_set in [
        :Params_Laser_simple,
        :Params_MOSFET_Si,
        :Params_PSC_PCBM_MAPI_Pedot,
        :Params_PSC_TiO2_MAPI_spiro,
        :Params_PSC_C60_TripleCation_PTAA,
        :Params_PSC_PCBM_MAPI_PTAA,
    ]
    include(parametersdir("$(parameter_set).jl"))
    @eval export $parameter_set
end

end # module
