"""
Type of statistics functions.

"""
const GaussFermiFunctionSet = Union{
    GaussFermiPaasch{Int64}, GaussFermiPaasch{Float64}, GaussFermiSimpson13,
}
const TrapFunctionSet = Union{
    typeof(FermiDiracMinusOne),
    GaussFermiFunctionSet,
}
"""
Set of all statistics functions which can be assigned to a charge carrier via `data.F`.
"""
const StandardFuncSet = Union{
    typeof(Boltzmann), typeof(Blakemore), typeof(FermiDiracMinusOne),
    typeof(FermiDiracOneHalfBednarczyk), typeof(FermiDiracOneHalfTeSCA), typeof(FermiDiracZero),
    TrapFunctionSet,
}
##########################################################

"""
Type of charge carriers and the electric potential (corresponding to VoronoiFVM.jl).

"""
const QType = Union{
    VoronoiFVM.ContinuousQuantity{Int32}, VoronoiFVM.DiscontinuousQuantity{Int32},
    VoronoiFVM.InterfaceQuantity{Int32}, Int64,
}


##########################################################
##########################################################
############      Quasi Fermi potentials      ############


"""
$(TYPEDEF)

Abstract type for continuous quasi Fermi potentials across interior interfaces (default).
"""
abstract type ContQF end

"""
$(TYPEDEF)

Abstract type for quasi Fermi potentials which may be discontinuous across interior interfaces.
"""
abstract type DiscontQF end

"""
Possible types for the regularity of the quasi Fermi potentials at interior interfaces.
"""
QFModelType = Union{Type{ContQF}, Type{DiscontQF}}

##########################################################
##########################################################

############    outer boundary conditions     ############
"""
Abstract type for ohmic contacts as outer boundary model.
"""
abstract type OhmicContact  end


"""
Abstract type for schottky contacts as boundary model.
"""
abstract type SchottkyContact end

"""
Abstract type for a mixed Ohmic and Schottky boundary model,
resulting in all Dirichlet type conditions for electrons, holes
and the electric potential.
"""
abstract type MixedOhmicSchottkyContact end

"""
$(TYPEDEF)

Abstract type for Schottky contacts with barrier lowering due to the image force as outer boundary model.
This model is only implemented in 1D and needs to be chosen at both contacts.
"""
abstract type SchottkyBarrierLowering end

"""
$(TYPEDEF)

Abstract type for gate contacts as outer boundary model. The gate is separated from the semiconductor by an oxide layer, which results in a Robin condition for the electric potential and no-flux conditions for the charge carriers.
"""
abstract type GateContact end

############    inner boundary conditions     ############
"""
$(TYPEDEF)
Abstract type for no interface model.
"""
abstract type InterfaceNone end


"""
$(TYPEDEF)
Abstract type for surface recombination mechanisms.
"""
abstract type InterfaceRecombination end

##########################################################
"""
Possible types of outer boundary model.
"""
const OuterBoundaryModelType = Union{Type{OhmicContact}, Type{SchottkyContact}, Type{SchottkyBarrierLowering}, Type{MixedOhmicSchottkyContact}, Type{GateContact}}


"""
Possible Types of interface model (interior boundary conditions).
"""
const InterfaceModelType = Union{Type{InterfaceNone}, Type{InterfaceRecombination}}

"""
Possible types of boundary models.
"""
const BoundaryModelType = Union{OuterBoundaryModelType, InterfaceModelType}

##########################################################
##########################################################

"""
$(TYPEDEF)

Abstract type for ohmic contacts with a Dirichlet condition for the electric potential (default).
Chosen via `data.ohmicContactModel`.
"""
abstract type OhmicContactDirichlet end

"""
$(TYPEDEF)

Abstract type for ohmic contacts, where charge neutrality at the contact is imposed via a penalty approach. Chosen via `data.ohmicContactModel`.
"""
abstract type OhmicContactRobin  end

"""
Possible mathematical types of ohmic contact boundary model.
"""
const OhmicContactModelType = Union{Type{OhmicContactDirichlet}, Type{OhmicContactRobin}}

##########################################################
##########################################################
"""
$(TYPEDEF)
Abstract type for transient simulations.
"""
abstract type Transient end


"""
$(TYPEDEF)
Abstract type for stationary simulations.
"""
abstract type Stationary end

##########################################################
"""
Possible types which indicate, if we consider stationary or transient problem.
"""
const ModelType = Union{Type{Transient}, Type{Stationary}}

##########################################################
##########################################################
"""
$(TYPEDEF)
Abstract type for Scharfetter-Gummel flux discretization. Choose this one, when the Boltzmann
statistics function is chosen as statistics, check
D. Scharfetter and H. Gummel, “Large-signal analysis of a silicon Read diode oscillator”, IEEE Trans. Electr. Dev., vol. 16, pp. 64–77, 1969.
"""
abstract type ScharfetterGummel end


"""
$(TYPEDEF)
Abstract type for Scharfetter-Gummel flux discretization for graded effective density of
states and/or graded band-edge energies. This means, use this flux when at least one of these
parameters is assumed to be space-dependent.
"""
abstract type ScharfetterGummelGraded end

"""
$(TYPEDEF)
Abstract type for excess chemical potential flux discretization, check  Z. Yu, and R. Dutton,
“SEDAN III – A one-dimensional device simulator”,
http://www-tcad.stanford.edu/tcad/programs/sedan3.html, 1988.
"""
abstract type ExcessChemicalPotential end

"""
$(TYPEDEF)
Abstract type for excess chemical potential flux discretization for graded effective density
of states and/or graded band-edge energies. This means, use this flux when at least one of
these parameters is assumed to be space-dependent.
"""
abstract type ExcessChemicalPotentialGraded end

"""
$(TYPEDEF)
Abstract type for diffusion enhanced flux discretization, check
M. Bessemoulin-Chatard, “A finite volume scheme for convection–diffusion equations with
nonlinear diffusion derived from the Scharfetter–Gummel scheme”, Numerische Mathematik,
vol. 121, pp. 637–670, 2012.
"""
abstract type DiffusionEnhanced end


"""
$(TYPEDEF)

Abstract type for a diffusion enhanced flux discretization with modified drift term, see also
[`DiffusionEnhanced`](@ref).
"""
abstract type DiffusionEnhancedModifiedDrift end


"""
$(TYPEDEF)
Abstract type for generalized Scharfetter-Gummel flux discretization. This flux approximation
results in an implicit equation which needs to be solved and is exact for all Blakemore type
statistics functions with abritary γ, check T. Koprucki and K. Gärtner.
“Discretization scheme for drift-diffusion equations with strong diffusion enhancement”.
In: 12th International Conference on Numerical Simulation of Optoelectronic Devices (NUSOD). 2012, pp. 103–104.
"""
abstract type GeneralizedSG end

##########################################################
"""
Possible types of flux discretization schemes.
"""
const FluxApproximationType = Union{
    Type{ScharfetterGummel}, Type{ExcessChemicalPotential},
    Type{DiffusionEnhanced}, Type{DiffusionEnhancedModifiedDrift}, Type{GeneralizedSG},
    Type{ScharfetterGummelGraded}, Type{ExcessChemicalPotentialGraded},
}

##########################################################
##########################################################
"""
$(TYPEDEF)
Abstract type for equilibrium calculations.
"""
abstract type InEquilibrium end


"""
$(TYPEDEF)
Abstract type for out of equilibrium calculations.
"""
abstract type OutOfEquilibrium end

##########################################################
"""
Possible types for calculation type.
"""
const CalculationType = Union{Type{InEquilibrium}, Type{OutOfEquilibrium}}

##########################################################
##########################################################

abstract type SRHStationary end
abstract type SRHOff        end

##########################################################
"""
Possible type for SRH recombination without traps.
Here, additional SRH model can be included, possibly also with dynamic traps.
"""
const SRHWithoutTrapsType = Union{Type{SRHStationary}, Type{SRHOff}}

const SRHModelType = Union{SRHWithoutTrapsType}

##########################################################

abstract type TrapCaptureEscape end
abstract type NoTrap end

##########################################################
"""
Data type for trap model
"""
const TrapModelType = Union{Type{TrapCaptureEscape}, Type{NoTrap}}

##########################################################
##########################################################

"""
$(TYPEDEF)
Abstract type for uniform generation.
"""
abstract type GenerationUniform end


"""
$(TYPEDEF)
Abstract type for Beer-Lambert generation. Note that this type is implemented, but
not well tested yet.
"""
abstract type GenerationBeerLambert end


"""
$(TYPEDEF)
Abstract type for no generation model.
"""
abstract type GenerationNone end

"""
$(TYPEDEF)
Abstract type for user defined generation.
"""
abstract type GenerationUserDefined end

##########################################################
"""
Possible types for generation model.
"""
const GenerationModelType = Union{
    Type{GenerationUniform}, Type{GenerationBeerLambert},
    Type{GenerationNone}, Type{GenerationUserDefined},
}
##########################################################
##########################################################
"""
$(TYPEDEF)
Abstract type for no laser model.
"""
abstract type LaserModelOff end

"""
$(TYPEDEF)
Abstract type for usage of laser model.
"""
abstract type LaserModelOn end

##########################################################
"""
Possible types for the laser model.
"""
const LaserModelType = Union{
    Type{LaserModelOn}, Type{LaserModelOff},
}
##########################################################
##########################################################

"""
$(TYPEDEF)
Abstract type for the choice of Schottky barrier lowering as boundary conditions.
"""
abstract type BarrierLoweringOn end


"""
$(TYPEDEF)
Abstract type for the neglection of Schottky barrier lowering as boundary conditions.
"""
abstract type BarrierLoweringOff end

##########################################################
"""
Possible types for barrier lowering model.
"""
const BarrierLoweringType = Union{Type{BarrierLoweringOn}, Type{BarrierLoweringOff}}
