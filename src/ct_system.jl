##########################################################
##########################################################
"""
$(TYPEDEF)

A struct holding all necessary information for building bulk recombination.
With help of this constructor we can read out the indices the user chooses for
electron and hole quasi Fermi potentials.

$(TYPEDFIELDS)

"""
mutable struct BulkRecombination

    """
    Index for FVM construction of electron quasi Fermi potential.
    """
    iphin::Int64

    """
    Index for FVM construction of hole quasi Fermi potential.
    """
    iphip::Int64

    """
    Boolean for general present recombination in bulk.
    """
    bulk_recomb::Bool

    """
    Boolean for present Auger recombination in bulk.
    """
    bulk_recomb_Auger::Bool

    """
    Boolean for present radiative recombination in bulk.
    """
    bulk_recomb_radiative::Bool

    """
    DataType for present SRH recombination in bulk. This needs to be a Type due to cases
    with or without mobile traps.
    """
    bulk_recomb_SRH::SRHModelType

    """
    DataType for present trap state in bulk.
    """
    bulk_recomb_trap::TrapModelType

    BulkRecombination() = new()

end


"""
$(SIGNATURES)

Corresponding constructor for the bulk recombination model.
"""
function set_bulk_recombination(;
        iphin = 1, iphip = 2,
        bulk_recomb_Auger = true,
        bulk_recomb_radiative = true,
        bulk_recomb_SRH = true,
        bulk_recomb_trap = NoTrap
    )

    bulkRecombination = BulkRecombination()

    bulkRecombination.iphin = iphin
    bulkRecombination.iphip = iphip

    bulkRecombination.bulk_recomb = any([bulk_recomb_Auger, bulk_recomb_radiative, bulk_recomb_SRH])

    bulkRecombination.bulk_recomb_Auger = bulk_recomb_Auger
    bulkRecombination.bulk_recomb_radiative = bulk_recomb_radiative

    if bulk_recomb_SRH == true
        bulkRecombination.bulk_recomb_SRH = SRHStationary
    else
        bulkRecombination.bulk_recomb_SRH = SRHOff
    end
    bulkRecombination.bulk_recomb_trap = bulk_recomb_trap

    return bulkRecombination

end


###########################################################
###########################################################

"""
$(TYPEDEF)

A struct holding all information necessary on the ionic charge carriers which are
the index of the charge carrier and the respective region in which they are defined.
This struct along with all information necessary will be stored in an Array ionicCarrierList.
Note that it is possible to use ions as well as ion vacancies.

$(TYPEDFIELDS)

"""

mutable struct IonicCarrier

    """
    Index for data construction of ionic charge carrier
    """
    ionicCarrier::Int64

    """
    Corresponding regions where the ionic charge carrier is assumed to be present.
    """
    regions::Array{Int64, 1}

    """
    Corresponding average densities for the ionic charge carrier in each region where it is assumed to be present.
    """
    averageDensity::Union{Nothing, Array{Float64, 1}}

    IonicCarrier() = new()

end


"""
$(TYPEDEF)

A struct holding all information necessary on the trap charge carriers which are
the index of the charge carrier and the respective region in which they are defined.
This struct along with all information necessary will be stored in an Array trapCarrierList.

$(TYPEDFIELDS)

"""

mutable struct TrapCarrier

    """
    Index for data construction of trap charge carrier
    """
    trapCarrier::Int64

    """
    Corresponding regions where the trap charge carrier is assumed to be present.
    """
    regions::Array{Int64, 1}

    TrapCarrier() = new()

end

"""
$(SIGNATURES)

This method takes the user information concerning present ionic charge carriers,
builds a struct of Type IonicCarrier and add this struct to the ionicCarrierList.

The optional keyword `averageDensity` prescribes the mean density of the ionic carrier,
with one entry per region in `regions`. If it is not given, the doping of this carrier is used.
It is only used for the calculation of the ionic band-edge energies, i.e. for
`equilibrium_solve!` with `vacancyEnergyCalculation = true`.
"""
function enable_ionic_carrier!(data; ionicCarrier::Int64, regions::Array{Int64, 1}, averageDensity::Union{Nothing, Array{Float64, 1}} = nothing)

    enableIons = IonicCarrier()

    enableIons.ionicCarrier = ionicCarrier
    enableIons.regions = regions
    # mean density of the ions is optional:
    # nothing -> later the doping (background charge) is used
    if isnothing(averageDensity)
        enableIons.averageDensity = nothing
    else
        if length(averageDensity) != length(regions)
            error("averageDensity needs one entry per region, where ions exist.")
        end
        enableIons.averageDensity = averageDensity
    end

    # set by default for the ionic carrier the Fermi Dirac integral of order -1 as statistics function
    data.F[ionicCarrier] = FermiDiracMinusOne

    push!(data.ionicCarrierList, enableIons)

    return

end


"""
$(SIGNATURES)

This method takes the user information concerning present trap charge carriers,
builds a struct of Type TrapCarrier and add this struct to the trapCarrierList.
"""
function enable_trap_carrier!(data; trapCarrier::Int64, regions::Array{Int64, 1})

    enableTraps = TrapCarrier()

    enableTraps.trapCarrier = trapCarrier
    enableTraps.regions = regions

    push!(data.trapCarrierList, enableTraps)

    data.bulkRecombination.bulk_recomb_trap = TrapCaptureEscape

    #########################################
    ## Choose appropriate statistics function
    #########################################
    ## Detailed balance is only applied to FermiDiracMinusOne or GaussFermi
    if ! (typeof(data.F[trapCarrier]) <: TrapFunctionSet)
        @warn("Escape rate computed using detailed balance is not yet implemented for traps whose occupation is modeled with $(data.F[trapCarrier]). \n Please use one contained in $(TrapFunctionSet)")
    end

    # If a GaussFermi model is chosen, check if the width is non-zero.
    if typeof(data.F[trapCarrier]) <: GaussFermiFunctionSet
        ŝ = data.params.trapDistributionWidth[trapCarrier] / (data.params.temperature * data.constants.k_B)
        if ŝ < 0
            @info "Negative distribution width. Using abs(ŝ)."
            ŝ = abs(ŝ)
        end
        # Soln to Gauss-Fermi integral very well approximated by FermiDiracMinusOne, and narrow widths can cause numerical problems
        if abs(ŝ) < 1.0e-6
            if data.F[trapCarrier] != FermiDiracMinusOne
                @info "Very narrow Gaussian width. Using Fermi-Dirac minus one statistics."
                data.F[trapCarrier] = FermiDiracMinusOne
            end
        else
            data.F[trapCarrier] = GaussFermiPaasch(ŝ)
        end
    end
    #########################################

    return

end

"""
$(SIGNATURES)

This method takes the user information concerning present trap charge carriers,
builds a statistics function for the species itrap which computes the Gauss-Fermi integral with Simpsons 1/3 rule.
"""
function constructGaussFermiSimpson13!(data, itrap::Int64)

    # Physical parameters
    (; k_B, q) = data.constants
    kBT = data.params.temperature * k_B
    Et = data.params.bandEdgeEnergy[itrap]
    sigma = data.params.trapDistributionWidth[itrap]

    # Numerical integration parameters
    nPoints = data.params.numberOfEnergyPoints

    # Sanity checks before setting up function
    if abs(data.params.trapDistributionWidth[itrap]) / kBT < 1.0e-6
        @info "trapDistributionWidth[$(itrap)] is very small. Using Fermi-Dirac minus one"
        data.F[itrap] = FermiDiracMinusOne
        return
    elseif data.params.trapDistributionWidth[itrap] < 0
        @info "trapDistributionWidth[$(itrap)] is negative. Using absolute value"
        data.params.trapDistributionWidth[itrap] = abs(data.params.trapDistributionWidth[itrap])
    end

    if nPoints < 2
        @info "numberOfEnergyPoints = $(nPoints). Defaulting to 1000"
        nPoints = 1000
    end

    data.F[itrap] = GaussFermiSimpson13(sigma, Et, kBT, nPoints)
    return

end

###########################################################
###########################################################

###########################################################
###########################################################

"""
$(TYPEDEF)

A struct holding all information necessary for Schottky barrier lowering boundary
conditions. The implementation of this type of boundary condition needs two additional
species, see the explanation in breaction!(args ..., ::Type{SchottkyBarrierLowering}) for
further information.
$(TYPEDFIELDS)

"""

mutable struct BarrierLoweringSpecies

    """
    Datatype which gives information whether barrier lowering is turned on or off.
    """
    BarrierLoweringOn::BarrierLoweringType

    """
    Index of additional electric potential for the case with standard Schottky contacts.
    """
    ipsiStandard::QType

    """
    Additional species, where the projected gradient of the electric potential without
    Schottky barrier lowering is stored.
    """
    ipsiGrad::QType

    """
    Boundary region numbers, where Schottky barrier lowering boundary conditions are defined.
    """
    breg::Array{Int64, 1}

    """
    This quantity is needed to define the generic operator.
    """

    idx::Union{VoronoiFVM.SparseSolutionIndices, LinearIndices{2, Tuple{Base.OneTo{Int64}, Base.OneTo{Int64}}}}

    BarrierLoweringSpecies() = new()

end


###########################################################
###########################################################
"""
$(TYPEDEF)

A struct holding the physical region dependent parameters for
a drift-diffusion simulation of a semiconductor device.

$(TYPEDFIELDS)

"""
mutable struct Params

    ###############################################################
    ####                   integer numbers                     ####
    ###############################################################
    """
    Number of subregions ``\\mathbf{\\Omega}_k`` within the domain ``\\mathbf{\\Omega}``.
    """
    numberOfRegions::Int64

    """
    Number of boundary regions ``(\\partial \\mathbf{\\Omega})_k`` such that
    `` \\partial \\mathbf{\\Omega} = \\cup_k (\\partial \\mathbf{\\Omega})_k``.
    Note that here are inner and outer boundaries calculated.
    """
    numberOfBoundaryRegions::Int64

    """
    Number of moving charge carriers.
    """
    numberOfCarriers::Int64

    """
    Parameter for the direction of illumination. If illumination is coming from the left,
    then set this value to 1. Otherwise, if the illumination comes from the right,
    set this value to -1.
    """
    invertedIllumination::Int64

    """
    Number of points to be used in numerical integration of Gauss-Fermi integrals
    """
    numberOfEnergyPoints::Int64

    ###############################################################
    ####                     real numbers                      ####
    ###############################################################
    """
    A given constant temperature.
    """
    temperature::Float64

    """
    The parameter of the Blakemore statistics (needed for the generalizedSG flux).
    """
    γ::Float64

    """
    Prefactor of electro-chemical reaction of internal boundary conditions.
    """
    r0::Float64

    """
    Prefactor for stationary SRH recombination.
    """
    prefactor_SRH::Float64

    """
    Parameter for the shift of generation peak of the Beer-Lambert generation profile.
    """
    generationPeak::Float64


    ###############################################################
    ####              number of boundary regions               ####
    ###############################################################

    """
    An array for the given Schottky barriers at present Schottky contacts.
    """
    SchottkyBarrier::Array{Float64, 1}

    """
    An array containing a constant value for the applied voltage.
    """
    contactVoltage::Array{Float64, 1}

    """
    An array containing a constant value for the electric potential
    in case of Dirichlet boundary conditions.
    """
    bψEQ::Array{Float64, 1}

    """
    An array containing constant values for the absolute dielectric permittivity
    of the oxide at gate contacts.
    """
    dielectricConstantOxideGate::Array{Float64, 1}

    """
    An array containing constant values for the oxide thickness at gate contacts.
    """
    thicknessOxideGate::Array{Float64, 1}

    """
    An array containing constant values for the surface charge density at gate contacts.
    """
    surfaceChargeDensityGate::Array{Float64, 1}

    ###############################################################
    ####                  number of carriers                   ####
    ###############################################################
    """
    An array with the corresponding charge numbers
    ``z_\\alpha`` for all carriers ``\\alpha``.
    """
    chargeNumbers::Array{Float64, 1}
    """
    An array with the corresponding trap distribution width for each trap species.
    """
    trapDistributionWidth::Array{Float64, 1}

    ###############################################################
    ####    number of boundary regions x number of carriers    ####
    ###############################################################
    """
    An array with the corresponding boundary band-edge energy values
    ``E_\\alpha`` in each region for each carrier ``\\alpha``.
    """
    bBandEdgeEnergy::Array{Float64, 2}

    """
    An array with the corresponding boundary effective density of states values
    ``N_\\alpha`` for each carrier ``\\alpha``.
    """
    bDensityOfStates::Array{Float64, 2}


    """
    A 2D array with the corresponding boundary mobility values `` \\mu_\\alpha``
    in each boundary region for each carrier ``\\alpha``.
    """
    bMobility::Array{Float64, 2}

    """
    A 2D array with the corresponding boundary doping values for each carrier ``\\alpha``.
    """
    bDoping::Array{Float64, 2}

    """
    A 2D array with the corresponding boundary velocity values for each carrier ``\\alpha``,
    when assuming Schottky contacts.
    """
    bVelocity::Array{Float64, 2}

    """
    An array to define the reaction coefficient at internal boundaries.
    """
    bReactionCoefficient::Array{Float64, 2}


    ###############################################################
    ####   number of bregions x 2 (for electrons and holes!)   ####
    ###############################################################
    """
    A 2D array with the corresponding recombination surface boundary velocity values
    for electrons and holes.
    """
    recombinationSRHvelocity::Array{Float64, 2}


    """
    A 2D array with the corresponding recombination surface boundary density values
    for electrons and holes.
    """
    bRecombinationSRHTrapDensity::Array{Float64, 2}


    """
    A 2D array with the corresponding recombination surface recombination velocities.
    """
    bRecombinationSRHLifetime::Array{Float64, 2}

    """
    A 2D array containing the equilibrium density of electric charge carriers at the boundary.
    """
    bDensityEQ::Array{Float64, 2}


    ###############################################################
    ####        number of regions x number of carriers         ####
    ###############################################################
    """
    A 2D array with the corresponding doping values for each carrier ``\\alpha`` on each region.
    """
    doping::Array{Float64, 2}

    """
    A 2D array with the corresponding effective density of states values ``N_\\alpha``
    for each carrier ``\\alpha`` on each region.
    """
    densityOfStates::Array{Float64, 2}

    """
    A 2D array with the corresponding band-edge energy values ``E_\\alpha``
    for each carrier ``\\alpha`` on each region.
    """
    bandEdgeEnergy::Array{Float64, 2}

    """
    A 2D array with the corresponding mobility values ``\\mu_\\alpha``
    for each carrier ``\\alpha`` on each region.
    """
    mobility::Array{Float64, 2}


    ###############################################################
    #### number of regions x 2 (for electrons and holes only!) ####
    ###############################################################
    """
    A 2D array with the corresponding SRH lifetimes ``\\tau_n, \\tau_p``
    for electrons and holes.
    """
    recombinationSRHLifetime::Array{Float64, 2}

    """
    A 2D array with the corresponding time-independent SRH trap densities
    ``n_{\\tau}, p_{\\tau}`` for electrons and holes.
    """
    recombinationSRHTrapDensity::Array{Float64, 2}

    """
    A 2D array with the corresponding Auger coefficients for electrons and holes.
    """
    recombinationAuger::Array{Float64, 2}

    ###############################################################
    #### (number of regions)^2 x number of carriers            ####
    ###############################################################
    """
    A 2D array with the trap capture rates
    """
    recombinationTrapCaptureRates::Array{Float64, 3}
    ###############################################################
    ####                   number of regions                   ####
    ###############################################################
    """
    A region dependent dielectric constant.
    """
    dielectricConstant::Array{Float64, 1}

    """
    A region dependent image force dielectric constant.
    """
    dielectricConstantImageForce::Array{Float64, 1}

    """
    A region dependent array for the prefactor in the generation process which is the
    incident photon flux.
    """
    generationIncidentPhotonFlux::Array{Float64, 1}

    """
    A region dependent array for an uniform generation rate.
    """
    generationUniform::Array{Float64, 1}

    """
    A region dependent array for the absorption coefficient in the generation process.
    """
    generationAbsorption::Array{Float64, 1}

    """
    A region dependent array for the radiative recombination rate.
    """
    recombinationRadiative::Array{Float64, 1}

    ###############################################################
    Params() = new() # standard constructor

end

"""
$(TYPEDSIGNATURES)

Simplified constructor for Params which only takes the numberOfRegions, numberOfBoundaryRegions and numberOfCarriers as argument.

"""
function Params(numberOfRegions, numberOfBoundaryRegions, numberOfCarriers)

    @local_unitfactors K s

    params = Params()

    ###############################################################
    ####                   integer numbers                     ####
    ###############################################################
    params.numberOfRegions = numberOfRegions
    params.numberOfBoundaryRegions = numberOfBoundaryRegions
    params.numberOfCarriers = numberOfCarriers
    params.invertedIllumination = 1                       # we assume that light enters from the left.
    params.numberOfEnergyPoints = 10_000

    ###############################################################
    ####                     real numbers                      ####
    ###############################################################
    params.temperature = 300 * K
    params.γ = 0.27                 # parameter for Blakemore statistics
    params.r0 = 0.0                 # r0 prefactor electro-chemical reaction
    params.prefactor_SRH = 1.0
    params.generationPeak = 0.0     # parameter which shifts Beer-Lambert generation peak

    ###############################################################
    ####              number of boundary regions               ####
    ###############################################################
    params.SchottkyBarrier = zeros(Float64, numberOfBoundaryRegions)
    params.contactVoltage = zeros(Float64, numberOfBoundaryRegions)
    params.bψEQ = zeros(Float64, numberOfBoundaryRegions)
    params.dielectricConstantOxideGate = zeros(Float64, numberOfBoundaryRegions)
    params.thicknessOxideGate = zeros(Float64, numberOfBoundaryRegions)
    params.surfaceChargeDensityGate = zeros(Float64, numberOfBoundaryRegions)

    ###############################################################
    ####                  number of carriers                   ####
    ###############################################################
    params.chargeNumbers = zeros(Float64, numberOfCarriers)
    params.trapDistributionWidth = zeros(Float64, numberOfCarriers)

    ###############################################################
    ####     number of carriers x number of boundary regions   ####
    ###############################################################
    params.bBandEdgeEnergy = zeros(Float64, numberOfCarriers, numberOfBoundaryRegions)
    params.bDensityOfStates = ones(Float64, numberOfCarriers, numberOfBoundaryRegions)
    params.bMobility = ones(Float64, numberOfCarriers, numberOfBoundaryRegions)
    params.bDoping = zeros(Float64, numberOfCarriers, numberOfBoundaryRegions)
    params.bVelocity = zeros(Float64, numberOfCarriers, numberOfBoundaryRegions)
    params.bReactionCoefficient = 1.0e15 / s * ones(numberOfCarriers, numberOfBoundaryRegions)

    ###############################################################
    ####   2 x number of bregions (for electrons and holes!)   ####
    ###############################################################
    params.recombinationSRHvelocity = zeros(Float64, 2, numberOfBoundaryRegions)
    params.bRecombinationSRHTrapDensity = zeros(Float64, 2, numberOfBoundaryRegions)
    params.bRecombinationSRHLifetime = zeros(Float64, 2, numberOfBoundaryRegions)
    params.bDensityEQ = zeros(Float64, 2, numberOfBoundaryRegions)

    ###############################################################
    ####        number of carriers x number of regions         ####
    ###############################################################
    params.doping = zeros(Float64, numberOfCarriers, numberOfRegions)
    params.densityOfStates = ones(Float64, numberOfCarriers, numberOfRegions)
    params.bandEdgeEnergy = zeros(Float64, numberOfCarriers, numberOfRegions)
    params.mobility = ones(Float64, numberOfCarriers, numberOfRegions)

    ###############################################################
    #### 2 x number of regions (for electrons and holes only!) ####
    ###############################################################
    params.recombinationSRHLifetime = zeros(Float64, numberOfCarriers, numberOfRegions)
    params.recombinationSRHTrapDensity = zeros(Float64, numberOfCarriers, numberOfRegions)
    params.recombinationAuger = zeros(Float64, numberOfCarriers, numberOfRegions)

    ###############################################################
    #### (Number of carriers)^2 x number of regions            ####
    ###############################################################

    params.recombinationTrapCaptureRates = zeros(Float64, numberOfCarriers, numberOfCarriers, numberOfRegions)

    ###############################################################
    ####                   number of regions                   ####
    ###############################################################
    params.dielectricConstant = ones(Float64, numberOfRegions)
    params.dielectricConstantImageForce = zeros(Float64, numberOfRegions)
    params.generationUniform = zeros(Float64, numberOfRegions)
    params.generationIncidentPhotonFlux = zeros(Float64, numberOfRegions)
    params.generationAbsorption = zeros(Float64, numberOfRegions)
    params.recombinationRadiative = zeros(Float64, numberOfRegions)

    ###############################################################
    return params

end

"""
$(TYPEDSIGNATURES)

Deprecated!

Simplified constructor for Params which only takes the grid and the numberOfCarriers as argument.

"""
function Params(grid::ExtendableGrid, numberOfCarriers)
    @warn "Creating Params with a grid is deprecated and will be removed in future versions of ChargeTransport. Please call `Params(grid[NumCellRegions], grid[NumBFaceRegions], numberOfCarriers)`"
    return Params(grid[NumCellRegions], grid[NumBFaceRegions], numberOfCarriers)
end

###########################################################
###########################################################

"""
$(TYPEDEF)

A struct holding the physical nodal, i.e. space-dependent parameters for
a drift-diffusion simulation of a semiconductor device.

$(TYPEDFIELDS)

"""
mutable struct ParamsNodal

    ###############################################################
    ####                    number of nodes                    ####
    ###############################################################
    """
    A node dependent dielectric constant.
    """
    dielectricConstant::Array{Float64, 1}

    """
    A 1D array with the corresponding doping values on each node.
    """
    doping::Array{Float64, 1}
    ###############################################################
    ####          number of nodes x number of carriers         ####
    ###############################################################
    """
    A 2D array with the corresponding mobility values ``\\mu_\\alpha`` for each carrier
    ``\\alpha`` on each node.
    """
    mobility::Array{Float64, 2}

    """
    A 2D array with the corresponding effective density of states values ``N_\\alpha`` for
    each carrier ``\\alpha`` on each node.
    """
    densityOfStates::Array{Float64, 2}

    """
    A 2D array with the corresponding band-edge energy values ``E_\\alpha`` for each carrier
    ``\\alpha`` on each node.
    """
    bandEdgeEnergy::Array{Float64, 2}

    ###############################################################
    ParamsNodal() = new()

end


"""
$(TYPEDSIGNATURES)

Simplified constructor for ParamsNodal which only takes the grid
and the numberOfCarriers as argument.

"""
function ParamsNodal(grid, numberOfCarriers)

    numberOfNodes = num_nodes(grid) # = length(grid[Coordinates][1,:])

    ###############################################################

    paramsnodal = ParamsNodal()

    ###############################################################
    ####                    number of nodes                    ####
    ###############################################################
    paramsnodal.dielectricConstant = zeros(Float64, numberOfNodes)
    paramsnodal.doping = zeros(Float64, numberOfNodes)

    ###############################################################
    ####          number of nodes x number of carriers         ####
    ###############################################################
    paramsnodal.mobility = zeros(Float64, numberOfCarriers, numberOfNodes)
    paramsnodal.densityOfStates = zeros(Float64, numberOfCarriers, numberOfNodes)
    paramsnodal.bandEdgeEnergy = zeros(Float64, numberOfCarriers, numberOfNodes)

    ###############################################################
    return paramsnodal

end

###########################################################
###########################################################


"""
$(TYPEDEF)

A struct holding the physical parameters for the Helmholtz equation simulation in a laser.
$(TYPEDFIELDS)
"""
mutable struct ParamsOptical

    ###############################################################
    ####                     real numbers                      ####
    ###############################################################
    """
    The wavelength for the laser on hand.
    """
    laserWavelength::Float64

    """
    The laser power.
    """
    power::Float64

    ###############################################################
    ####                   number of regions                   ####
    ###############################################################
    """
    A region dependent array for the absorption coefficient in the
    absorption function in the medium.
    """
    absorption_0::Array{Float64, 1}

    """
    A region dependent array for the gain model coefficient.
    """
    gain_0::Array{Float64, 1}

    """
    A region dependent array for the refractive index coefficient.
    """
    refractiveIndex_0::Array{Float64, 1}

    """
    A region dependent array for the second refractive index coefficient.
    """
    refractiveIndex_d::Array{Float64, 1}

    """
    A region dependent array for the refractive index exponent.
    """
    refractiveIndex_γ::Array{Float64, 1}

    ###############################################################
    ####                 number of eigenvalues                 ####
    ###############################################################
    """
    An array of the eigenvalues.
    """
    eigenvalues::Array{Complex{Float64}, 1}

    ###############################################################
    ####        number of carriers x number of regions         ####
    ###############################################################
    """
    A 2D array with the corresponding free carrier absorption values.
    """
    absorptionFreeCarriers::Array{Float64, 2}

    ###############################################################
    ####        number of nodes x number of eigenvalues        ####
    ###############################################################
    """
    A 2D array with the corresponding eigenvector for eah eigenvalue.
    """
    eigenvectors::Array{Complex{Float64}, 2}

    ###############################################################
    ####        number of carriers + 1 x number of nodes       ####
    ###############################################################
    """
    A 2D array with the calculated solutions ``\\varphi_n``,
    ``\\varphi_p`` and``\\psi`` in all the nodes.
    """
    oldSolution::Array{Float64, 2}

    ###############################################################
    ParamsOptical() = new()

end


"""
$(TYPEDSIGNATURES)
Simplified constructor for ParamsOptical which only takes the grid,
numberOfCarriers and numberOfEigenvalues as argument.
"""
function ParamsOptical(grid, numberOfCarriers, numberOfEigenvalues)

    numberOfNodes = num_nodes(grid)
    numberOfRegions = grid[NumCellRegions]
    ###############################################################

    paramsoptical = ParamsOptical()

    ###############################################################
    ####                     real numbers                      ####
    ###############################################################
    paramsoptical.laserWavelength = 0.0
    paramsoptical.power = 0.0

    ###############################################################
    ####                   number of regions                   ####
    ###############################################################
    paramsoptical.absorption_0 = zeros(Float64, numberOfRegions)
    paramsoptical.gain_0 = zeros(Float64, numberOfRegions)
    paramsoptical.refractiveIndex_0 = zeros(Float64, numberOfRegions)
    paramsoptical.refractiveIndex_d = zeros(Float64, numberOfRegions)
    paramsoptical.refractiveIndex_γ = zeros(Float64, numberOfRegions)

    ###############################################################
    ####                 number of eigenvalues                 ####
    ###############################################################
    paramsoptical.eigenvalues = zeros(Complex, numberOfEigenvalues)

    ###############################################################
    ####        number of carriers x number of regions         ####
    ###############################################################
    paramsoptical.absorptionFreeCarriers = zeros(Float64, numberOfCarriers, numberOfRegions)

    ###############################################################
    ####        number of nodes x number of eigenvalues        ####
    ###############################################################
    paramsoptical.eigenvectors = zeros(Complex, numberOfNodes, numberOfEigenvalues)

    ###############################################################
    ####        number of carriers + 1 x number of nodes       ####
    ###############################################################
    paramsoptical.oldSolution = zeros(Float64, numberOfCarriers + 1, numberOfNodes)

    ###############################################################
    return paramsoptical
end

###########################################################
###########################################################


"""
$(TYPEDEF)

A struct holding all data information including model and numerics information,
but also all physical parameters for a drift-diffusion simulation of a semiconductor device.

$(TYPEDFIELDS)

"""
mutable struct Data{
        TFuncs <: Function,
        TVoltageFunc <: Function,
        TGenerationData <: Union{Array{Float64, 1}, Array{Float64, 2}, Array{Float64, 3}, Function},
        TParamsUser, TCustomReaction,
    }

    ###############################################################
    ####                   model information                   ####
    ###############################################################
    """
    An array with the corresponding distribution function ``\\mathcal{F}_\\alpha`` for all
    carriers ``\\alpha``.
    """
    F::Array{TFuncs, 1}

    """
    A datatype containing the information, whether at least on quasi Fermi potential is
    assumed to be continuous or discontinuous.
    """
    qFModel::QFModelType

    """
    An array with the measure of each region of the domain.
    """
    regionVolumes::Array{Float64, 1}

    """
    An array of DataTypes with the type of boundary model for each boundary
    (interior and exterior).
    """
    boundaryType::Array{BoundaryModelType, 1}

    """
    An array containing predefined functions for the applied bias in dependence of time
    at each outer boundary.
    """
    contactVoltageFunction::Array{TVoltageFunc, 1}

    """
    A struct containing information concerning the bulk recombination model.
    """
    bulkRecombination::BulkRecombination

    """
    A function/array containing the user-specific photogeneration rate,
    used for `generationModel = GenerationUserDefined`.
    It can be a function `(node, data) -> G` which is specified in the user example
    and may depend on space, region and time (`node.time`),
    or an array of nodal values which is read in and calculated with,
    e.g., an external software.
    """
    generationData::TGenerationData

    """
    A datatype defining whether the user wants to use the laser model or not.
    """
    laserModel::LaserModelType

    ###############################################################
    ####        Information on present charge carriers         ####
    ###############################################################

    """
    An array containing information on whether charge carriers are continuous or
    discontinuous. This is needed for building the AbstractQuantities which handle the
    indices of charge carriers on different regions.
    """
    isContinuous::Array{Bool, 1}

    """
    This list stores all charge carriers with the correct type needed for VoronoiFVM.
    """
    chargeCarrierList::Array{QType, 1}


    """
    This list stores all electric carrier indices, i.e. the one of electrons and holes.
    """
    electricCarrierList::Array{Int64, 1}

    """
    This list contains all defined ionic carriers as a struct of Type IonicCarrier with
    all needed information on the ionic carriers (can be either ions or ion vacancies).
    """
    ionicCarrierList::Array{IonicCarrier, 1}

    """
    This list stores all defined trap carriers as a struct of Type TrapCarrier with
    all needed information on the trap carriers.
    """
    trapCarrierList::Array{TrapCarrier, 1}


    """
    This variable stores the index of the electric potential. Based on the user choice we have
    with this new type the opportunity to simulate discontinuous unknowns.
    """
    index_psi::QType

    """
    This is a struct containing all information necessary to simulate Schottky Barrier Lowering.
    """
    barrierLoweringInfo::BarrierLoweringSpecies

    ###############################################################
    ####                 Numerics information                  ####
    ###############################################################
    """
    A DataType for the flux discretization method.
    """
    fluxApproximation::Array{FluxApproximationType, 1}

    """
    A DataType for equilibrium or out of equilibrium calculations.
    """
    calculationType::CalculationType

    """
    A DataType for transient or stationary calculations.
    """
    modelType::ModelType

    """
    A DataType for for generation model.
    """
    generationModel::GenerationModelType

    """
    An embedding parameter used to solve the nonlinear Poisson problem, where for
    λ1 = 0 the right hand-side is set to zero whereas for
    for λ1 = 1 we have a full space charge density.
    """
    λ1::Float64

    """
    An embedding parameter for the generation rate.
    """
    λ2::Float64

    """
    An embedding parameter for an electrochemical reaction.
    """
    λ3::Float64

    """
    A boolean which helps to influence the applied scan protocol by the user.
    """
    generationComplete::Bool

    """
    Possibility to change the implementation of the ohmic contact boundary model
    for the electric potential (Dirichlet or Robin)
    """
    ohmicContactModel::OhmicContactModelType

    ###############################################################
    ####             Templates for DOS and BEE                 ####
    ###############################################################

    """
    Within this template, information concerning the band-edge energy
    of each carrier is stored locally which saves allocations.
    We have two of such templates due to the two point flux approximation schemes.
    """
    tempBEE1::Array{Float64, 1}

    """
    See the description of tempBEE1.
    """
    tempBEE2::Array{Float64, 1}

    """
    Within this template, information concerning the effective DOS
    of each carrier is stored locally which saves allocations.
    We have two of such templates due to the two point flux approximation schemes.
    """
    tempDOS1::Array{Float64, 1}

    """
    See the description of tempDOS2.
    """
    tempDOS2::Array{Float64, 1}

    ###############################################################
    ####          Physical parameters as own structs           ####
    ###############################################################
    """
    A struct holding all region dependent parameter information. For more information see
    struct Params.
    """
    params::Params

    """
    A struct holding all space dependent parameter information. For more information see
    struct ParamsNodal.
    """
    paramsnodal::ParamsNodal

    """
    A struct holding the physical parameters for the Helmholtz equation simulation in a laser.
    """
    paramsoptical::ParamsOptical

    """
    A struct holding the dimensionless physical constants used for the simulations.
    """
    constants::Constants

    """
    A struct for user defined parameters. `nothing` by default.
    """
    paramsuser::TParamsUser

    """
        Custom user defined reaction. Empty by default.
    """
    customReaction!::TCustomReaction

    ###############################################################
    Data{TFuncs, TVoltageFunc, TGenerationData, TParamsUser, TCustomReaction}() where {TFuncs, TVoltageFunc, TGenerationData, TParamsUser, TCustomReaction} = new()

end


"""
$(TYPEDSIGNATURES)

Simplified constructor for Data which only takes the grid
and the numberOfCarriers as argument. Here, all necessary information
including the physical parameters, but also some numerical information
are located.

"""
function Data(
        grid, numberOfCarriers;
        constants = ChargeTransport.constants,
        contactVoltageFunction = [zeroVoltage for i in 1:grid[NumBFaceRegions]],
        generationData = [0.0],
        statfunctions::Type{TFuncs} = StandardFuncSet,
        paramsuser = nothing,
        customReaction! = (y, u, node, data) -> nothing,
        numberOfEigenvalues = 0
    ) where {TFuncs}

    numberOfBoundaryRegions = grid[NumBFaceRegions]
    numberOfRegions = grid[NumCellRegions]

    ###############################################################
    # save the type of the inserted contact voltage function
    TypeVoltageFunc = Union{}

    for ii in eachindex(contactVoltageFunction)
        TypeVoltageFunc = Union{TypeVoltageFunc, typeof(contactVoltageFunction[ii])}
    end

    # save the type of generation data
    TypeGenerationData = typeof(generationData)

    # construct a data struct
    data = Data{TFuncs, TypeVoltageFunc, TypeGenerationData, typeof(paramsuser), typeof(customReaction!)}()

    ###############################################################
    ####                   model information                   ####
    ###############################################################

    # Choose statistical relation between density and qF potential
    # options: Boltzmann, FermiDiracOneHalfBednarczyk,
    #          FermiDiracOneHalfTeSCA FermiDiracMinusOne, Blakemore, FermiDiracZero, GaussFermiPaasch, GaussFermiSimpson13
    data.F = TFuncs[ Boltzmann for i in 1:numberOfCarriers]
    data.qFModel = ContQF

    data.regionVolumes = zeros(numberOfRegions)
    for ireg in 1:numberOfRegions
        subg = subgrid(grid, [ireg])
        data.regionVolumes[ireg] = sum(subg[ExtendableGrids.CellVolumes])
    end

    data.boundaryType = BoundaryModelType[InterfaceNone for i in 1:numberOfBoundaryRegions]
    data.contactVoltageFunction = contactVoltageFunction
    data.generationData = generationData

    # bulkRecombination is a struct holding the input information
    data.bulkRecombination = BulkRecombination()
    data.bulkRecombination.bulk_recomb = false   # by default recombination is set off, if not set otherwise by user
    data.bulkRecombination.bulk_recomb_SRH = SRHOff

    if numberOfEigenvalues == 0
        data.laserModel = LaserModelOff        # by default, no laser model is used
    else
        data.laserModel = LaserModelOn         # this is needed to define the stimulated recombination in ct_physics.jl
    end

    ###############################################################
    ####        Information on present charge carriers         ####
    ###############################################################
    # default values for most simple case
    data.isContinuous = Bool[true for ii in 1:numberOfCarriers]
    data.chargeCarrierList = QType[ii  for ii in 1:numberOfCarriers]
    data.electricCarrierList = Int64[ii for ii in 1:2]                       # electrons and holes
    data.ionicCarrierList = IonicCarrier[]
    data.trapCarrierList = TrapCarrier[]
    data.index_psi = numberOfCarriers + 1
    data.barrierLoweringInfo = BarrierLoweringSpecies()
    data.barrierLoweringInfo.BarrierLoweringOn = BarrierLoweringOff # set in general case barrier lowering off

    ###############################################################
    ####                 Numerics information                  ####
    ###############################################################
    ## Following choices are possible for the flux discretization scheme: ScharfetterGummel,
    ## ScharfetterGummelGraded, ExcessChemicalPotential, ExcessChemicalPotentialGraded,
    ## DiffusionEnhanced, GeneralizedSG
    data.fluxApproximation = FluxApproximationType[ExcessChemicalPotential for i in 1:numberOfCarriers]
    data.calculationType = OutOfEquilibrium      # do performances InEquilibrium or OutOfEquilibrium
    data.modelType = Stationary                  # indicates if we need additional time dependent part
    data.generationModel = GenerationNone        # generation model
    data.λ1 = 1.0                   # λ1: embedding parameter for NLP
    data.λ2 = 1.0                   # λ2: embedding parameter for G
    data.λ3 = 1.0                   # λ3: embedding parameter for electro chemical reaction
    data.generationComplete = false # set this by default to false
    data.ohmicContactModel = OhmicContactDirichlet # OhmicContactRobin also possible

    ###############################################################
    ####             Templates for DOS and BEE                 ####
    ###############################################################

    data.tempBEE1 = zeros(Float64, numberOfCarriers)
    data.tempBEE2 = zeros(Float64, numberOfCarriers)
    data.tempDOS1 = ones(Float64, numberOfCarriers)
    data.tempDOS2 = ones(Float64, numberOfCarriers)

    ###############################################################
    ####          Physical parameters as own structs           ####
    ###############################################################
    data.params = Params(grid[NumCellRegions], numberOfBoundaryRegions, numberOfCarriers)
    data.paramsnodal = ParamsNodal(grid, numberOfCarriers)
    data.paramsoptical = ParamsOptical(grid, numberOfCarriers, numberOfEigenvalues)
    data.paramsuser = paramsuser
    data.customReaction! = customReaction!
    ###############################################################

    data.constants = constants

    return data

end

###########################################################
###########################################################


"""
$(TYPEDEF)

A struct holding all information necessary for a drift-diffusion type system.

$(TYPEDFIELDS)

"""
mutable struct System

    """
    A struct holding all data information, see Data
    """
    data::Data

    """
    A struct holding system information for the finite volume system.
    """
    fvmsys::VoronoiFVM.AbstractSystem

    ###############################################################
    System() = new()

end


"""
$(SIGNATURES)

System constructor which builds all necessary information needed based on the input parameters
with special regard to the quasi Fermi potential model. This is the main struct in which all
information on the input data, but also on the solving system, are stored.

"""
function System(grid, data; kwargs...)

    # We have currently two cases, where we use the discontinuous qF framework:
    # 1. interface charge carriers are defined
    # 2. the user chooses by themselves at least one discontinuous qF

    if all(data.isContinuous) == false
        data.qFModel = DiscontQF
    end

    # At this point, we choose a system based on usual integer indexing or quantity indexing.
    ctsys = build_system(grid, data, data.qFModel; kwargs...)

    return ctsys

end


"""
$(TYPEDSIGNATURES)

The core of the system constructor. Here, the system for continuous quasi Fermi potentials is build.

"""
function build_system(grid, data, ::Type{ContQF}; kwargs...)

    #################################################################################
    ##### Set the recombinations parameters correctly based on user information #####

    # put Auger, radiative and SRH recombination on or off (based on user information)
    if data.bulkRecombination.bulk_recomb_Auger == false
        data.params.recombinationAuger .= 0.0
    end

    if data.bulkRecombination.bulk_recomb_radiative == false
        data.params.recombinationRadiative .= 0.0
    end

    if data.bulkRecombination.bulk_recomb_SRH == SRHOff
        data.params.prefactor_SRH = 0.0
        # need to define at least one entry within each region to be non-zero. Otherwise get a NaN expression in reaction.
        for ireg in 1:grid[NumCellRegions]
            data.params.recombinationSRHTrapDensity[1, ireg] = 1.0
            data.params.recombinationSRHLifetime[1, ireg] = 1.0
        end
    end

    #################################################################################
    #####    Check, if Schottky barrier lowering conditions applicable or not   #####

    boundaryReg = Int64[]
    for ibreg in eachindex(data.boundaryType)
        if data.boundaryType[ibreg] == SchottkyBarrierLowering
            push!(boundaryReg, ibreg)
        end
    end

    if dim_space(grid) > 1 && !isempty(boundaryReg)
        error("Schottky Barrier Lowering so far only implemented in 1D.")
    elseif dim_space(grid) == 1 && length(boundaryReg) == 1
        error("Schottky Barrier Lowering only working for two contacts.")
    elseif dim_space(grid) == 1 && !isempty(boundaryReg)
        data.barrierLoweringInfo.BarrierLoweringOn = BarrierLoweringOn
    end

    #################################################################################
    #####        Set carrier lists correctly based on user information          #####
    #####    Build system for VoronoiFVM and enable carriers accordingly        #####
    ctsys = System()
    ctsys.data = data

    if data.barrierLoweringInfo.BarrierLoweringOn == BarrierLoweringOff
        physics = VoronoiFVM.Physics(
            data = data,
            flux = flux!,
            reaction = reaction!,
            storage = storage!,
            breaction = breaction!,
            bstorage = bstorage!,
            bflux = bflux!
        )
    else # in this case we add the generic operator
        physics = VoronoiFVM.Physics(
            data = data,
            flux = flux!,
            reaction = reaction!,
            storage = storage!,
            breaction = breaction!,
            bstorage = bstorage!,
            bflux = bflux!,
            generic = generic_operator!
        )
    end

    ctsys.fvmsys = VoronoiFVM.System(grid, physics; kwargs...)

    data = ctsys.fvmsys.physics.data
    params = data.params
    T = params.temperature
    (; k_B, q) = data.constants
    ######################################
    # continuous case = integer indexing
    data.chargeCarrierList = collect(1:data.params.numberOfCarriers)
    # data.electricCarrierList = [iphin, iphip]
    num_species_sys = data.params.numberOfCarriers + 1
    data.index_psi = num_species_sys

    ionicCarrierListHelp = Int64[]
    trapCarrierListHelp = Int64[]
    # store indices of ionic carriers
    for iicc in data.ionicCarrierList
        push!(ionicCarrierListHelp, iicc.ionicCarrier)
    end
    for iicc in data.trapCarrierList
        push!(trapCarrierListHelp, iicc.trapCarrier)
    end

    # put all non-ionic and non-trap carriers present everywhere
    for icc in data.chargeCarrierList
        if (icc ∉ ionicCarrierListHelp) && (icc ∉ trapCarrierListHelp)
            enable_species!(ctsys, icc, 1:data.params.numberOfRegions)
        end
    end

    # if ionic carriers are present
    for iicc in data.ionicCarrierList
        enable_species!(ctsys, iicc.ionicCarrier, iicc.regions)

        for ireg in iicc.regions

            icc = iicc.ionicCarrier # species number chosen by user
            iphin = data.bulkRecombination.iphin # integer index of φ_n
            iphip = data.bulkRecombination.iphip # integer index of φ_p

            ## in case user did not define any energy, give some suitable initial guess
            if data.params.bandEdgeEnergy[icc, ireg] == 0.0

                Finv(u) = log(u / (1 - u))               # inverse of Fermi-Dirac of order -1
                Ca = params.doping[icc, ireg]
                Na = params.densityOfStates[icc, ireg]
                za = params.chargeNumbers[icc]
                Ec = params.bandEdgeEnergy[iphin, ireg]
                Ev = params.bandEdgeEnergy[iphip, ireg]
                Nc = params.densityOfStates[iphin, ireg]
                Nv = params.densityOfStates[iphip, ireg]
                C = params.doping[iphin, ireg] - params.doping[iphip, ireg]
                Nintr = sqrt(Nc * Nv * exp((Ec - Ev) / (-k_B * T)))

                psi_reg = (Ec + Ev) / (2 * q) - 0.5 * (k_B * T / q) * log(Nc / Nv) + (k_B * T / q) * asinh(C / (2 * Nintr))
                Ea = k_B * T / za * Finv(Ca / Na) + q * psi_reg
                Ea = round(Ea / q, digits = 3) * q
                data.params.bandEdgeEnergy[icc, ireg] = Ea

            end

        end

    end

    # if traps are present
    for iicc in data.trapCarrierList
        enable_species!(ctsys, iicc.trapCarrier, iicc.regions)
    end


    # enable lastly the electric potential on whole domain
    enable_species!(ctsys, data.index_psi, 1:data.params.numberOfRegions)

    ######################################
    # Fill in boundary parameters. By default, we set the boundary values the same as the adjacent inner cell.
    for ibreg in 1:data.params.numberOfBoundaryRegions
        ibregIndex = findfirst(==(ibreg), grid[BFaceRegions]) # index of first b face with boundary region ibreg

        # as alternative, one could have:
        # ibface = grid[BFaceFaces][ibregIndex] # general face number of boundary face
        # icell = grid[FaceCells][1, ibface] # adjacent cell, by default the first entry is non-zero
        icell = grid[ExtendableGrids.BFaceCells][1, ibregIndex] # adjacent cell, by default the first entry is non-zero

        ireg = grid[CellRegions][icell] # region number to which the cell belongs

        for icc in data.chargeCarrierList # do it for each charge carrier
            if iszero(data.paramsnodal.densityOfStates[icc, :]) && isone(data.params.bDensityOfStates[icc, ibreg]) # only fill in boundary values, if user did not implement nodal variant
                data.params.bDensityOfStates[icc, ibreg] = data.params.densityOfStates[icc, ireg]
            end

            if iszero(data.paramsnodal.bandEdgeEnergy[icc, :]) && iszero(data.params.bBandEdgeEnergy[icc, ibreg])
                data.params.bBandEdgeEnergy[icc, ibreg] = data.params.bandEdgeEnergy[icc, ireg]
            end

            if iszero(data.paramsnodal.doping) && iszero(data.params.bDoping[icc, ibreg])
                data.params.bDoping[icc, ibreg] = data.params.doping[icc, ireg]
            end
        end

    end

    ######################################
    # add here additional electric potential and boundary species in case of Schottky
    # barrier lowering conditions
    if data.barrierLoweringInfo.BarrierLoweringOn == BarrierLoweringOn

        data.barrierLoweringInfo.ipsiStandard = data.index_psi + 1
        data.barrierLoweringInfo.ipsiGrad = data.index_psi + 2
        data.barrierLoweringInfo.breg = boundaryReg

        enable_species!(ctsys, data.barrierLoweringInfo.ipsiStandard, 1:data.params.numberOfRegions)
        enable_boundary_species!(ctsys, data.barrierLoweringInfo.ipsiGrad, boundaryReg)

        # for detection of number of species
        VoronoiFVM.increase_num_species!(ctsys.fvmsys, num_species_sys)

        data.barrierLoweringInfo.idx = unknown_indices(unknowns(ctsys))

    end

    # for detection of number of species
    VoronoiFVM.increase_num_species!(ctsys.fvmsys, num_species_sys)

    return ctsys

end

"""
$(TYPEDSIGNATURES)

The core of the system constructor. Here, the system for discontinuous quasi Fermi potentials is build.

"""
function build_system(grid, data, ::Type{DiscontQF}; kwargs...)

    #################################################################################
    ##### Set the recombinations parameters correctly based on user information #####

    # put Auger, radiative and SRH recombination on or off (based on user information)
    if data.bulkRecombination.bulk_recomb_Auger == false
        data.params.recombinationAuger .= 0.0
    end

    if data.bulkRecombination.bulk_recomb_radiative == false
        data.params.recombinationRadiative .= 0.0
    end

    if data.bulkRecombination.bulk_recomb_SRH == SRHOff
        data.params.prefactor_SRH = 0.0
        # need to define at least one entry within each region to be non-zero. Otherwise get a NaN expression in reaction.
        for ireg in 1:grid[NumCellRegions]
            data.params.recombinationSRHTrapDensity[1, ireg] = 1.0
            data.params.recombinationSRHLifetime[1, ireg] = 1.0
        end
    end

    #################################################################################
    ##### Set carrier lists correctly based on user information #####

    fvmsys = VoronoiFVM.System(grid; kwargs...)

    #########################################
    # electrons and holes
    iphin = data.bulkRecombination.iphin # integer index of φ_n
    iphip = data.bulkRecombination.iphip # integer index of φ_p

    data.chargeCarrierList[iphin] = DiscontinuousQuantity(fvmsys, 1:data.params.numberOfRegions, id = iphin)
    data.chargeCarrierList[iphip] = DiscontinuousQuantity(fvmsys, 1:data.params.numberOfRegions, id = iphip)
    data.electricCarrierList = [iphin, iphip]

    #########################################
    # if ionic carriers are present
    for icc in data.ionicCarrierList
        enable_species!(ctsys, icc.ionicCarrier, icc.regions)
    end
    #########################################
    # if traps are present
    for icc in data.trapCarrierList
        enable_species!(ctsys, icc.trapCarrier, icc.regions)
    end
    #########################################
    data.index_psi = ContinuousQuantity(fvmsys, 1:data.params.numberOfRegions)

    #########################################
    # Fill in boundary parameters. By default, we set the boundary values the same as the adjacent inner cell.
    for ibreg in 1:data.params.numberOfBoundaryRegions
        ibregIndex = findfirst(==(ibreg), grid[BFaceRegions]) # index of first b face with boundary region ibreg

        # as alternative, one could have:
        # ibface = grid[BFaceFaces][ibregIndex] # general face number of boundary face
        # icell = grid[FaceCells][1, ibface] # adjacent cell, by default the first entry is non-zero
        icell = grid[ExtendableGrids.BFaceCells][1, ibregIndex] # adjacent cell, by default the first entry is non-zero

        ireg = grid[CellRegions][icell] # region number to which the cell belongs

        for icc in data.chargeCarrierList # do it for each charge carrier
            if iszero(data.paramsnodal.densityOfStates[icc, :]) && isone(data.params.bDensityOfStates[icc, ibreg]) # only fill in boundary values, if user did not implement nodal variant
                data.params.bDensityOfStates[icc, ibreg] = data.params.densityOfStates[icc, ireg]
            end

            if iszero(data.paramsnodal.bandEdgeEnergy[icc, :]) && iszero(data.params.bBandEdgeEnergy[icc, ibreg])
                data.params.bBandEdgeEnergy[icc, ibreg] = data.params.bandEdgeEnergy[icc, ireg]
            end

            if iszero(data.paramsnodal.doping) && iszero(data.params.bDoping[icc, ibreg])
                data.params.bDoping[icc, ibreg] = data.params.doping[icc, ireg]
            end
        end

    end

    #########################################
    # DA: Note that Schottky barrier lowering is for the discontinuous case not implemented yet.

    #################################################################################
    #####                 Build system for VoronoiFVM                           #####

    physics = VoronoiFVM.Physics(
        data = data,
        flux = flux!,
        reaction = reaction!,
        breaction = breaction!,
        storage = storage!,
        bstorage = bstorage!,
        bflux = bflux!
    )

    # add the defined physics to system
    physics!(fvmsys, physics)

    ctsys = System()
    ctsys.fvmsys = fvmsys
    ctsys.data = data

    return ctsys

end

"""
$(TYPEDSIGNATURES)

System constructor for the poisson system. This system is used within the alternative base implementation of equilibrium_solve, where poissonOnly = true.
If `embedding = true`, the space charge is scaled with the VoronoiFVM embedding parameter and the
system has to be solved with `embed = [0.0, 1.0]`, see `poisson_reaction_embed!`.

"""
function poisson_system(ctsys; embedding = false, kwargs...)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data

    reaction = embedding ? poisson_reaction_embed! : poisson_reaction!

    if data.barrierLoweringInfo.BarrierLoweringOn == BarrierLoweringOff
        sys = VoronoiFVM.System(
            grid;
            flux = poisson_flux!, reaction = reaction, breaction = poisson_breaction!,
            data = data,
            species = [1], # ipsi = 1
            kwargs...
        )
        return sys
    end

    # Schottky barrier lowering: ipsi = 1, ipsiStandard = 2, boundary species ipsiGrad = 3
    ipsi = 1
    ipsiStandard = 2
    ipsiGrad = 3

    # empty container for indices of the reduced system (barrierLoweringInfo.idx corresponds to full system)
    idx = Ref{fieldtype(BarrierLoweringSpecies, :idx)}()
    generic = (f, u, sys, data) -> _barrierLoweringGradient!(f, u, sys, idx[], ipsiStandard, ipsiGrad)

    sys = VoronoiFVM.System(
        grid;
        flux = poisson_flux!, reaction = reaction, breaction = poisson_breaction!,
        generic = generic,
        data = data,
        species = [ipsi, ipsiStandard],
        kwargs...
    )
    VoronoiFVM.enable_boundary_species!(sys, ipsiGrad, data.barrierLoweringInfo.breg)
    idx[] = unknown_indices(VoronoiFVM.unknowns(sys))

    return sys
end

# initial value of the poisson system: psi0 (also for ipsiStandard with Schottky barrier lowering, ipsiGrad = 0)
function _poisson_inival(eqsys, psi0Vector, data)

    ipsi = 1
    ipsiStandard = 2

    inival = VoronoiFVM.unknowns(eqsys)
    inival[ipsi, :] .= psi0Vector

    if data.barrierLoweringInfo.BarrierLoweringOn == BarrierLoweringOn
        inival[ipsiStandard, :] .= psi0Vector
    end

    return inival
end

###########################################################
###########################################################

function show_params(ctsys::System)

    params = ctsys.data.params
    for name in fieldnames(typeof(params))[1:end]
        @printf("%30s = ", name)
        println(getfield(params, name))
    end

    return
end

function show_paramsoptical(ctsys::System)              # ZA: find command to shorten very long vectors in terminal output

    paramsoptical = ctsys.data.paramsoptical
    for name in fieldnames(typeof(paramsoptical))[1:end]
        @printf("%30s = ", name)
        println(display(getfield(paramsoptical, name)))
    end

    return
end

function Base.show(io::IO, this::ParamsNodal)
    for name in fieldnames(typeof(this))[1:end]
        @printf("%30s = ", name)
        println(io, getfield(this, name))
    end
    return
end

###########################################################
###########################################################

"""
$(TYPEDSIGNATURES)

Master function which applies the voltage ``\\Delta u``at the
boundary ibreg for the chosen contact model.

"""

set_contact!(ctsys, ibreg, ; Δu) = __set_contact!(ctsys, ibreg, Δu, ctsys.data.boundaryType[ibreg])

# For schottky contacts
function __set_contact!(ctsys, ibreg, Δu, ::Type{SchottkyContact})

    ctsys.fvmsys.physics.data.params.contactVoltage[ibreg] = Δu
    ctsys.data.params.contactVoltage[ibreg] = Δu
    return

end

# For internal boundaries, do nothing
function __set_contact!(ctsys, ibreg, Δu, ::InterfaceModelType)
    return
end

# For schottky contacts with barrier lowering
function __set_contact!(ctsys, ibreg, Δu, ::Type{SchottkyBarrierLowering})

    # set Schottky barrier and applied voltage
    ctsys.data.params.contactVoltage[ibreg] = Δu
    return

end


function __set_contact!(ctsys, ibreg, Δu, ::Type{OhmicContact})

    ctsys.fvmsys.physics.data.params.contactVoltage[ibreg] = Δu
    ctsys.data.params.contactVoltage[ibreg] = Δu
    return

end


function __set_contact!(ctsys, ibreg, Δu, ::Type{MixedOhmicSchottkyContact})

    ctsys.fvmsys.physics.data.params.contactVoltage[ibreg] = Δu
    ctsys.data.params.contactVoltage[ibreg] = Δu
    return

end

function __set_contact!(ctsys, ibreg, Δu, ::Type{GateContact})

    ctsys.fvmsys.physics.data.params.contactVoltage[ibreg] = Δu
    ctsys.data.params.contactVoltage[ibreg] = Δu

    return
end

###########################################################
###########################################################
# Wrappers for methods of VoronoiFVM

enable_species!(ctsys::System, ispecies, regions) = VoronoiFVM.enable_species!(ctsys.fvmsys, ispecies, regions)
enable_boundary_species!(ctsys::System, ispecies, regions) = VoronoiFVM.enable_boundary_species!(ctsys.fvmsys, ispecies, regions)

unknowns(ctsys::System) = VoronoiFVM.unknowns(ctsys.fvmsys)

solve(ctsys::System; kwargs...) = VoronoiFVM.solve(ctsys.fvmsys; kwargs...)

VoronoiFVM.TestFunctionFactory(ctsys::System) = VoronoiFVM.TestFunctionFactory(ctsys.fvmsys)
integrate(ctsys::System, tf, solution, inival, Δt) = VoronoiFVM.integrate(ctsys.fvmsys, tf, solution, inival, Δt)
integrate(ctsys::System, tf, solution) = VoronoiFVM.integrate(ctsys.fvmsys, tf, solution)
integrate(ctsys::System, F::Function, U; kwarges...) = VoronoiFVM.integrate(ctsys.fvmsys, F, U; kwarges...)
testfunction(factory::VoronoiFVM.TestFunctionFactory, bc0, bc1) = VoronoiFVM.testfunction(factory::VoronoiFVM.TestFunctionFactory, bc0, bc1)


# Solver Control and Newton Control are the same
function NewtonControl()

    control = VoronoiFVM.SolverControl()
    control.handle_exceptions = true # put by default handle exceptions to true

    return control
end

function SolverControl()

    control = VoronoiFVM.SolverControl()
    control.handle_exceptions = true # put by default handle exceptions to true

    return control
end
###########################################################
###########################################################

# Wrappers for GridVisualize

gridplot(grid::ExtendableGrid; Plotter, kwargs...) = GridVisualize.gridplot(grid::ExtendableGrid; Plotter, kwargs...)

###########################################################
###########################################################

"""
$(TYPEDSIGNATURES)

Function which calculates the equilibrium solution in case of non-present fluxes and zero bias.

If `poissonOnly = true`, the equilibrium is computed from a reduced Poisson-only system
(φ_n = φ_p = 0) with the electroneutral potential as initial guess and Dirichlet value
at Ohmic contacts. `psi0Values` (one value per cell region) can be passed to skip the
bisection in [`electroNeutralSolutionBisection`](@ref).

"""
function equilibrium_solve!(
        ctsys::System; inival = VoronoiFVM.unknowns(ctsys.fvmsys, inival = 0.0),
        control = VoronoiFVM.NewtonControl(), nonlinear_steps = 20.0,
        vacancyEnergyCalculation::Bool = false,
        poissonOnly::Bool = false, psi0Vector = nothing,
        verbose::Bool = false, maxiter::Int64 = 15, energyDigits::Int64 = 4, ionDensityTol::Float64 = 0.0, verboseEnergy = false
    ) # last ones are extended-only keywords for vacancyEnergyCalculation = true

    if poissonOnly
        # check, if poissonOnly is applicable
        data = ctsys.fvmsys.physics.data
        for ibreg in eachindex(data.boundaryType)
            if data.boundaryType[ibreg] ∉ (OhmicContact, SchottkyContact, SchottkyBarrierLowering, MixedOhmicSchottkyContact, GateContact, InterfaceNone, InterfaceRecombination)
                error("poissonOnly = true is not yet implemented for boundary type $(data.boundaryType[ibreg]). Use poissonOnly = false.")
            end
        end

        # without energy calculation, one Poisson-only solve is enough
        if !vacancyEnergyCalculation
            return _equilibrium_solve_poisson!(ctsys; control, psi0Vector)
        end
    end

    # by default vacancyEnergyCalculation is false
    # argument poissonOnly is provided, so that it can be used for vacancyEnergyCalculation = true
    return _equilibrium_solve!(Val(vacancyEnergyCalculation), ctsys; inival, control, nonlinear_steps, verbose, maxiter, energyDigits, ionDensityTol, verboseEnergy, poissonOnly)

end

"""
$(TYPEDSIGNATURES)

If Newton does not converge from ψ0 directly, solve the Poisson-only system via VoronoiFVM embedding (homotopy):
the space charge is scaled with p ∈ [0, 1], p = 0: linear Poisson, p = 1: full problem.
Same idea as the λ1 loop for the full system, but with adaptive step size control. Returns the solution at p = 1.

"""
function _poisson_solve_embedded(ctsys, psi0Vector, control)

    eqsys = poisson_system(ctsys; embedding = true)
    inival = _poisson_inival(eqsys, psi0Vector, ctsys.fvmsys.physics.data)

    ipsi = 1

    embed_control = deepcopy(control) # original control unchanged for full system solves
    embed_control.handle_exceptions = true # failed Newton solve -> smaller step in p
    embed_control.Δp = 0.01     # initial step in p, small enough to avoid failed first steps (e.g. Ex103)
    embed_control.Δp_grow = 10.0 # step growth after successful steps: 0.01, 0.11, 1 (if Δu_opt does not limit)
    embed_control.Δp_min = 1.0e-6
    embed_control.damp_initial = 1.0
    embed_control.Δu_opt = 0.5  # max. desired change of ψ (V) per step in p

    # default in VoronoiFVM: delta = (system, u, v, t, Δt) -> norm(system, u - v, Inf) (all species)
    # measure Δu only on ψ
    embed_control.delta = (sys, u, v, t, Δt) -> VoronoiFVM.norm(u[ipsi, :] - v[ipsi, :], Inf)

    tsol = VoronoiFVM.solve(eqsys; inival, control = embed_control, embed = [0.0, 1.0])

    # with handle_exceptions = true, the embedding may return before reaching p = 1
    if !(tsol.t[end] ≈ 1.0)
        error("poissonOnly = true: embedding stopped at p = $(tsol.t[end]) < 1. Use poissonOnly = false or adjust Newton control parameters.")
    end

    return tsol.u[end]
end

"""
$(TYPEDSIGNATURES)

Alternative base implementation of equilibrium_solve: poissonOnly = true.
Also used for each energy evaluation if vacancyEnergyCalculation = true.

"""
function _equilibrium_solve_poisson!(ctsys::System; control, psi0Vector = nothing)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data
    params = ctsys.fvmsys.physics.data.params
    paramsnodal = ctsys.fvmsys.physics.data.paramsnodal
    bnode = grid[BFaceNodes]
    ipsi = data.index_psi
    (; k_B, q) = data.constants

    # we set zero voltage for each charge carrier at all outer boundaries
    for ibreg in grid[BFaceRegions]
        set_contact!(ctsys, ibreg, Δu = 0.0)
    end

    # check whether nodal parameters are given
    nodalParams = !iszero(paramsnodal.doping) || !iszero(paramsnodal.densityOfStates) || !iszero(paramsnodal.bandEdgeEnergy)

    if nodalParams && isnothing(psi0Vector)
        # nodal parameters: electroneutral solution per node
        psi0Vector = electroNeutralSolutionBisection(ctsys; nodal = true)
    else
        # no nodal parameters: electroneutral solution per region
        if isnothing(psi0Vector)
            psi0Vector = electroNeutralSolutionBisection(ctsys)
        end
    end

    # store psi0 for all boundary faces in params.bψEQ (read by poisson_breaction! for OhmicContact)
    bfaceregions = grid[BFaceRegions]
    for ibface in 1:ExtendableGrids.num_bfaces(grid)
        params.bψEQ[bfaceregions[ibface]] = psi0Vector[bnode[1, ibface]]
    end

    # we use a smaller system with N unknowns for the equilibrium solution.
    # without ionic carriers: direct solve, with embedding as fallback.
    # with ionic carriers: embedding right away, since the high ionic charge
    # typically lets the direct Newton iteration oscillate (e.g. Ex103).
    if isempty(data.ionicCarrierList)
        eqsys = poisson_system(ctsys)
        inival = _poisson_inival(eqsys, psi0Vector, data)

        eqsol = try
            VoronoiFVM.solve(eqsys; inival, control)
        catch err
            # only retry if the Newton iteration itself failed
            if !(err isa Union{VoronoiFVM.AssemblyError, VoronoiFVM.ConvergenceError})
                rethrow()
            end
            _poisson_solve_embedded(ctsys, psi0Vector, control)
        end
    else
        eqsol = _poisson_solve_embedded(ctsys, psi0Vector, control)
    end

    # extend the solution to the full 3N system
    sol = VoronoiFVM.unknowns(ctsys.fvmsys, inival = 0.0)   # φn = φp = 0
    sol[ipsi, :] .= eqsol[1, :]

    if data.barrierLoweringInfo.BarrierLoweringOn == BarrierLoweringOn
        ipsiStandard = data.barrierLoweringInfo.ipsiStandard
        ipsiGrad = data.barrierLoweringInfo.ipsiGrad
        sol[ipsiStandard, :] .= eqsol[2, :] # reduced ipsiStandard solution
        # ipsiGrad only lives on the two outer contacts (1D, see generic_operator!)
        for inode in (1, num_nodes(grid))
            sol[ipsiGrad, inode] = eqsol[3, inode] # reduced ipsiGrad solution
        end
    end

    for ibreg in grid[BFaceRegions]
        # here we assume that in multidimensions, we receive a constant value of the electric potential at the boundary
        # check for applications, where this is not the case
        bψVal = view(sol[ipsi, :], subgrid(grid, [ibreg], boundary = true))[1]
        params.bψEQ[ibreg] = bψVal
    end

    # calculate equilibrium densities (especially needed for Schottky boundary conditions)
    for icc in data.electricCarrierList
        for ibreg in grid[BFaceRegions]
            Ncc = params.bDensityOfStates[icc, ibreg] + paramsnodal.densityOfStates[icc, bnode[ibreg]]
            Ecc = params.bBandEdgeEnergy[icc, ibreg] + paramsnodal.bandEdgeEnergy[icc, bnode[ibreg]]

            eta = params.chargeNumbers[icc] / (k_B * params.temperature / q) * ((sol[icc, bnode[ibreg]] - sol[ipsi, bnode[ibreg]]) + Ecc / q)
            params.bDensityEQ[icc, ibreg] = Ncc * data.F[icc](eta)
        end
    end

    # set now calculationType to OutOfEquilibrium for further calculations
    data.calculationType = OutOfEquilibrium

    # loop for generation
    inival = sol # extended equilibrium solution as initial value for the full system
    if data.generationModel != GenerationNone

        # this flag is needed, when the user e.g. defines customized contactVoltageFunctions. Set it to false at the beginning
        data.generationComplete = false

        # since the constant which represents the constant quasi Fermi potential of anion vacancies is undetermined, we need
        # to fix it in this loop, since we have no applied bias. Otherwise we get convergence errors
        for iicc in data.ionicCarrierList
            icc = iicc.ionicCarrier # species number chosen by user

            for ibreg in 1:grid[NumBFaceRegions]
                ctsys.fvmsys.boundary_factors[icc, ibreg] = 1.0e30
                ctsys.fvmsys.boundary_values[icc, ibreg] = 0.0
            end
        end
        for iicc in data.trapCarrierList
            icc = iicc.trapCarrier # species number chosen by user

            for ibreg in 1:grid[NumBFaceRegions]
                ctsys.fvmsys.boundary_factors[icc, ibreg] = 1.0e30
                ctsys.fvmsys.boundary_values[icc, ibreg] = 0.0
            end
        end

        # these values are needed for putting the generation slightly on
        I = collect(20:-1:0.0)
        LAMBDA = 10 .^ (-I)

        for istep in 1:(length(I) - 1)
            # turn slowly generation on
            ctsys.data.λ2 = LAMBDA[istep + 1]

            if control.verbose == "n"
                println("increase generation with λ2 = $(ctsys.data.λ2)")
            end

            sol = VoronoiFVM.solve(ctsys.fvmsys, inival = inival, control = control)
            inival = sol
        end
    end # generation loop

    # put here back the homogeneous Neumann boundary conditions.
    for iicc in data.ionicCarrierList
        icc = iicc.ionicCarrier # species number chosen by user

        for ibreg in 1:grid[NumBFaceRegions]
            ctsys.fvmsys.boundary_factors[icc, ibreg] = 0.0
            ctsys.fvmsys.boundary_values[icc, ibreg] = 0.0
        end
    end

    for iicc in data.trapCarrierList
        icc = iicc.trapCarrier # species number chosen by user

        for ibreg in 1:grid[NumBFaceRegions]
            ctsys.fvmsys.boundary_factors[icc, ibreg] = 0.0
            ctsys.fvmsys.boundary_values[icc, ibreg] = 0.0
        end
    end

    # this flag is needed, when the user e.g. defines customized contactVoltageFunctions
    data.generationComplete = true

    # save changes on fvmsys of VoronoiFVM likewise in ctsys.data
    ctsys.data = ctsys.fvmsys.physics.data

    return sol
end


"""
$(TYPEDSIGNATURES)

Base implementation of equilibrium_solve: vacancyEnergyCalculation = false

"""
function _equilibrium_solve!(
        ::Val{false}, ctsys::System; inival, control, nonlinear_steps,
        verbose, maxiter, energyDigits, ionDensityTol, verboseEnergy, poissonOnly = false
    )

    ctsys.fvmsys.physics.data.calculationType = InEquilibrium
    grid = ctsys.fvmsys.grid

    data = ctsys.fvmsys.physics.data
    params = ctsys.fvmsys.physics.data.params
    paramsnodal = ctsys.fvmsys.physics.data.paramsnodal
    bnode = grid[BFaceNodes]
    ipsi = data.index_psi
    (; k_B, q) = data.constants

    # We set zero voltage for each charge carrier at all outer boundaries for equilibrium calculations.
    for ibreg in grid[BFaceRegions]
        set_contact!(ctsys, ibreg, Δu = 0.0)
    end

    sol = inival

    # we slightly turn a linear Poisson problem to a nonlinear one with these variables.
    I = collect(nonlinear_steps:-1:0.0)
    LAMBDA = 10 .^ (-I)
    if ctsys.fvmsys.physics.data.boundaryType[1] != SchottkyBarrierLowering
        prepend!(LAMBDA, 0.0)
    end

    for i in eachindex(LAMBDA)

        if control.verbose == "n"
            println("λ1 = $(LAMBDA[i])")
        end
        ctsys.fvmsys.physics.data.λ1 = LAMBDA[i]
        try
            sol = VoronoiFVM.solve(ctsys.fvmsys, inival = inival, control = control)
        catch
            error("try to adjust nonlinear_steps, currently set to $(nonlinear_steps) or adjust Newton control parameters.")
        end

        inival = sol

    end

    for ibreg in grid[BFaceRegions]
        # here we assume that in multidimensions, we receive a constant value of the electric potential at the boundary
        # check for applications, where this is not the case
        bψVal = view(sol[ipsi, :], subgrid(grid, [ibreg], boundary = true))[1]
        params.bψEQ[ibreg] = bψVal
    end

    # calculate equilibrium densities (especially needed for Schottky boundary conditions)
    for icc in data.electricCarrierList
        for ibreg in grid[BFaceRegions]
            Ncc = params.bDensityOfStates[icc, ibreg] + paramsnodal.densityOfStates[icc, bnode[ibreg]]
            Ecc = params.bBandEdgeEnergy[icc, ibreg] + paramsnodal.bandEdgeEnergy[icc, bnode[ibreg]]

            eta = params.chargeNumbers[icc] / (k_B * params.temperature / q) * ((sol[icc, bnode[ibreg]] - sol[ipsi, bnode[ibreg]]) + Ecc / q)
            params.bDensityEQ[icc, ibreg] = Ncc * data.F[icc](eta)
        end
    end

    # set now calculationType to outOfEquilibrium for further calculations
    data.calculationType = OutOfEquilibrium

    ## Loop for generation
    if data.generationModel != GenerationNone

        ## this flag is needed, when the user e.g. defines customized contactVoltageFunctions. Set it to false at the beginning
        data.generationComplete = false

        ## since the constant which represents the constant quasi Fermi potential of anion vacancies is undetermined, we need
        ## to fix it in this loop, since we have no applied bias. Otherwise we get convergence errors
        for iicc in data.ionicCarrierList

            icc = iicc.ionicCarrier # species number chosen by user

            for ibreg in 1:grid[NumBFaceRegions]
                ctsys.fvmsys.boundary_factors[icc, ibreg] = 1.0e30
                ctsys.fvmsys.boundary_values[icc, ibreg] = 0.0
            end

        end
        for iicc in data.trapCarrierList

            icc = iicc.trapCarrier # species number chosen by user

            for ibreg in 1:grid[NumBFaceRegions]
                ctsys.fvmsys.boundary_factors[icc, ibreg] = 1.0e30
                ctsys.fvmsys.boundary_values[icc, ibreg] = 0.0
            end

        end

        # these values are needed for putting the generation slightly on
        I = collect(20:-1:0.0)
        LAMBDA = 10 .^ (-I)

        for istep in 1:(length(I) - 1)

            ## turn slowly generation on
            ctsys.data.λ2 = LAMBDA[istep + 1]

            if control.verbose == "n"
                println("increase generation with λ2 = $(ctsys.data.λ2)")
            end

            sol = VoronoiFVM.solve(ctsys.fvmsys, inival = inival, control = control)
            inival = sol

        end # generation loop

    end

    ## put here back the homogeneous Neumann boundary conditions.
    for iicc in data.ionicCarrierList

        icc = iicc.ionicCarrier # species number chosen by user

        for ibreg in 1:grid[NumBFaceRegions]
            ctsys.fvmsys.boundary_factors[icc, ibreg] = 0.0
            ctsys.fvmsys.boundary_values[icc, ibreg] = 0.0
        end

    end
    for iicc in data.trapCarrierList

        icc = iicc.trapCarrier # species number chosen by user

        for ibreg in 1:grid[NumBFaceRegions]
            ctsys.fvmsys.boundary_factors[icc, ibreg] = 0.0
            ctsys.fvmsys.boundary_values[icc, ibreg] = 0.0
        end

    end

    ## this flag is needed, when the user e.g. defines customized contactVoltageFunctions
    data.generationComplete = true

    # save changes on fvmsys of VoronoiFVM likewise in ctsys.data
    ctsys.data = ctsys.fvmsys.physics.data

    return sol

end


"""
$(TYPEDSIGNATURES)

Extended implementation of equilibrium_solve: vacancyEnergyCalculation = true.
Calculates the energy value for the vacancies via Broyden's method (the secant method for one ionic carrier).
We will use this method to calculate suitable values for vacancy energy levels and internally modify the corresponding parameter.

"""
function _equilibrium_solve!(
        ::Val{true}, ctsys::System; inival, control, nonlinear_steps,
        verbose, maxiter, energyDigits, ionDensityTol, verboseEnergy, poissonOnly = false
    )

    data = ctsys.fvmsys.physics.data
    params = data.params

    # base equilibrium solve, used for each energy evaluation
    base_solve() = poissonOnly ?
        _equilibrium_solve_poisson!(ctsys; control) :
        _equilibrium_solve!(
            Val(false), ctsys; inival, control, nonlinear_steps, verbose,
            maxiter, energyDigits, ionDensityTol, verboseEnergy
        )

    # if no ionic carriers defined -> return equilibrium solution
    if isempty(data.ionicCarrierList)
        return base_solve()
    end

    #####################################################################################################
    ## collect all (carrier, region) pairs, i = 1, ..., npairs ##
    # each pair has one unknown energy E[i] = bandEdgeEnergy[pair_icc[i], pair_ireg[i]].
    # Newton needs all unknowns in one vector E with one index i, this is the lookup table.
    #
    # Example: two carriers icc = 3 and icc = 4, both only in region 2,
    #   enable_ionic_carrier!(data, ionicCarrier = 3, regions = [2], averageDensity = [1.0e24])
    #   enable_ionic_carrier!(data, ionicCarrier = 4, regions = [2], averageDensity = [1.0e24])
    #
    #   pair_icc  = [3, 4]
    #   pair_ireg = [2, 2]
    #   pair_nbar = [1.0e24, 1.0e24]
    # i.e. E[1] <-> bandEdgeEnergy[3, 2] and E[2] <-> bandEdgeEnergy[4, 2]
    pair_icc = Int64[]    # carrier of pair i
    pair_ireg = Int64[]   # region of pair i
    pair_nbar = Float64[] # target mean density of pair i

    for iicc in data.ionicCarrierList
        for (ii, ireg) in enumerate(iicc.regions) # ii = position of ireg in regions of this carrier

            icc = iicc.ionicCarrier

            # target mean density: given by user, otherwise the background charge
            if isnothing(iicc.averageDensity)
                nbar = params.doping[icc, ireg]
            else
                nbar = iicc.averageDensity[ii]
            end

            # a zero target density cannot be reached, since F⁻¹(0) = -∞
            if nbar <= 0.0
                error("Mean density of ionic carrier $icc in region $ireg is zero. Set averageDensity in enable_ionic_carrier! or a doping for this carrier.")
            end

            push!(pair_icc, icc)
            push!(pair_ireg, ireg)
            push!(pair_nbar, nbar)
        end
    end
    npairs = length(pair_icc)

    iphin = data.bulkRecombination.iphin # integer index of φ_n, for initial guess
    iphip = data.bulkRecombination.iphip # integer index of φ_p, for initial guess
    T = params.temperature
    (; k_B, q) = data.constants

    dE = 10.0^(-energyDigits) * q                        # grid spacing of the energies
    roundE(E) = round(E / q, digits = energyDigits) * q  # round energy to grid
    Finv(u) = log(u / (1 - u))                           # inverse of Fermi-Dirac of order -1

    # target function for all pairs at once, one entry per pair i:
    # same zero as (n̄_i - nbar_i) / nbar_i, but nearly linear in E_i
    function Target_F(sol)
        res = zeros(npairs)
        for i in 1:npairs
            icc = pair_icc[i]; ireg = pair_ireg[i]
            Na = params.densityOfStates[icc, ireg]
            Avgncc = integrated_density(ctsys, sol = sol, icc = icc, ireg = ireg) / data.regionVolumes[ireg]
            res[i] = Finv(Avgncc / Na) - Finv(pair_nbar[i] / Na)
        end
        return res
    end

    # define save function evaluation for the function, we want to find root of.
    # sets all energies at once, solves once and returns energies, target values and solution.
    # if the solve fails: halve the step from the last working energies E_last
    function safely_eval_TargetFunction!(E, E_last)

        for attempt in 1:6

            for i in 1:npairs
                params.bandEdgeEnergy[pair_icc[i], pair_ireg[i]] = E[i]
            end

            try
                sol_try = base_solve()
                return E, Target_F(sol_try), sol_try
            catch err
                if verboseEnergy
                    println("        solve failed for Ea = $(round.(E ./ q, digits = energyDigits)) eV: ", err)
                end
                if isnothing(E_last)
                    # no working energies known yet -> shift all by one grid step
                    E = roundE.(E .- dE)
                else
                    # go halfway back to the last working energies
                    E_half = roundE.(E_last .+ 0.5 .* (E .- E_last))
                    if E_half == E || E_half == E_last
                        error("        solve fails at Ea = $(round.(E ./ q, digits = energyDigits)) eV, step cannot be reduced further.")
                    end
                    E = E_half
                end
            end
        end

        error("        Equilibrium solve failed 6 times, last Ea = $(round.(E ./ q, digits = energyDigits)) eV")
    end

    #####################################################################################################
    ## initial values for all E_i ##
    E = zeros(npairs)
    for i in 1:npairs
        icc = pair_icc[i]; ireg = pair_ireg[i]

        # psi from local charge neutrality of electrons and holes in region ireg
        Ec = params.bandEdgeEnergy[iphin, ireg]
        Ev = params.bandEdgeEnergy[iphip, ireg]
        Nc = params.densityOfStates[iphin, ireg]
        Nv = params.densityOfStates[iphip, ireg]
        C = params.doping[iphin, ireg] - params.doping[iphip, ireg]
        Nintr = sqrt(Nc * Nv * exp((Ec - Ev) / (-k_B * T)))
        psi_reg = (Ec + Ev) / (2 * q) - 0.5 * (k_B * T / q) * log(Nc / Nv) + (k_B * T / q) * asinh(C / (2 * Nintr))

        za = params.chargeNumbers[icc]
        Na = params.densityOfStates[icc, ireg]
        E[i] = roundE(k_B * T / za * Finv(pair_nbar[i] / Na) + q * psi_reg)
    end

    h = 1.0e-2 * q # finite difference step for the Jacobian, fixed 10 meV (independent of the grid)

    ## first evaluation ##
    E, y, sol = safely_eval_TargetFunction!(E, nothing)

    if verboseEnergy
        println("iter 1: Ea = $(round.(E ./ q, digits = energyDigits)) eV, y = $(round.(y, sigdigits = 5))")
    end

    # additional stopping criterion: mean densities deviate from their targets by less than ionDensityTol
    # (useful for several ionic carriers, where the rounded energies may oscillate in the last digit
    # and never satisfy E_new == E; never true for the default ionDensityTol = 0.0)
    if maximum(abs, y) < ionDensityTol
        return sol
    end

    ## Jacobian J[i, j] = ∂y_i / ∂E_j by forward differences, only once at the start ##
    ## we only do it at start as it would cost one extra PDE solve per iteration
    J = zeros(npairs, npairs)
    for j in 1:npairs
        E_pert = copy(E)
        E_pert[j] = E[j] + h # perturb only energy j
        E_pert, y_pert, _ = safely_eval_TargetFunction!(E_pert, E)
        # column j; divide by the actual step, the fallback may have reduced h
        J[:, j] = (y_pert .- y) ./ (E_pert[j] - E[j])
    end

    for k in 1:maxiter

        ## Newton update for all energies, rounded to the energy grid ##
        E_new = roundE.(E .- J \ y) # J \ y solves J x = y with an LU factorization

        # Newton step rounds to zero for all pairs -> best grid values reached
        if E_new == E
            # params may hold perturbed energies -> set back to the final ones
            for i in 1:npairs
                params.bandEdgeEnergy[pair_icc[i], pair_ireg[i]] = E[i]
            end
            return sol
        end

        ## evaluate the new energies ##
        E_new, y_new, sol = safely_eval_TargetFunction!(E_new, E)

        ## update J from the last two points instead of new finite differences (Broyden) ##
        # one carrier: J becomes the secant slope (y_new - y) / (E_new - E)
        s = E_new .- E
        J = J .+ ((y_new .- y) .- J * s) * s' ./ (s' * s)

        E = E_new
        y = y_new

        if verboseEnergy
            println("iter $(k + 1): Ea = $(round.(E ./ q, digits = energyDigits)) eV, y = $(round.(y, sigdigits = 5))")
        end

        # additional stopping criterion: mean densities deviate from their targets by less than ionDensityTol
        # (useful for several ionic carriers, where the rounded energies may oscillate in the last digit)
        if maximum(abs, y) < ionDensityTol
            return sol
        end
    end

    error("Energy calculation: max iteration exceeded")

end
###########################################################
###########################################################

"""
Calculates current for time dependent problem.
"""
function get_current_val(ctsys, U, Uold, Δt)

    ipsi = ctsys.fvmsys.physics.data.index_psi
    factory = VoronoiFVM.TestFunctionFactory(ctsys.fvmsys)

    # left outer boundary = 1; right outer boundary = 2 (caution with order)
    tf = testfunction(factory, [1], [2])

    IEdge = VoronoiFVM.integrate_∇TxFlux(ctsys.fvmsys, tf, U)
    IEdgeOld = VoronoiFVM.integrate_∇TxFlux(ctsys.fvmsys, tf, Uold)

    current = 0.0
    for ii in 1:(length(IEdge) - 1)
        current = current + IEdge[ii]
    end

    current = current + (IEdge[ipsi] - IEdgeOld[ipsi]) / Δt # last one corresponds to displacement current

    return current
end
###########################################################
###########################################################

"""
Calculates current for stationary problem.
"""
function get_current_val(ctsys, U)

    factory = VoronoiFVM.TestFunctionFactory(ctsys.fvmsys)

    # left outer boundary = 1; right outer boundary = 2 (caution with order)
    tf = testfunction(factory, [1], [2])

    IEdge = VoronoiFVM.integrate_∇TxFlux(ctsys.fvmsys, tf, U)

    current = 0.0
    # no displacement as we have steady state, this way last one is taken out as it corresponds to electric potential
    for ii in 1:(length(IEdge) - 1)
        current = current + IEdge[ii]
    end

    return current

end

"""
Method to calculate the integrated carrier densities.
"""
function integrated_density(ctsys; sol, icc, ireg)

    saveType = deepcopy(ctsys.data.modelType)
    ctsys.data.modelType = Transient

    integral = ChargeTransport.integrate(ctsys, storage!, sol)[icc, ireg] / (ctsys.data.params.chargeNumbers[icc] * ctsys.data.constants.q)

    ctsys.data.modelType = saveType

    return integral
end

###########################################################
###########################################################

"""

$(SIGNATURES)

For given bias vector and given IV vector this method calculates the open circuit voltage
for solar cells under illumination.
"""

function compute_open_circuit_voltage(bias::Array{Float64, 1}, IV::Array{Float64, 1})

    # http://juliamath.github.io/Interpolations.jl/latest/control/#Gridded-interpolation-1
    interpolated_IV = Interpolations.interpolate((bias,), IV, Gridded(Linear()))

    return find_zero(interpolated_IV, (bias[1], bias[end]))
end


"""

$(TYPEDSIGNATURES)

Compute the electro-neutral solution for the Boltzmann approximation.
It is obtained by setting the left-hand side in
the Poisson equation equal to zero and solving for ``\\psi``.
The charge carriers may obey different statistics functions.
Currently, this one is not well tested for the case of charge carriers beyond electrons and holes.
"""
function electroNeutralSolution(ctsys)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data
    (; k_B, q) = data.constants


    params = data.params

    if params.numberOfCarriers > 2
        error("this method is currently only working for electrons and holes")
    end

    iphin = data.bulkRecombination.iphin # integer index of φ_n
    iphip = data.bulkRecombination.iphip # integer index of φ_p

    psi0Vector = zeros(num_nodes(grid))
    psi0Values = zeros(num_cellregions(grid))
    cellnodes = grid[CellNodes]
    cellregions = grid[CellRegions]

    for ireg in 1:num_cellregions(grid)

        Ec = params.bandEdgeEnergy[iphin, ireg]
        Ev = params.bandEdgeEnergy[iphip, ireg]
        T = params.temperature
        Nc = params.densityOfStates[iphin, ireg]
        Nv = params.densityOfStates[iphip, ireg]
        C = params.doping[iphin, ireg] - params.doping[iphip, ireg]       # N_D - N_A
        Nintr = sqrt(Nc * Nv * exp((Ec - Ev) / (-k_B * T)))

        psi0Values[ireg] = (Ec + Ev) / (2 * q) - 0.5 * (k_B * T / q) * log(Nc / Nv) + (k_B * T / q) * asinh(C / (2 * Nintr))

    end

    for icell in 1:size(cellnodes, 2)
        for inode in 1:size(cellnodes, 1)
            psi0Vector[cellnodes[inode, icell]] = psi0Values[cellregions[icell]]
        end
    end

    return psi0Vector

end

###########################################################
###########################################################
"""

$(TYPEDSIGNATURES)

Compute the electro-neutral solution ``\\psi_0`` with a bisection approach.
For each cell region, the root of [`rhs_poisson_equilibrium`](@ref) (space charge density as a function of ``\\psi``)
is determined by bisection. The interval starts at ``[E_{\\min}/q - 10 \\, U_T, \\, E_{\\max}/q + 10 \\, U_T]``, where ``E_{\\min}``, ``E_{\\max}``
are the smallest and largest band-edge energies in the region, and is widened until it encloses a sign change.
In contrast to [`electroNeutralSolution`](@ref), which uses an analytic expression, this works for
arbitrary statistics functions `data.F` and also includes ionic and trap carriers in the regions where they are defined.

Returns a vector with one value per region. If `nodal = true`, the root is computed in each node instead
(including nodal doping, density of states and band-edge energies) and a vector with one value per node is returned.
"""
function electroNeutralSolutionBisection(ctsys; nodal::Bool = false)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data
    (; k_B, q) = data.constants
    params = data.params
    paramsnodal = data.paramsnodal

    UT = k_B * params.temperature / q
    iphin = data.bulkRecombination.iphin # integer index of φ_n
    iphip = data.bulkRecombination.iphip # integer index of φ_p

    # root of f by bisection, interval around the band edges [Emin, Emax]
    function bisection(f, Emin, Emax)
        # widen the interval until it encloses a sign change
        Δ = 10 * UT
        for _ in 1:20
            f(Emin - Δ) * f(Emax + Δ) <= 0 && break
            Δ *= 2
        end
        return find_zero(f, (Emin - Δ, Emax + Δ), Roots.Bisection())
    end

    # nodal = false: one value per region (default implementation)
    if !nodal
        psi0Values = zeros(num_cellregions(grid))

        for ireg in 1:num_cellregions(grid)
            f = ψ -> rhs_poisson_equilibrium(ctsys, ireg, ψ)
            Emin, Emax = extrema(view(params.bandEdgeEnergy, :, ireg)) ./ q

            psi0Values[ireg] = bisection(f, Emin, Emax)
        end

        # doping per region
        dopingAbs = zeros(num_cellregions(grid))
        for ireg in 1:num_cellregions(grid)
            dopingAbs[ireg] = abs(params.doping[iphin, ireg] - params.doping[iphip, ireg])
        end

        # extend electroneutral solution per region -> one value per node
        cellnodes, cellregions = grid[CellNodes], grid[CellRegions]
        psi0Vector = zeros(num_nodes(grid)) # size of \psi0
        for ireg in sortperm(dopingAbs) # ascending: the strongest doping is written last
            nodes = unique(cellnodes[:, cellregions .== ireg]) # no duplicates
            psi0Vector[nodes] .= psi0Values[ireg]
        end

        return psi0Vector
    end

    # nodal = true: one value per node
    cellnodes, cellregions = grid[CellNodes], grid[CellRegions]
    psi0Vector = zeros(num_nodes(grid))

    for ireg in 1:num_cellregions(grid)
        nodes = unique(cellnodes[:, cellregions .== ireg]) # interface nodes: the last region wins
        for inode in nodes
            f = ψ -> rhs_poisson_equilibrium(ctsys, ireg, ψ; inode = inode)
            Emin, Emax = extrema(view(params.bandEdgeEnergy, :, ireg) .+ view(paramsnodal.bandEdgeEnergy, :, inode)) ./ q

            psi0Vector[inode] = bisection(f, Emin, Emax)
        end
    end

    return psi0Vector

end

"""

$(TYPEDSIGNATURES)

Right-hand side of the Poisson equation, i.e. the space charge density, in the cell region `ireg`
as a function of the electrostatic potential `ψ` under **equilibrium conditions**, i.e. for vanishing
quasi Fermi potentials ``\\varphi_\\alpha = 0``:
```math
-q \\Big( \\sum_\\alpha z_\\alpha \\big( N_\\alpha \\, \\mathcal{F}_\\alpha(\\eta_\\alpha) - C_\\alpha \\big) - C \\Big),
\\qquad \\eta_\\alpha = \\frac{z_\\alpha}{k_B T} (E_\\alpha - q \\psi).
```
The sum runs over electrons and holes and over the ionic and trap carriers present in region `ireg`.
The statistics functions ``\\mathcal{F}_\\alpha`` are taken from `data.F`.

If a node `inode` is given, ``N_\\alpha`` and ``E_\\alpha`` include the nodal density of states and band-edge
energies, and ``C`` is the nodal doping (same as in `_poisson_reaction!`). Otherwise ``C = 0`` and only region values are used.
The root of this function in ``\\psi`` is the electro-neutral potential of the region (or node), which is
used in [`electroNeutralSolutionBisection`](@ref) and for the Dirichlet values of the equilibrium Poisson problem.
"""
function rhs_poisson_equilibrium(ctsys, ireg, ψ; inode = nothing)

    data = ctsys.fvmsys.physics.data
    (; k_B, q) = data.constants
    params = data.params
    paramsnodal = data.paramsnodal
    T = params.temperature

    # band-edge energy and density of states: region value (+ nodal value, if a node is given),
    # same as get_BEE!/get_DOS! in _poisson_reaction!
    Ecc(icc) = isnothing(inode) ? params.bandEdgeEnergy[icc, ireg] : params.bandEdgeEnergy[icc, ireg] + paramsnodal.bandEdgeEnergy[icc, inode]
    Ncc(icc) = isnothing(inode) ? params.densityOfStates[icc, ireg] : params.densityOfStates[icc, ireg] + paramsnodal.densityOfStates[icc, inode]

    # initialize rhs
    rhs = 0.0 # will be a function of ψ

    # electrons and holes
    for icc in data.electricCarrierList
        icc = data.chargeCarrierList[icc]
        eta = params.chargeNumbers[icc] / (k_B * T) * (Ecc(icc) - q * ψ)  # compute eta without quasi Fermi potentials

        rhs = rhs - params.chargeNumbers[icc] * params.doping[icc, ireg]  # subtract doping
        rhs = rhs + params.chargeNumbers[icc] * Ncc(icc) * data.F[icc](eta)  # add charge carrier
    end

    # if ionic carriers are present
    for iicc in data.ionicCarrierList # ∈ Array{IonicCarrier, 1}
        # add ionic carriers only in defined regions
        if ireg ∈ iicc.regions
            icc = iicc.ionicCarrier           # species number chosen by user
            icc = data.chargeCarrierList[icc] # find correct index within chargeCarrierList (Array{QType, 1})

            eta = params.chargeNumbers[icc] / (k_B * T) * (Ecc(icc) - q * ψ)  # compute eta without quasi Fermi potentials

            rhs = rhs - params.chargeNumbers[icc] * params.doping[icc, ireg]  # subtract doping
            rhs = rhs + params.chargeNumbers[icc] * Ncc(icc) * data.F[icc](eta)  # add charge carrier
        end
    end

    # if trap carriers are present
    for iicc in data.trapCarrierList
        # add trap carriers only in defined regions (otherwise get NaN error)
        if ireg ∈ iicc.regions
            icc = iicc.trapCarrier            # species number chosen by user
            icc = data.chargeCarrierList[icc] # find correct index within chargeCarrierList (Array{QType, 1})

            eta = params.chargeNumbers[icc] / (k_B * T) * (Ecc(icc) - q * ψ)  # compute eta without quasi Fermi potentials

            rhs = rhs - params.chargeNumbers[icc] * params.doping[icc, ireg]  # subtract doping
            rhs = rhs + params.chargeNumbers[icc] * Ncc(icc) * data.F[icc](eta)  # add charge carrier
        end
    end

    # add nodal doping
    if !isnothing(inode)
        rhs = rhs - paramsnodal.doping[inode]
    end

    # multiply everything with elementary charge
    rhs = - q * rhs

    return rhs
end

###########################################################
###########################################################

"""

$(TYPEDSIGNATURES)

Compute the charge density for each region separately.
"""
function charge_density(ctsys, sol)
    return VoronoiFVM.integrate(ctsys.fvmsys, reaction!, sol)[ctsys.data.index_psi, :]
end


"""

$(TYPEDSIGNATURES)

Compute the charge density, i.e. the right-hand side of Poisson's equation.

"""
function charge_density(psi0, phi, temperature, EVector, chargeNumbers, dopingVector, dosVector, FVector)
    # https://stackoverflow.com/questions/45667291/how-to-apply-one-argument-to-arrayfunction-1-element-wise-smartly-in-julia
    return sum(-chargeNumbers .* dopingVector) + sum(chargeNumbers .* dosVector .* (etaFunction(psi0, phi, temperature, EVector, chargeNumbers) .|> FVector))
end
