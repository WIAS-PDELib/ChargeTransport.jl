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
