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
