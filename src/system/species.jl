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
