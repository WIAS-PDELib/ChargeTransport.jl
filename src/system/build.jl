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

"""
$(TYPEDSIGNATURES)

Initial value of the Poisson-only system: ``\\psi_0`` for the electrostatic potential and, with Schottky barrier
lowering, also for the auxiliary potential ``\\psi_\\mathrm{R}``. The projected gradient (`ipsiGrad`) starts at zero.
"""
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

"""
$(TYPEDSIGNATURES)

Print all region dependent parameters stored in `ctsys.data.params`.
"""
function show_params(ctsys::System)

    params = ctsys.data.params
    for name in fieldnames(typeof(params))[1:end]
        @printf("%30s = ", name)
        println(getfield(params, name))
    end

    return
end

"""
$(TYPEDSIGNATURES)

Print all optical parameters stored in `ctsys.data.paramsoptical`.
"""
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

Master function which applies the voltage ``\\Delta u`` at the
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

"""
$(TYPEDSIGNATURES)

Enable the species `ispecies` in the given `regions`. Wrapper for `VoronoiFVM.enable_species!`.
"""
enable_species!(ctsys::System, ispecies, regions) = VoronoiFVM.enable_species!(ctsys.fvmsys, ispecies, regions)
"""
$(TYPEDSIGNATURES)

Enable the boundary species `ispecies` in the given boundary `regions`. Wrapper for
`VoronoiFVM.enable_boundary_species!`.
"""
enable_boundary_species!(ctsys::System, ispecies, regions) = VoronoiFVM.enable_boundary_species!(ctsys.fvmsys, ispecies, regions)

"""
$(TYPEDSIGNATURES)

Create a solution vector for the given system. Its entries need to be initialized by the user. Wrapper for
`VoronoiFVM.unknowns`.
"""
unknowns(ctsys::System) = VoronoiFVM.unknowns(ctsys.fvmsys)

"""
$(TYPEDSIGNATURES)

Solve the charge transport system. Wrapper for `VoronoiFVM.solve`, all keyword arguments are passed on, e.g.
- `inival`: initial guess (stationary) or initial condition (transient)
- `control`: solver parameters, see [`SolverControl`](@ref)
- `times`: time interval, e.g. `(0.0, tend)`, for transient problems
"""
solve(ctsys::System; kwargs...) = VoronoiFVM.solve(ctsys.fvmsys; kwargs...)

VoronoiFVM.TestFunctionFactory(ctsys::System) = VoronoiFVM.TestFunctionFactory(ctsys.fvmsys)
"""
$(TYPEDSIGNATURES)

Calculate the contact currents of a time step of size `Δt` from `inival` to `solution` with help of the test function `tf`, see [`testfunction`](@ref).
Wrapper for `VoronoiFVM.integrate`.
"""
integrate(ctsys::System, tf, solution, inival, Δt) = VoronoiFVM.integrate(ctsys.fvmsys, tf, solution, inival, Δt)
"""
$(TYPEDSIGNATURES)

Calculate the contact currents of a stationary `solution` with help of the test function `tf`, see [`testfunction`](@ref).
Wrapper for `VoronoiFVM.integrate`.
"""
integrate(ctsys::System, tf, solution) = VoronoiFVM.integrate(ctsys.fvmsys, tf, solution)
"""
$(TYPEDSIGNATURES)

Integrate the function `F` with the signature of a reaction, e.g. [`SRHRecombination!`](@ref), for the solution `U`.
Returns the integrals per species and region. Wrapper for `VoronoiFVM.integrate`.
"""
integrate(ctsys::System, F::Function, U; kwarges...) = VoronoiFVM.integrate(ctsys.fvmsys, F, U; kwarges...)
"""
$(TYPEDSIGNATURES)

Create a test function, which is zero at the boundary regions `bc0` and one at the boundary regions `bc1`.
It is used for calculating contact currents with [`integrate`](@ref). Wrapper for `VoronoiFVM.testfunction`.
"""
testfunction(factory::VoronoiFVM.TestFunctionFactory, bc0, bc1) = VoronoiFVM.testfunction(factory::VoronoiFVM.TestFunctionFactory, bc0, bc1)


# Solver Control and Newton Control are the same
"""
$(TYPEDSIGNATURES)

Same as [`SolverControl`](@ref).
"""
function NewtonControl()

    control = VoronoiFVM.SolverControl()
    control.handle_exceptions = true # put by default handle exceptions to true

    return control
end

"""
$(TYPEDSIGNATURES)

Create the solver parameters of VoronoiFVM, see `VoronoiFVM.SolverControl` for all fields. In contrast to the default of VoronoiFVM, `handle_exceptions` is set to `true`.
"""
function SolverControl()

    control = VoronoiFVM.SolverControl()
    control.handle_exceptions = true # put by default handle exceptions to true

    return control
end
###########################################################
###########################################################

# Wrappers for GridVisualize

"""
$(TYPEDSIGNATURES)

Plot the grid with the given `Plotter`. Wrapper for `GridVisualize.gridplot`.
"""
gridplot(grid::ExtendableGrid; Plotter, kwargs...) = GridVisualize.gridplot(grid::ExtendableGrid; Plotter, kwargs...)
