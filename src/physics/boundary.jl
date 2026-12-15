###########################################################
###########################################################

function emptyFunction()
end

"""
Function in case of an applied voltage equal to zero at one boundary.
"""
zeroVoltage(t) = 0.0

##########################################################
##########################################################
"""
$(TYPEDSIGNATURES)
Master breaction! function. This is the function which enters VoronoiFVM and hands over
for each boundary the chosen boundary model.
"""
breaction!(f, u, bnode, data) = breaction!(f, u, bnode, data, data.boundaryType[bnode.region])

#################################################################################################

breaction!(f, u, bnode, data, ::Type{OhmicContact}) = breaction!(f, u, bnode, data, data.calculationType)

# in case of equilibrium conditions, we choose the initial ohmic contact boundary model
breaction!(f, u, bnode, data, ::Type{InEquilibrium}) = breaction!(f, u, bnode, data, OhmicContactRobin)

breaction!(f, u, bnode, data, ::Type{OutOfEquilibrium}) = breaction!(f, u, bnode, data, data.ohmicContactModel)

"""
$(TYPEDSIGNATURES)

Creates ohmic boundary conditions via a penalty approach with penalty parameter ``\\delta``.
For example, the right-hand side for the electrostatic potential ``\\psi`` is implemented as

``f[\\psi]  = -q/\\delta   ( (p - N_a) - (n - N_d) )``,

assuming a bipolar semiconductor. In general, we have for some given charge number ``z_\\alpha``

``f[\\psi] =  -q/\\delta  \\sum_\\alpha{ z_\\alpha  (n_\\alpha - C_\\alpha) },``

where ``C_\\alpha`` corresponds to some doping w.r.t. the species ``\\alpha``.

The boundary conditions for electrons and holes are dirichlet conditions, where

`` \\varphi_{\\alpha} = U```

with ``U`` as an applied voltage.
"""
function breaction!(f, u, bnode, data, ::Type{OhmicContactRobin})

    params = data.params
    paramsnodal = data.paramsnodal

    ipsi = data.index_psi

    # carrier densities defined as function to take into account different usages (e.g. full system or poissonOnly = true)
    # Here: full system, from the solution u at the boundary node.
    carrierDensity = icc -> get_density!(u, bnode, data, icc)
    # add Σ z_α (n_α - C_α) with boundary doping, over electrons, holes and the ions and traps present in the adjacent region
    f[ipsi] = _space_charge(carrierDensity, bnode, data, f[ipsi])

    f[ipsi] = f[ipsi] - paramsnodal.doping[bnode.index]
    f[ipsi] = - data.λ1 * 1 / tiny_penalty_value * data.constants.q * f[ipsi]

    # electrons and holes boundary condition
    iphin = data.bulkRecombination.iphin # integer index of φ_n
    iphip = data.bulkRecombination.iphip # integer index of φ_p

    Δu = params.contactVoltage[bnode.region] + data.contactVoltageFunction[bnode.region](bnode.time)

    boundary_dirichlet!(f, u, bnode, species = iphin, region = bnode.region, value = Δu)
    boundary_dirichlet!(f, u, bnode, species = iphip, region = bnode.region, value = Δu)
    return

end


"""
$(TYPEDSIGNATURES)

Creates ohmic boundary conditions via Dirichlet BC for the electrostatic potential ``\\psi``

``\\psi  = \\psi_0 + U``,

where ``\\psi_0`` contains some given value and ``U`` is an applied voltage.

``f[\\psi] =  -q/\\delta  \\sum_\\alpha{ z_\\alpha  (n_\\alpha - C_\\alpha) },``

where ``C_\\alpha`` corresponds to some doping w.r.t. the species ``\\alpha``.

The boundary conditions for electrons and holes are dirichlet conditions, where

`` \\varphi_{\\alpha} = U.```
"""
function breaction!(f, u, bnode, data, ::Type{OhmicContactDirichlet})

    params = data.params

    # DA: we get here an issue with the allocation, if we pass into boundary_dirichlet! something which is not of type Int,
    # as e.g. an AbstractQuantity
    ipsi = params.numberOfCarriers + 1 # data.index_psi
    iphin = data.bulkRecombination.iphin # integer index of φ_n
    iphip = data.bulkRecombination.iphip # integer index of φ_p

    Δu = params.contactVoltage[bnode.region] + data.contactVoltageFunction[bnode.region](bnode.time)
    ψ0 = params.bψEQ[bnode.region]

    boundary_dirichlet!(f, u, bnode, species = iphin, region = bnode.region, value = Δu)
    boundary_dirichlet!(f, u, bnode, species = iphip, region = bnode.region, value = Δu)
    boundary_dirichlet!(f, u, bnode, species = ipsi, region = bnode.region, value = ψ0 + Δu)
    return

end

"""
$(TYPEDSIGNATURES)
Creates Schottky boundary conditions. For the electrostatic potential we assume

``\\psi = - \\phi_S/q + U, ``

where  ``\\phi_S`` corresponds to a given value (non-negative Schottky barrier) and ``U`` to the applied voltage.
The quantity ``\\phi_S`` needs to be specified in the main file.
For electrons and holes we assume the following

``f[n_\\alpha]  =  z_\\alpha q v_\\alpha (n_\\alpha - n_{\\alpha, 0})``,

where ``v_{\\alpha}`` can be treated as a surface recombination mechanism and is given. The parameter
``n_{\\alpha, 0}`` is the equilibrium density of the charge carrier ``\\alpha`` and can be
calculated via

``n_{\\alpha, 0}= N_\\alpha \\mathcal{F}_\\alpha \\Bigl( - z_\\alpha/ U_T (E_c - E_\\alpha) - \\phi_S) / q \\Bigr). ``
"""

function breaction!(f, u, bnode, data, ::Type{SchottkyContact})

    params = data.params
    paramsnodal = data.paramsnodal
    ipsi = data.index_psi
    iphin = data.bulkRecombination.iphin
    Ec = params.bBandEdgeEnergy[iphin, bnode.region]

    for icc in data.electricCarrierList       # Array{Int64, 1}

        icc = data.chargeCarrierList[icc] # based on user index and regularity of solution quantities or integers are used

        get_DOS!(icc, bnode, data);  get_BEE!(icc, bnode, data)
        Ni = data.tempDOS1[icc]
        Ei = data.tempBEE1[icc]
        etaFix = - params.chargeNumbers[icc] / (data.constants.k_B * params.temperature) * (((Ec - Ei) - params.SchottkyBarrier[bnode.region]))

        ncc = get_density!(u, bnode, data, icc)

        f[icc] = params.chargeNumbers[icc] * data.constants.q * params.bVelocity[icc, bnode.region] * (ncc - Ni * data.F[icc](etaFix))

    end

    # function evaluation causes allocation!!!
    Δu = params.contactVoltage[bnode.region] + data.contactVoltageFunction[bnode.region](bnode.time)

    ipsiIndex = length(data.chargeCarrierList) + 1 # This is necessary, since passing something other than an Integer in boundary_dirichlet!() causes allocations
    boundary_dirichlet!(f, u, bnode, species = ipsiIndex, region = bnode.region, value = (- (params.SchottkyBarrier[bnode.region] - Ec) / data.constants.q) + Δu)
    return

end

###########################################################################
###########################################################################
"""
$(TYPEDSIGNATURES)
A mixed Schottky-Ohmic boundary type condition, where we impose on the electric potential (Schottky)

``\\psi = - \\phi_S/q + U, ``

with  ``\\phi_S`` as given value (non-negative Schottky barrier) and ``U`` to the applied voltage.
The quantity ``\\phi_S`` needs to be specified in the main file.
For electrons and holes we assume the following (Ohmic)

`` \\varphi_{\\alpha} = U``.
"""

function breaction!(f, u, bnode, data, ::Type{MixedOhmicSchottkyContact})

    iphin = data.bulkRecombination.iphin # integer index of φ_n
    iphip = data.bulkRecombination.iphip # integer index of φ_p
    ipsiIndex = length(data.chargeCarrierList) + 1 # This is necessary, since passing something other than an Integer in boundary_dirichlet!() causes allocations

    params = data.params
    Ec = params.bBandEdgeEnergy[iphin, bnode.region]
    Δu = params.contactVoltage[bnode.region] + data.contactVoltageFunction[bnode.region](bnode.time)


    # electric potential BC
    boundary_dirichlet!(f, u, bnode, species = ipsiIndex, region = bnode.region, value = (- (params.SchottkyBarrier[bnode.region] - Ec) / data.constants.q) + Δu)

    # electrons and holes boundary condition
    boundary_dirichlet!(f, u, bnode, species = iphin, region = bnode.region, value = Δu)
    boundary_dirichlet!(f, u, bnode, species = iphip, region = bnode.region, value = Δu)
    return

end

###########################################################################
###########################################################################

"""
$(TYPEDSIGNATURES)
Creates Schottky boundary conditions with additional lowering which are modelled as

`` \\psi = - \\phi_S/q  + \\sqrt{ -\\frac{ q  \\nabla_{\\boldsymbol{\\nu}} \\psi_\\mathrm{R}}{4\\pi \\varepsilon_\\mathrm{i}}} + U``,

where `` \\psi_\\mathrm{R}`` denotes the electric potential with standard Schottky contacts and the same space charge density as `` \\psi`` and where ``\\varepsilon_\\mathrm{i}}}`` corresponds to the image force dielectric constant.

To solve for this additional boundary conditions the projected gradient ``\\nabla_{\\boldsymbol{\\nu}} \\psi_\\mathrm{R} `` is stored within a boundary species and calculated in the method generic_operator!().
"""
function breaction!(f, u, bnode, data, ::Type{SchottkyBarrierLowering})

    params = data.params
    ipsi = data.index_psi
    iphin = data.bulkRecombination.iphin
    Ec = params.bBandEdgeEnergy[iphin, bnode.region]
    ipsiStandard = data.barrierLoweringInfo.ipsiStandard
    ipsiGrad = data.barrierLoweringInfo.ipsiGrad

    q = data.constants.q

    if data.calculationType == OutOfEquilibrium
        for icc in data.electricCarrierList       # Array{Int64, 1}

            icc = data.chargeCarrierList[icc] # based on user index and regularity of solution quantities or integers are used
            ncc = get_density!(u, bnode, data, icc)

            f[icc] = params.chargeNumbers[icc] * q * params.bVelocity[icc, bnode.region] * (ncc - params.bDensityEQ[icc, bnode.region])

        end
    end

    # function evaluation causes allocation!!!
    Δu = params.contactVoltage[bnode.region] + data.contactVoltageFunction[bnode.region](bnode.time)

    if u[ipsiGrad] < 0
        PsiS = sqrt(- q / (4 * pi * params.dielectricConstantImageForce[bnode.cellregions[1]]) * u[ipsiGrad]) #bnode.cellregions[1] ∈ iicc.regions    # bnode.cellregions = [bnode.region, 0] for outer boundary.
    else
        PsiS = 0.0
    end

    f[ipsiStandard] = 1 / tiny_penalty_value * (u[ipsi] + (params.SchottkyBarrier[bnode.region] - Ec) / q - PsiS - Δu)
    f[ipsi] = 1 / tiny_penalty_value * (u[ipsiStandard] + (params.SchottkyBarrier[bnode.region] - Ec) / q - Δu)
    return

end


# This breaction! function is chosen when no interface model is chosen.
breaction!(f, u, bnode, data, ::Type{InterfaceNone}) = emptyFunction()


function breaction!(f, u, bnode, data, ::Type{InterfaceRecombination})

    params = data.params
    (; q, k_B) = data.constants

    if data.calculationType == InEquilibrium
        return
    end

    # indices (∈ IN) of electron and hole quasi Fermi potentials specified by user (passed through recombination)
    iphin = data.bulkRecombination.iphin # integer index of φ_n
    iphip = data.bulkRecombination.iphip # integer index of φ_p

    n = get_density!(u, bnode, data, iphin)
    p = get_density!(u, bnode, data, iphip)

    exponentialTerm = exp((q * u[iphin] - q * u[iphip]) / (k_B * params.temperature))
    excessDensTerm = n * p * (1.0 - exponentialTerm)

    if params.recombinationSRHvelocity[iphip, bnode.region] ≈ 0.0
        vp = 1.0e30
    else
        vp = 1.0 / params.recombinationSRHvelocity[iphip, bnode.region]
    end

    if params.recombinationSRHvelocity[iphin, bnode.region] ≈ 0.0
        vn = 1.0e30
    else
        vn = 1.0 / params.recombinationSRHvelocity[iphin, bnode.region]
    end

    kernelSRH = 1.0 / (vp * (n + params.bRecombinationSRHTrapDensity[iphin, bnode.region]) + vn * (p + params.bRecombinationSRHTrapDensity[iphip, bnode.region]))

    for icc in data.electricCarrierList
        icc = data.chargeCarrierList[icc]
        f[icc] = q * params.chargeNumbers[icc] * kernelSRH * excessDensTerm
    end

    return
end

###########################################################################
###########################################################################


"""
$(TYPEDSIGNATURES)
Creates boundary conditions for gate contacts. A Robin boundary condition is applied to the electrostatic potential
    
``\\varepsilon_\\mathrm{s} \\nabla \\psi \\cdot \\nu + \\frac{\\varepsilon_\\mathrm{ox}}{d_\\mathrm{ox}} (\\psi - U_G) = Q_{ss}``,

where ``\\varepsilon_\\mathrm{ox}`` denotes the absolute dielectric permittivity of the oxide and ``d_\\mathrm{ox}`` the thickness of the oxide.
The term ``Q_{ss}`` corresponds to the surface charge density at the gate contact.

For the quasi Fermi potentials, homogeneous Neumann boundary conditions are implemented.

Note that an additional reference voltage ``U_{ref}`` can be absorbed into the surface charge term.
This leads to an effective surface charge density

``Q_{ss}^{'} = Q_{ss} + \\frac{\\varepsilon_\\mathrm{ox}}{d_\\mathrm{ox}} U_{ref}``.

Equivalently, in terms of surface state density,

``Q_{ss}^{'} = q N_{ss}^{'} ``.
"""

function breaction!(f, u, bnode, data, ::Type{GateContact})

    params = data.params
    ipsi = data.index_psi

    # Homogeneous Neumann boundary conditions for electrons and holes by default
    # Robin boundary condition for the electrostatic potential
    f[ipsi] = (params.dielectricConstantOxideGate[bnode.region] / params.thicknessOxideGate[bnode.region]) * (u[ipsi] - params.contactVoltage[bnode.region]) - params.surfaceChargeDensityGate[bnode.region]

    return
end

#########################################################################################
# Boundary conditions for the Poisson-only equilibrium system (poissonOnly = true)
#########################################################################################

"""
$(TYPEDSIGNATURES)
Master `breaction!` function for the Poisson-only equilibrium system (`poissonOnly = true`).

In this reduced system the electrostatic potential ``\\psi`` is the only unknown (`u[1]`).
All quasi Fermi potentials are fixed to ``\\varphi_\\alpha = 0``, which is the equilibrium case.
"""
poisson_breaction!(f, u, bnode, data) = poisson_breaction!(f, u, bnode, data, data.boundaryType[bnode.region])

"""
$(TYPEDSIGNATURES)
Ohmic contact in the Poisson-only system. A Dirichlet condition

``\\psi = \\psi_0``

is imposed, where ``\\psi_0`` (`params.bψEQ`) is the equilibrium potential obtained from local
charge neutrality at the contact.
"""
function poisson_breaction!(f, u, bnode, data, ::Type{OhmicContact})
    ipsi = 1
    boundary_dirichlet!(f, u, bnode, species = ipsi, region = bnode.region, value = data.params.bψEQ[bnode.region])
    return
end

"""
$(TYPEDSIGNATURES)
Schottky contact in the Poisson-only system. A Dirichlet condition

``\\psi = - (\\phi_S - E_c) / q``

is imposed, where ``\\phi_S`` is the Schottky barrier and ``E_c`` the conduction band edge energy
at the boundary.
"""
function poisson_breaction!(f, u, bnode, data, ::Type{SchottkyContact})
    ipsi = 1
    params = data.params
    iphin = data.bulkRecombination.iphin
    Ec = params.bBandEdgeEnergy[iphin, bnode.region]

    boundary_dirichlet!(f, u, bnode, species = ipsi, region = bnode.region, value = (- (params.SchottkyBarrier[bnode.region] - Ec) / data.constants.q))
    return
end

"""
$(TYPEDSIGNATURES)
Mixed Schottky-Ohmic contact in the Poisson-only system. The condition on ``\\psi`` is identical to the
one of a [`SchottkyContact`](@ref).
"""
poisson_breaction!(f, u, bnode, data, ::Type{MixedOhmicSchottkyContact}) = poisson_breaction!(f, u, bnode, data, SchottkyContact)

"""
$(TYPEDSIGNATURES)
Schottky contact with barrier lowering in the Poisson-only system.
"""
function poisson_breaction!(f, u, bnode, data, ::Type{SchottkyBarrierLowering})

    ipsi = 1
    ipsiStandard = 2
    ipsiGrad = 3

    params = data.params
    q = data.constants.q
    iphin = data.bulkRecombination.iphin
    Ec = params.bBandEdgeEnergy[iphin, bnode.region]

    if u[ipsiGrad] < 0
        PsiS = sqrt(- q / (4 * pi * params.dielectricConstantImageForce[bnode.cellregions[1]]) * u[ipsiGrad])
    else
        PsiS = 0.0
    end

    f[ipsi] = 1 / tiny_penalty_value * (u[ipsiStandard] + (params.SchottkyBarrier[bnode.region] - Ec) / q)
    f[ipsiStandard] = 1 / tiny_penalty_value * (u[ipsi] + (params.SchottkyBarrier[bnode.region] - Ec) / q - PsiS)
    return
end

"""
$(TYPEDSIGNATURES)
Interface recombination in the Poisson-only system.
"""
poisson_breaction!(f, u, bnode, data, ::Type{InterfaceRecombination}) = nothing

"""
$(TYPEDSIGNATURES)
Gate contact in the Poisson-only system. As in [`breaction!`](@ref) a Robin condition

``\\varepsilon_\\mathrm{s} \\nabla \\psi \\cdot \\nu + \\frac{\\varepsilon_\\mathrm{ox}}{d_\\mathrm{ox}} (\\psi - U_G) = Q_{ss}``

is applied to the electrostatic potential, with oxide permittivity ``\\varepsilon_\\mathrm{ox}``, oxide thickness
``d_\\mathrm{ox}`` and surface charge density ``Q_{ss}``.
"""
function poisson_breaction!(f, u, bnode, data, ::Type{GateContact})
    ipsi = 1
    params = data.params
    f[ipsi] = (params.dielectricConstantOxideGate[bnode.region] / params.thicknessOxideGate[bnode.region]) *
        (u[ipsi] - params.contactVoltage[bnode.region]) - params.surfaceChargeDensityGate[bnode.region]
    return
end

"""
$(TYPEDSIGNATURES)
No interface model in the Poisson-only system.
"""
poisson_breaction!(f, u, bnode, data, ::Type{InterfaceNone}) = nothing
##########################################################
##########################################################

"""
$(TYPEDSIGNATURES)
Generic operator to save the projected gradient of electric potential
(for system with standard Schottky contacts). Note that this currently
only working in one dimension!
"""
function generic_operator!(f, u, fvmsys, data)

    barrierLoweringInfo = fvmsys.physics.data.barrierLoweringInfo

    return _barrierLoweringGradient!(f, u, fvmsys, barrierLoweringInfo.idx, barrierLoweringInfo.ipsiStandard, barrierLoweringInfo.ipsiGrad)

end

"""
$(TYPEDSIGNATURES)
Core of [`generic_operator!`](@ref). Sets the boundary species `ipsiGrad`, which stores the projected gradient
of the potential ``\\psi_\\mathrm{R}`` (species `ipsiStandard`) at the two end points of the one-dimensional grid,

``\\nabla_{\\boldsymbol{\\nu}} \\psi_\\mathrm{R} = \\partial_{\\nu} \\psi_\\mathrm{R}``

by one-sided finite differences. The indices `idx` of the species in the global solution vector
are passed explicitly, so that the function can also be used for the reduced system of
`poissonOnly = true`, where the species are numbered differently.
"""
function _barrierLoweringGradient!(f, u, fvmsys, idx, ipsiStandard, ipsiGrad)

    f .= 0

    coord = fvmsys.grid[Coordinates]
    n = length(coord)

    f[idx[ipsiGrad, 1]] = u[idx[ipsiGrad, 1]] - (-1) * (u[idx[ipsiStandard, 2]] - u[idx[ipsiStandard, 1]]) / (coord[2] - coord[1])
    f[idx[ipsiGrad, n]] = u[idx[ipsiGrad, n]] - (u[idx[ipsiStandard, n]] - u[idx[ipsiStandard, n - 1]]) / (coord[n] - coord[n - 1])
    return

end
