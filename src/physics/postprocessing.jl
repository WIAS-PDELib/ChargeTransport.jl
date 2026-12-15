##########################################################
# kernels for postprocessing, e.g. to calculate currents with integrate
##########################################################

"""
$(TYPEDSIGNATURES)

Kernel for the product of electron and hole density ``n_n n_p``, stored in the first component of `f`.
Can be used with [`integrate`](@ref).
"""
function DensityProduct(f, u, node, data)

    # indices (∈ IN) of electron and hole quasi Fermi potentials used by user (passed through recombination)
    iphin = data.bulkRecombination.iphin
    iphip = data.bulkRecombination.iphip

    # based on user index and regularity of solution quantities or integers are used and depicted here
    iphin = data.chargeCarrierList[iphin]
    iphip = data.chargeCarrierList[iphip]

    return f[1] = get_density!(u, node, data, iphin) * get_density!(u, node, data, iphip)

end

# Reconstructing the concentration gradients
"""
$(TYPEDSIGNATURES)

Edge kernel for the density differences of electrons and holes between both nodes of an edge,
multiplied by ``-z_\\alpha``. It is used for reconstructing concentration gradients.
"""
function ConcentrationGradient(f, u, edge, data)

    # indices (∈ IN) of electron and hole quasi Fermi potentials used by user (passed through recombination)
    iphin = data.bulkRecombination.iphin
    iphip = data.bulkRecombination.iphip

    # based on user index and regularity of solution quantities or integers are used and depicted here
    iphin = data.chargeCarrierList[iphin]
    iphip = data.chargeCarrierList[iphip]

    nnk, nnl = get_density!(u, edge, data, iphin)
    npk, npl = get_density!(u, edge, data, iphip)

    f[iphin] = - data.params.chargeNumbers[iphin] * (nnl - nnk)
    f[iphip] = - data.params.chargeNumbers[iphip] * (npl - npk)
    return

end

# The excess chemical potential flux discretization scheme without force term for postprocessing
"""
$(TYPEDSIGNATURES)

Excess chemical potential flux discretization without the contribution of the electric potential.
It is used in postprocessing for extracting the diffusive part of the flux.
"""
function ExcessChemicalPotentialDiffusive(f, u, edge, data)

    params = data.params
    paramsnodal = data.paramsnodal

    for icc in data.chargeCarrierList

        nodek = edge.node[1]   # left node
        nodel = edge.node[2]   # right node
        ireg = edge.region
        (; k_B, q) = data.constants

        j0 = (k_B * params.temperature / q) * params.mobility[icc, ireg]

        bandEdgeDiff = paramsnodal.bandEdgeEnergy[icc, nodel] - paramsnodal.bandEdgeEnergy[icc, nodek]

        etak, etal = etaFunction!(u, edge, data, icc)

        Q = params.chargeNumbers[icc] * ((- bandEdgeDiff) / (k_B * params.temperature)) + (etal - etak) - log(data.F[icc](etal)) + log(data.F[icc](etak))
        bp, bm = fbernoulli_pm(Q)

        ncck, nccl = get_density!(u, edge, data, icc)

        f[icc] = - params.chargeNumbers[icc] * q * j0 * (bm * nccl - bp * ncck)

    end

    return
end
# ##########################################################
# recombination kernels for calculating recombination currents
# ##########################################################


"""
$(TYPEDSIGNATURES)

Boundary kernel for the surface recombination current of electrons and holes at interior interfaces.
Can be used with [`integrate`](@ref) and the keyword `boundary = true`.
"""
function SRRecombination!(f, u, bnode, data)

    params = data.params

    # indices (∈ IN) of electron and hole quasi Fermi potentials specified by user (passed through recombination)
    iphin = data.bulkRecombination.iphin # integer index of φ_n
    iphip = data.bulkRecombination.iphip # integer index of φ_p

    n = get_density!(u, bnode, data, iphin)
    p = get_density!(u, bnode, data, iphip)

    (; k_B, q) = data.constants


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

"""
$(TYPEDSIGNATURES)

Kernel for the Shockley-Read-Hall recombination current of electrons and holes, e.g.
`integrate(ctsys, SRHRecombination!, solution)` returns the contributions per species and region.
"""
function SRHRecombination!(f, u, node, data)

    params = data.params
    ireg = node.region
    (; k_B, q) = data.constants


    # indices (∈ IN) of electron and hole quasi Fermi potentials used by user (passed through recombination)
    iphin = data.bulkRecombination.iphin
    iphip = data.bulkRecombination.iphip

    # based on user index and regularity of solution quantities or integers are used and depicted here
    iphin = data.chargeCarrierList[iphin]
    iphip = data.chargeCarrierList[iphip]

    n = get_density!(u, node, data, iphin)
    p = get_density!(u, node, data, iphip)

    taun = params.recombinationSRHLifetime[iphin, ireg]
    n0 = params.recombinationSRHTrapDensity[iphin, ireg]
    taup = params.recombinationSRHLifetime[iphip, ireg]
    p0 = params.recombinationSRHTrapDensity[iphip, ireg]

    exponentialTerm = exp((q * u[iphin] - q * u[iphip]) / (k_B * data.params.temperature))
    excessDensTerm = n * p * (1.0 - exponentialTerm)

    kernelSRH = params.prefactor_SRH / (taup * (n + n0) + taun * (p + p0))
    ###########################################################
    ####       right-hand side of continuity equations     ####
    ####       for φ_n and φ_p (bipolar reaction)          ####
    ###########################################################
    f[iphin] = q * params.chargeNumbers[iphin] * kernelSRH * excessDensTerm
    f[iphip] = q * params.chargeNumbers[iphip] * kernelSRH * excessDensTerm

    return

end


"""
$(TYPEDSIGNATURES)

Kernel for the radiative recombination current of electrons and holes, e.g.
`integrate(ctsys, RadiativeRecombination!, solution)` returns the contributions per species and region.
"""
function RadiativeRecombination!(f, u, node, data)

    params = data.params
    ireg = node.region
    (; k_B, q) = data.constants


    # indices (∈ IN) of electron and hole quasi Fermi potentials used by user (passed through recombination)
    iphin = data.bulkRecombination.iphin
    iphip = data.bulkRecombination.iphip

    # based on user index and regularity of solution quantities or integers are used and depicted here
    iphin = data.chargeCarrierList[iphin]
    iphip = data.chargeCarrierList[iphip]

    n = get_density!(u, node, data, iphin)
    p = get_density!(u, node, data, iphip)

    exponentialTerm = exp((q * u[iphin] - q * u[iphip]) / (k_B * data.params.temperature))
    excessDensTerm = n * p * (1.0 - exponentialTerm)

    # calculate recombination kernel. If user adjusted Auger, radiative or SRH recombination,
    # they are set to 0. Hence, adding them here, has no influence since we simply add by 0.0.
    kernelRad = params.recombinationRadiative[ireg]
    ###########################################################
    ####       right-hand side of continuity equations     ####
    ####       for φ_n and φ_p (bipolar reaction)          ####
    ###########################################################
    f[iphin] = q * params.chargeNumbers[iphin] * kernelRad * excessDensTerm
    f[iphip] = q * params.chargeNumbers[iphip] * kernelRad * excessDensTerm

    return

end

"""
$(TYPEDSIGNATURES)

Kernel for the photogeneration current of electrons and holes, e.g.
`integrate(ctsys, Photogeneration!, solution)` returns the contributions per species and region.
"""
function Photogeneration!(f, u, node, data)

    generationTerm = generation(data, node, data.generationModel)

    for icc in data.electricCarrierList
        icc = data.chargeCarrierList[icc] # based on user index and regularity of solution quantities or integers are used and depicted here
        f[icc] = data.constants.q * data.params.chargeNumbers[icc] * generationTerm
    end

    return
end
