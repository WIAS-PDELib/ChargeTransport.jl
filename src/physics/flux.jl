##########################################################
##########################################################

"""
$(TYPEDSIGNATURES)
Master storage! function. This is the function which enters VoronoiFVM and hands over
a storage term, if we consider transient problem.
"""
storage!(f, u, node, data) = storage!(f, u, node, data, data.modelType)

storage!(f, u, node, data, ::Type{Stationary}) = emptyFunction()


storage!(f, u, node, data, ::Type{Transient}) = storage!(f, u, node, data, data.calculationType)

storage!(f, u, node, data, ::Type{InEquilibrium}) = emptyFunction()
"""
$(TYPEDSIGNATURES)
The storage term for time-dependent problems.
Currently, for the time-dependent current densities the implicit Euler scheme is used.
Hence, we have
``f[n_\\alpha] =  z_\\alpha  q ∂_t n_\\alpha``
and for the electrostatic potential
``f[ψ] = 0``.
"""
function storage!(f, u, node, data, ::Type{OutOfEquilibrium})

    params = data.params
    ipsi = data.index_psi
    q = data.constants.q

    for icc in data.electricCarrierList       # Array{Int64, 1}

        icc = data.chargeCarrierList[icc] # get correct index in chargeCarrierList
        ncc = get_density!(u, node, data, icc)
        f[icc] = q * params.chargeNumbers[icc] * ncc

    end

    for iicc in data.ionicCarrierList # ∈ Array{IonicCarrier, 1}
        # Here we do not need to check, if carrier is present in a specific region.
        # This is directly handled by VoronoiFVM.
        icc = iicc.ionicCarrier           # species number chosen by user
        icc = data.chargeCarrierList[icc] # find correct index within chargeCarrierList (Array{QType, 1})

        ncc = get_density!(u, node, data, icc)
        f[icc] = q * params.chargeNumbers[icc] * ncc
    end
    for iicc in data.trapCarrierList
        icc = iicc.trapCarrier            # species number chosen by user
        icc = data.chargeCarrierList[icc] # find correct index within chargeCarrierList (Array{QType, 1})

        ncc = get_density!(u, node, data, icc)
        f[icc] = q * params.chargeNumbers[icc] * ncc
    end

    f[ipsi] = 0.0

    return

end


function DensityProduct(f, u, node, data)

    # indices (∈ IN) of electron and hole quasi Fermi potentials used by user (passed through recombination)
    iphin = data.bulkRecombination.iphin
    iphip = data.bulkRecombination.iphip

    # based on user index and regularity of solution quantities or integers are used and depicted here
    iphin = data.chargeCarrierList[iphin]
    iphip = data.chargeCarrierList[iphip]

    return f[1] = get_density!(u, node, data, iphin) * get_density!(u, node, data, iphip)

end

##########################################################
##########################################################
"""
$(TYPEDSIGNATURES)
Master flux functions which enters VoronoiFVM. Flux discretization scheme is chosen in two steps. First, we need
to see, if we are in or out of equilibrium. If, InEquilibrium, then
no flux is passed. If outOfEquilibrium, we choose the flux approximation
which the user chose for each charge carrier. For the displacement flux we use a finite difference approach.
"""
flux!(f, u, edge, data) = flux!(f, u, edge, data, data.calculationType)


"""
$(TYPEDSIGNATURES)
Finite difference discretization of the displacement flux (left-hand side of the Poisson equation)
for the electrostatic potential stored at index `ipsi` of the solution vector,

``f[\\psi] = - \\varepsilon_\\mathrm{s} (\\psi_l - \\psi_k),``

where ``\\varepsilon_\\mathrm{s}`` is the dielectric constant of the edge, i.e. the sum of the regional value and
the mean of the nodal values at both edge nodes. This function is the shared core of
[`displacementFlux!`](@ref) and [`poisson_flux!`](@ref), which only differ in the index of the potential.
"""
function _displacementFlux!(f, u, edge, data, ipsi)

    params = data.params
    paramsnodal = data.paramsnodal

    nodel = edge.node[2]   # left node
    nodek = edge.node[1]   # right node
    ireg = edge.region

    dpsi = u[ipsi, 2] - u[ipsi, 1]

    dielConst = params.dielectricConstant[ireg] + (paramsnodal.dielectricConstant[nodel] + paramsnodal.dielectricConstant[nodek]) / 2
    f[ipsi] = - dielConst * dpsi

    return
end

"""
$(TYPEDSIGNATURES)
Displacement flux of the full system, with `ipsi` defaulting to the index of the electrostatic potential `data.index_psi`.
If Schottky barrier lowering is active, the same flux is additionally assembled for the auxiliary potential
``\\psi_\\mathrm{R}`` (index `data.barrierLoweringInfo.ipsiStandard`), which solves the Poisson equation
with standard Schottky contacts and the same space charge density.
"""
function displacementFlux!(f, u, edge, data, ipsi = data.index_psi)

    _displacementFlux!(f, u, edge, data, ipsi)

    if data.barrierLoweringInfo.BarrierLoweringOn == BarrierLoweringOn # additional Poisson in case of Barrier Lowering
        _displacementFlux!(f, u, edge, data, data.barrierLoweringInfo.ipsiStandard)
    end

    return

end

"""
$(TYPEDSIGNATURES)
Flux for the Poisson-only equilibrium system (`poissonOnly = true`), which only consists of the displacement flux.
The electrostatic potential is the first unknown (`ipsi = 1`). With Schottky barrier lowering, the auxiliary
potential ``\\psi_\\mathrm{R}`` is the second unknown (`ipsiStandard = 2`) and obtains the same flux.
"""
function poisson_flux!(f, u, edge, data)

    ipsi = 1
    ipsiStandard = 2

    _displacementFlux!(f, u, edge, data, ipsi)

    if data.barrierLoweringInfo.BarrierLoweringOn == BarrierLoweringOn
        _displacementFlux!(f, u, edge, data, ipsiStandard)
    end

    return
end


function flux!(f, u, edge, data, ::Type{InEquilibrium})
    ## discretization of the displacement flux (LHS of Poisson equation)
    displacementFlux!(f, u, edge, data)
    return
end

function flux!(f, u, edge, data, ::Type{OutOfEquilibrium})

    ## discretization of the displacement flux (LHS of Poisson equation)
    displacementFlux!(f, u, edge, data)

    for icc in data.electricCarrierList   # correct index of electric carriers of Type Int64
        chargeCarrierFlux!(f, u, edge, data, icc, data.fluxApproximation[icc])
    end

    for icc in data.ionicCarrierList
        icc = icc.ionicCarrier       # correct index number chosen by user of Type Int64
        chargeCarrierFlux!(f, u, edge, data, icc, data.fluxApproximation[icc])
    end

    return
end


# The classical Scharfetter-Gummel flux scheme. This also works for space-dependent
# band-edge energy, but not for space-dependent effective DOS.
function chargeCarrierFlux!(f, u, edge, data, icc, ::Type{ScharfetterGummel})

    params = data.params
    paramsnodal = data.paramsnodal

    icc = data.chargeCarrierList[icc]
    ipsi = data.index_psi
    nodek = edge.node[1]   # left node
    nodel = edge.node[2]   # right node
    ireg = edge.region
    (; q, k_B) = data.constants

    j0 = k_B * params.temperature / q * params.mobility[icc, ireg]

    dpsi = u[ipsi, 2] - u[ipsi, 1]
    bandEdgeDiff = paramsnodal.bandEdgeEnergy[icc, nodel] - paramsnodal.bandEdgeEnergy[icc, nodek]

    bp, bm = fbernoulli_pm(params.chargeNumbers[icc] * (dpsi * q - bandEdgeDiff) / (k_B * params.temperature))
    ncck, nccl = get_density!(u, edge, data, icc)

    f[icc] = - params.chargeNumbers[icc] * q * j0 * (bm * nccl - bp * ncck)

    return

end

# The classical Scharfetter-Gummel flux scheme for
# possible space-dependent DOS and band-edge energies. For these parameters the
# discretization scheme is modified.
function chargeCarrierFlux!(f, u, edge, data, icc, ::Type{ScharfetterGummelGraded})

    params = data.params
    paramsnodal = data.paramsnodal

    icc = data.chargeCarrierList[icc]
    ipsi = data.index_psi
    nodek = edge.node[1]   # left node
    nodel = edge.node[2]   # right node
    ireg = edge.region
    (; k_B, q) = data.constants

    mobility = params.mobility[icc, ireg] + (paramsnodal.mobility[icc, nodel] + paramsnodal.mobility[icc, nodek]) / 2
    j0 = (k_B * params.temperature / q) * mobility

    dpsi = u[ipsi, 2] - u[ipsi, 1]
    bandEdgeDiff = paramsnodal.bandEdgeEnergy[icc, nodel] - paramsnodal.bandEdgeEnergy[icc, nodek]

    if paramsnodal.densityOfStates[icc, nodel] ≈ 0.0 || paramsnodal.densityOfStates[icc, nodek] ≈ 0.0
        bp, bm = fbernoulli_pm(params.chargeNumbers[icc] * (dpsi * q - bandEdgeDiff) / (k_B * params.temperature))
    else
        bp, bm = fbernoulli_pm(params.chargeNumbers[icc] * (dpsi * q - bandEdgeDiff) / (k_B * params.temperature) - (log(paramsnodal.densityOfStates[icc, nodel]) - log(paramsnodal.densityOfStates[icc, nodek])))
    end

    ncck, nccl = get_density!(u, edge, data, icc)

    f[icc] = - params.chargeNumbers[icc] * q * j0 * (bm * nccl - bp * ncck)

    return

end

# The excess chemical potential flux discretization scheme. This also works for space-dependent band-edge energy, but
# not for space-dependent effective DOS.
function chargeCarrierFlux!(f, u, edge, data, icc, ::Type{ExcessChemicalPotential})

    params = data.params
    paramsnodal = data.paramsnodal

    icc = data.chargeCarrierList[icc]
    ipsi = data.index_psi
    nodek = edge.node[1]   # left node
    nodel = edge.node[2]   # right node
    ireg = edge.region
    (; k_B, q) = data.constants

    j0 = (k_B * params.temperature / q) * params.mobility[icc, ireg]

    dpsi = u[ipsi, 2] - u[ipsi, 1]
    bandEdgeDiff = paramsnodal.bandEdgeEnergy[icc, nodel] - paramsnodal.bandEdgeEnergy[icc, nodek]

    etak, etal = etaFunction!(u, edge, data, icc)

    Q = params.chargeNumbers[icc] * ((dpsi * q - bandEdgeDiff) / (k_B * params.temperature)) + (etal - etak) - log(data.F[icc](etal)) + log(data.F[icc](etak))
    bp, bm = fbernoulli_pm(Q)

    ncck, nccl = get_density!(u, edge, data, icc)

    f[icc] = - params.chargeNumbers[icc] * q * j0 * (bm * nccl - bp * ncck)

    return

end

# Reconstructing the concentration gradients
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

# The excess chemical potential flux scheme for
# possible space-dependent DOS and band-edge energies. For these parameters the discretization scheme is modified.
function chargeCarrierFlux!(f, u, edge, data, icc, ::Type{ExcessChemicalPotentialGraded})

    params = data.params
    paramsnodal = data.paramsnodal

    icc = data.chargeCarrierList[icc]
    ipsi = data.index_psi
    nodek = edge.node[1]   # left node
    nodel = edge.node[2]   # right node
    ireg = edge.region
    (; k_B, q) = data.constants


    mobility = params.mobility[icc, ireg] + (paramsnodal.mobility[icc, nodel] + paramsnodal.mobility[icc, nodek]) / 2
    j0 = (k_B * params.temperature / q) * mobility

    dpsi = u[ipsi, 2] - u[ipsi, 1]
    bandEdgeDiff = paramsnodal.bandEdgeEnergy[icc, nodel] - paramsnodal.bandEdgeEnergy[icc, nodek]

    etak, etal = etaFunction!(u, edge, data, icc)

    if paramsnodal.densityOfStates[icc, nodel] ≈ 0.0 || paramsnodal.densityOfStates[icc, nodek] ≈ 0.0
        Q = params.chargeNumbers[icc] * ((dpsi * q - bandEdgeDiff) / (k_B * params.temperature)) + (etal - etak) - log(data.F[icc](etal)) + log(data.F[icc](etak))
    else
        Q = params.chargeNumbers[icc] * ((dpsi * q - bandEdgeDiff) / (k_B * data.temperature)) + (etal - etak) - log(data.F[icc](etal)) + log(data.F[icc](etak) - (log(paramsnodal.densityOfStates[icc, nodel]) - log(paramsnodal.densityOfStates[icc, nodek])))
    end

    bp, bm = fbernoulli_pm(Q)
    ncck, nccl = get_density!(u, edge, data, icc)

    f[icc] = - params.chargeNumbers[icc] * q * j0 * (bm * nccl - bp * ncck)

    return

end

# The diffusion enhanced scheme by Bessemoulin-Chatard. Currently, the Pietra-Jüngel scheme
# is used for the regularization of the removable singularity. This also works for
# space-dependent band-edge energy, but not for space-dependent effective DOS.
function chargeCarrierFlux!(f, u, edge, data, icc, ::Type{DiffusionEnhanced})

    params = data.params
    paramsnodal = data.paramsnodal

    icc = data.chargeCarrierList[icc]
    ipsi = data.index_psi
    nodek = edge.node[1]   # left node
    nodel = edge.node[2]   # right node
    ireg = edge.region
    (; k_B, q) = data.constants


    dpsi = u[ipsi, 2] - u[ipsi, 1]
    bandEdgeDiff = paramsnodal.bandEdgeEnergy[icc, nodel] - paramsnodal.bandEdgeEnergy[icc, nodek]

    etak, etal = etaFunction!(u, edge, data, icc) # calls etaFunction!(u, edge::VoronoiFVM.Edge, data, icc)

    if (log(data.F[icc](etal)) - log(data.F[icc](etak))) ≈ 0.0 # regularization idea coming from Pietra-Jüngel scheme
        gk = exp(etak) / data.F[icc](etak)
        gl = exp(etal) / data.F[icc](etal)
        g = 0.5 * (gk + gl)
    else
        g = (etal - etak) / (log(data.F[icc](etal)) - log(data.F[icc](etak)))
    end

    j0 = (k_B * params.temperature / q) * params.mobility[icc, ireg] * g

    bp, bm = fbernoulli_pm(params.chargeNumbers[icc] * (dpsi * q - bandEdgeDiff) / (k_B * params.temperature * g))
    ncck, nccl = get_density!(u, edge, data, icc)

    f[icc] = - params.chargeNumbers[icc] * q * j0 * (bm * nccl - bp * ncck)

    return

end

# The diffusion enhanced scheme by Bessemoulin-Chatard for fluxes not based on a nonlinear diffusion
# but on a modified drift.
function chargeCarrierFlux!(f, u, edge, data, icc, ::Type{DiffusionEnhancedModifiedDrift})

    params = data.params
    paramsnodal = data.paramsnodal

    icc = data.chargeCarrierList[icc]
    ipsi = data.index_psi
    nodek = edge.node[1]   # left node
    nodel = edge.node[2]   # right node
    ireg = edge.region
    (; k_B, q) = data.constants


    dpsi = u[ipsi, 2] - u[ipsi, 1]
    bandEdgeDiff = paramsnodal.bandEdgeEnergy[icc, nodel] - paramsnodal.bandEdgeEnergy[icc, nodek]

    etak, etal = etaFunction!(u, edge, data, icc) # calls etaFunction!(u, edge::VoronoiFVM.Edge, data, icc)

    if (log(data.F[icc](etal)) - log(data.F[icc](etak))) ≈ 0.0 # regularization idea coming from Pietra-Jüngel scheme
        gk = exp(etak) / data.F[icc](etak)
        gl = exp(etal) / data.F[icc](etal)
        g = 0.5 * (gk + gl)
    else
        g = (etal - etak) / (log(data.F[icc](etal)) - log(data.F[icc](etak)))
    end

    j0 = (k_B * params.temperature / q) * params.mobility[icc, ireg]

    bp, bm = fbernoulli_pm(params.chargeNumbers[icc] * (dpsi * q - bandEdgeDiff) / (k_B * params.temperature * g))
    ncck, nccl = get_density!(u, edge, data, icc)

    f[icc] = - params.chargeNumbers[icc] * q * j0 * (bm * nccl - bp * ncck)

    return

end


# # The Koprucki-Gärtner scheme. This scheme is calculated by solving a fixed point equation
# # which arise when considering the generalized Scharfetter-Gummel scheme in case of Blakemore
# # statistics. Hence, it should be exclusively worked with, when considering the Blakemore
# # statistics. This also works for space-dependent band-edge energy, but not for
# # space-dependent effective DOS.
function chargeCarrierFlux!(f, u, edge, data, icc, ::Type{GeneralizedSG})

    max_iter = 300          # for Newton solver
    it = 0            # number of iterations (newton)
    damp = 0.1          # damping factor

    params = data.params
    paramsnodal = data.paramsnodal

    # DA: we get issues with allocations, when allowing non Integer icc.
    #icc          = data.chargeCarrierList[icc]
    ipsi = data.index_psi
    nodek = edge.node[1]   # left node
    nodel = edge.node[2]   # right node
    ireg = edge.region
    (; k_B, q) = data.constants

    j0 = (k_B * params.temperature / q) * params.mobility[icc, ireg]

    dpsi = u[ipsi, 2] - u[ipsi, 1]
    bandEdgeDiff = paramsnodal.bandEdgeEnergy[icc, nodel] - paramsnodal.bandEdgeEnergy[icc, nodek]
    etak, etal = etaFunction!(u, edge, data, icc)

    # use Sedan flux as starting guess
    Q = params.chargeNumbers[icc] * ((dpsi * q - bandEdgeDiff) / (k_B * params.temperature)) + (etal - etak) - log(data.F[icc](etal)) + log(data.F[icc](etak))
    bp, bm = fbernoulli_pm(Q)
    ncck, nccl = get_density!(u, edge, data, icc)

    jInitial = (bm * nccl - bp * ncck)

    implicitEq(j::Real) = (fbernoulli_pm(params.chargeNumbers[icc] * ((dpsi * q - bandEdgeDiff)) / (k_B * params.temperature) + params.γ * j)[2] * exp(etal) - fbernoulli_pm(params.chargeNumbers[icc] * ((dpsi * q - bandEdgeDiff) / (k_B * params.temperature)) - params.γ * j)[1] * exp(etak)) - j

    delta = 1.0e-18 + 1.0e-14 * abs(value(jInitial))
    oldup = 1.0
    while (it < max_iter)
        Fval = implicitEq(jInitial)
        dFval = ForwardDiff.derivative(implicitEq, jInitial)

        if isnan(value(dFval)) || value(abs(dFval)) < delta
            @show value(jInitial), value(Fval), value(dFval)
            error("singular derivative in exact SG scheme")
        end

        update = Fval / dFval
        jInitial = jInitial - damp * update

        if abs(update) < delta
            break
        end
        oldup = value(update)

        it = it + 1
        damp = min(damp * 1.2, 1.0)
    end

    f[icc] = - params.chargeNumbers[icc] * q * j0 * jInitial

    return

end
