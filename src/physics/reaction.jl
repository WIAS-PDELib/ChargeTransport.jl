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


##########################################################
##########################################################
"""
$(TYPEDSIGNATURES)
Master bstorage! function. This is the function which enters VoronoiFVM and hands over
for each boundary the time-dependent part of the chosen boundary model.
"""
bstorage!(f, u, bnode, data) = bstorage!(f, u, bnode, data, data.modelType)

bstorage!(f, u, bnode, data, ::Type{Stationary}) = emptyFunction()

bstorage!(f, u, bnode, data, ::Type{Transient}) = bstorage!(f, u, bnode, data, data.boundaryType[bnode.region])


bstorage!(f, u, bnode, data, ::Type{InterfaceNone}) = emptyFunction()

bstorage!(f, u, bnode, data, ::Type{InterfaceRecombination}) = emptyFunction()

# No bstorage! is used, if an ohmic and schottky contact model is chosen.
bstorage!(f, u, bnode, data, ::OuterBoundaryModelType) = emptyFunction()

##########################################################
##########################################################
"""
$(TYPEDSIGNATURES)
Master bflux! function. This is the function which enters VoronoiFVM and hands over
for each boundary the flux within the boundary.
"""
bflux!(f, u, bedge, data) = emptyFunction()


##########################################################
##########################################################

"""
$(TYPEDSIGNATURES)
Master reaction! function. This is the function which enters VoronoiFVM and hands over
reaction terms for concrete calculation type and bulk recombination model.
"""
function reaction!(f, u, node, data)
    reaction!(f, u, node, data, data.calculationType)
    data.customReaction!(f, u, node, data)
    return nothing
end
"""
$(TYPEDSIGNATURES)
Reaction in case of equilibrium, i.e. no generation and recombination is considered.
"""
function reaction!(f, u, node, data, ::Type{InEquilibrium})

    ipsi = data.index_psi
    # RHS of Poisson
    RHSPoisson!(f, u, node, data, ipsi)
    if data.barrierLoweringInfo.BarrierLoweringOn == BarrierLoweringOn
        ipsiStandard = data.barrierLoweringInfo.ipsiStandard
        RHSPoisson!(f, u, node, data, ipsiStandard)
    end

    # zero reaction term for all icc (stability purpose)
    for icc in data.electricCarrierList # Array{Int64, 1}
        icc = data.chargeCarrierList[icc] # Array{QType 1}
        f[icc] = u[icc]
    end

    for iicc in data.ionicCarrierList # ∈ Array{IonicCarrier, 1}
        # add ionic carriers only in defined regions (otherwise get NaN error)
        if node.region ∈ iicc.regions
            icc = iicc.ionicCarrier           # species number chosen by user
            icc = data.chargeCarrierList[icc] # find correct index within chargeCarrierList (Array{QType, 1})

            f[icc] = u[icc]
        end
    end
    for iicc in data.trapCarrierList
        # add trap carriers only in defined regions (otherwise get NaN error)
        if node.region ∈ iicc.regions
            icc = iicc.trapCarrier            # species number chosen by user
            icc = data.chargeCarrierList[icc] # find correct index within chargeCarrierList (Array{QType, 1})

            f[icc] = u[icc]
        end
    end

    return
end

function StimulatedRecombination(u, node, data)

    params = data.params
    paramsoptical = data.paramsoptical
    ireg = node.region
    (; k_B, q, Planck_constant) = data.constants

    # indices (∈ IN) of electron and hole quasi Fermi potentials used by user (passed through recombination)
    iphin = data.bulkRecombination.iphin
    iphip = data.bulkRecombination.iphip

    # based on user index and regularity of solution quantities or integers are used and depicted here
    iphin = data.chargeCarrierList[iphin]
    iphip = data.chargeCarrierList[iphip]
    ipsi = data.index_psi

    n = get_density!(u, node, data, iphin)
    p = get_density!(u, node, data, iphip)

    hbar = Planck_constant / (2 * pi)
    c0 = 299_792_458
    k0 = 2 * pi / paramsoptical.laserWavelength
    ω0 = k0 * c0
    kBT = k_B * params.temperature

    Ec = get_BEE!(iphin, node, data)
    Ev = get_BEE!(iphip, node, data)

    n0 = paramsoptical.refractiveIndex_0[ireg]
    nd = paramsoptical.refractiveIndex_d[ireg]
    γn = paramsoptical.refractiveIndex_γ[ireg]

    g0 = paramsoptical.gain_0[ireg]

    eValue = paramsoptical.eigenvalues[1]
    beta = sqrt(-eValue)
    eVector = paramsoptical.eigenvectors[node.index, 1]

    power = paramsoptical.power
    expTerm1 = exp((-q * u[iphin] - Ec + q * u[ipsi]) / kBT)
    expTerm2 = exp((Ev + q * u[iphip] - q * u[ipsi]) / kBT)
    expTerm3 = exp(((-q * (u[iphin] - u[iphip])) - (hbar * ω0)) / kBT) - 1
    gainDenominator = (1 + expTerm1) * (1 + expTerm2)
    gain = (g0 / gainDenominator) * expTerm3

    refractive = n0 - (nd * ((n + p) / 2))^γn
    RstimValue = ((refractive * gain) / (hbar * ω0)) * power * (((abs.(eVector)) .^ 2) / (real(beta) / k0))

    return RstimValue

end


function addRecombination!(f, u, node, data)

    params = data.params
    ireg = node.region
    (; q, k_B) = data.constants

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

    # calculate recombination kernel. If user adjusted Auger, radiative or SRH recombination,
    # they are set to 0. Hence, adding them here, has no influence since we simply add by 0.0.
    kernelRad = params.recombinationRadiative[ireg]
    kernelAuger = (params.recombinationAuger[iphin, ireg] * n + params.recombinationAuger[iphip, ireg] * p)
    kernelSRH = params.prefactor_SRH / (taup * (n + n0) + taun * (p + p0))
    kernel = kernelRad + kernelAuger + kernelSRH

    ###########################################################
    ####       right-hand side of continuity equations     ####
    ####       for φ_n and φ_p (bipolar reaction)          ####
    ###########################################################
    f[iphin] = q * params.chargeNumbers[iphin] * kernel * excessDensTerm
    f[iphip] = q * params.chargeNumbers[iphip] * kernel * excessDensTerm
    return nothing
end

function addStimulatedRecombination!(f, u, node, data, ::Type{LaserModelOff})
    return nothing
end

function addStimulatedRecombination!(f, u, node, data, ::Type{LaserModelOn})

    params = data.params
    q = data.constants.q

    # indices (∈ IN) of electron and hole quasi Fermi potentials used by user (passed through recombination)
    iphin = data.bulkRecombination.iphin
    iphip = data.bulkRecombination.iphip

    # calculate stimulatedRecombination
    stimulatedRecombination = StimulatedRecombination(u, node, data)

    f[iphin] = f[iphin] + q * params.chargeNumbers[iphin] * stimulatedRecombination
    f[iphip] = f[iphip] + q * params.chargeNumbers[iphip] * stimulatedRecombination

    return nothing
end

function addGeneration!(f, u, node, data)

    generationTerm = generation(data, node, data.generationModel)

    for icc in data.electricCarrierList
        icc = data.chargeCarrierList[icc] # based on user index and regularity of solution quantities or integers are used and depicted here
        f[icc] = f[icc] - data.constants.q * data.params.chargeNumbers[icc] * generationTerm
    end

    return
end

"""
$(TYPEDSIGNATURES)
Shared core of [`poisson_reaction!`](@ref) and [`poisson_reaction_embed!`](@ref). It builds the
right-hand side of the Poisson equation (space charge density) for the Poisson-only equilibrium
system (`poissonOnly = true`), in which the electrostatic potential is the only unknown (`ipsi = 1`).
In contrast to [`RHSPoisson!`](@ref) the densities are therefore computed directly from ``\\psi`` via

``n_\\alpha = N_\\alpha \\mathcal{F}_\\alpha \\Bigl( \\frac{z_\\alpha}{k_B T} (E_\\alpha - q \\psi) \\Bigr)``,

and the total space charge

``f[\\psi] = -q \\Bigl( \\sum_\\alpha z_\\alpha (n_\\alpha - C_\\alpha) - C_\\mathrm{nodal} \\Bigr)``.
"""
function _poisson_reaction!(f, u, node, data, scale)

    ipsi = 1
    ipsiStandard = 2

    (; k_B, q) = data.constants
    params = data.params
    T = params.temperature

    for icc in data.electricCarrierList
        icc = data.chargeCarrierList[icc]
        get_DOS!(icc, node, data) # density of states
        get_BEE!(icc, node, data) # band edge energies

        eta = params.chargeNumbers[icc] / (k_B * T) * (data.tempBEE1[icc] - q * u[ipsi])
        ncc = data.tempDOS1[icc] * data.F[icc](eta)

        f[ipsi] = f[ipsi] - params.chargeNumbers[icc] * params.doping[icc, node.region] # subtract doping
        f[ipsi] = f[ipsi] + params.chargeNumbers[icc] * ncc # add charge carrier
    end

    for iicc in data.ionicCarrierList # ∈ Array{IonicCarrier, 1}
        # add ionic carriers only in defined regions (otherwise get NaN error)
        if node.region ∈ iicc.regions
            icc = iicc.ionicCarrier           # species number chosen by user
            icc = data.chargeCarrierList[icc] # find correct index within chargeCarrierList (Array{QType, 1})

            get_DOS!(icc, node, data) # density of states
            get_BEE!(icc, node, data) # band edge energies

            eta = params.chargeNumbers[icc] / (k_B * T) * (data.tempBEE1[icc] - q * u[ipsi])
            ncc = data.tempDOS1[icc] * data.F[icc](eta)

            f[ipsi] = f[ipsi] - params.chargeNumbers[icc] * params.doping[icc, node.region] # subtract doping
            f[ipsi] = f[ipsi] + params.chargeNumbers[icc] * ncc # add charge carrier
        end
    end

    for iicc in data.trapCarrierList
        # add trap carriers only in defined regions (otherwise get NaN error)
        if node.region ∈ iicc.regions

            icc = iicc.trapCarrier           # species number chosen by user
            icc = data.chargeCarrierList[icc] # find correct index within chargeCarrierList (Array{QType, 1})

            get_DOS!(icc, node, data) # density of states
            get_BEE!(icc, node, data) # band edge energies

            eta = params.chargeNumbers[icc] / (k_B * T) * (data.tempBEE1[icc] - q * u[ipsi])
            ncc = data.tempDOS1[icc] * data.F[icc](eta)

            f[ipsi] = f[ipsi] - params.chargeNumbers[icc] * params.doping[icc, node.region] # subtract doping
            f[ipsi] = f[ipsi] + params.chargeNumbers[icc] * ncc # add charge carrier
        end
    end

    f[ipsi] = f[ipsi] - data.paramsnodal.doping[node.index]
    f[ipsi] = -q * scale * f[ipsi]

    # Schottky barrier lowering: ψStandard has the same space charge as ψ
    if data.barrierLoweringInfo.BarrierLoweringOn == BarrierLoweringOn
        f[ipsiStandard] = f[ipsi]
    end

    return
end

"""
$(TYPEDSIGNATURES)
Reaction term of the Poisson-only equilibrium system (`poissonOnly = true`) for a direct solve,
i.e. with the full space charge density. See [`_poisson_reaction!`](@ref).
"""
poisson_reaction!(f, u, node, data) = _poisson_reaction!(f, u, node, data, 1.0)

"""
$(TYPEDSIGNATURES)
Logarithmic scaling for embeddings: ``10^{-k (1 - p)}`` for ``p \\in (0, 1]`` and 0 for ``p = 0``, where
``k`` = `nonlinear_steps` is the number of powers of ten which are covered (same meaning as in
[`equilibrium_solve!`](@ref)).
"""
log_embedding(p; nonlinear_steps = 5) = p == 0 ? 0.0 : 10.0^(-nonlinear_steps * (1 - p))

"""
$(TYPEDSIGNATURES)
Reaction term of the Poisson-only equilibrium system (`poissonOnly = true`) for an embedding (homotopy) solve.
The space charge density is scaled with [`log_embedding`](@ref)`(p)`, where ``p \\in [0, 1]`` is the VoronoiFVM
embedding parameter, which equals the current value of `p` in `solve(...; embed = [0.0, 1.0])` and `0.0` otherwise.
See [`_poisson_reaction!`](@ref).
"""
poisson_reaction_embed!(f, u, node, data) = _poisson_reaction!(f, u, node, data, log_embedding(VoronoiFVM.embedparam(node)))

"""
$(TYPEDSIGNATURES)
Function which builds right-hand side of Poisson equation, i.e. which builds
the space charge density.
"""
function RHSPoisson!(f, u, node, data, ipsi)

    ###########################################################
    ####         right-hand side of nonlinear Poisson      ####
    ####         equation (space charge density)           ####
    ###########################################################

    # electrons and holes entering right hand-side of Poisson in each layer
    for icc in data.electricCarrierList          # Array{Int64, 1}

        icc = data.chargeCarrierList[icc]   # Array{QType, 1}
        ncc = get_density!(u, node, data, icc)

        f[ipsi] = f[ipsi] - data.params.chargeNumbers[icc] * (data.params.doping[icc, node.region])  # subtract doping
        f[ipsi] = f[ipsi] + data.params.chargeNumbers[icc] * ncc   # add charge carrier

    end

    for iicc in data.ionicCarrierList # ∈ Array{IonicCarrier, 1}
        # add ionic carriers only in defined regions (otherwise get NaN error)
        if node.region ∈ iicc.regions

            icc = iicc.ionicCarrier           # species number chosen by user
            icc = data.chargeCarrierList[icc] # find correct index within chargeCarrierList (Array{QType, 1})
            ncc = get_density!(u, node, data, icc)

            f[ipsi] = f[ipsi] - data.params.chargeNumbers[icc] * (data.params.doping[icc, node.region])  # subtract doping
            f[ipsi] = f[ipsi] + data.params.chargeNumbers[icc] * ncc   # add charge carrier
        end
    end
    for iicc in data.trapCarrierList
        # add trap carriers only in defined regions (otherwise get NaN error)
        if node.region ∈ iicc.regions

            icc = iicc.trapCarrier           # species number chosen by user
            icc = data.chargeCarrierList[icc] # find correct index within chargeCarrierList (Array{QType, 1})

            ncc = get_density!(u, node, data, icc)

            f[ipsi] = f[ipsi] - data.params.chargeNumbers[icc] * (data.params.doping[icc, node.region])  # subtract doping
            f[ipsi] = f[ipsi] + data.params.chargeNumbers[icc] * ncc   # add charge carrier
        end
    end

    f[ipsi] = f[ipsi] - data.paramsnodal.doping[node.index]
    f[ipsi] = - data.constants.q * data.λ1 * f[ipsi]

    return

end

"""
$(TYPEDSIGNATURES)
Function which builds right-hand side of electric charge carriers.
"""
function RHSContinuityEquations!(f, u, node, data)

    # dependent on user information concerning recombination
    if data.bulkRecombination.bulk_recomb
        addRecombination!(f, u, node, data)
    end
    # dependent on user information concerning trap dynamics
    addTrapCaptureEscape!(f, u, node, data)
    # dependent on user information concerning laser model
    addStimulatedRecombination!(f, u, node, data, data.laserModel)
    # dependent on user information concerncing generation
    addGeneration!(f, u, node, data)
    return nothing

end


"""
$(TYPEDSIGNATURES)
Sets up the right-hand sides. Assuming a bipolar semiconductor
the right-hand side for the electrostatic potential becomes
  ``f[ψ]  = - q ((p - N_a) - (n - N_d) ) = - q  \\sum  n_\\alpha  (n_\\alpha - C_\\alpha) ``
for some doping ``C_\\alpha`` w.r.t. to the species ``\\alpha``.
The right-hand sides for the charge carriers read as
``f[n_\\alpha] =  - z_\\alpha  q (G -  R) ``
for all charge carriers ``n_\\alpha``.
The recombination includes radiative, Auger and Shockley-Read-Hall
recombination. For latter recombination process the stationary simplification is implemented.
The recombination is only implemented for electron and holes and assumes
that the electron index is 1 and the hole index is 2.
"""
function reaction!(f, u, node, data, ::Type{OutOfEquilibrium})

    ipsi = data.index_psi
    RHSPoisson!(f, u, node, data, ipsi)               # RHS of Poisson
    if data.barrierLoweringInfo.BarrierLoweringOn == BarrierLoweringOn # additional Poisson in case of Barrier Lowering
        ipsiStandard = data.barrierLoweringInfo.ipsiStandard
        RHSPoisson!(f, u, node, data, ipsiStandard)
    end

    # First, set RHS to zero for all icc
    for icc in eachindex(data.chargeCarrierList) # Array{Int61, 1}
        icc = data.chargeCarrierList[icc]   # Array{QType, 1}
        f[icc] = 0.0
    end

    # Then, add RHS of continuity equations based on user information
    RHSContinuityEquations!(f, u, node, data) # RHS of Charge Carriers with special treatment of recombination

    return

end


"""
$(SIGNATURES)
Compute trap densities for a given trap energy.
[Currently, only done for the Boltzmann statistics and for region dependent parameters.]
"""
function trap_density(icc, ireg, params, Et, constants)

    return params.densityOfStates[icc, ireg] * exp(params.chargeNumbers[icc] * (params.bandEdgeEnergy[icc, ireg] - Et) / (constants.k_B * params.temperature))
end

# The generation rate ``G``, which occurs in the right-hand side of the
# continuity equations with a uniform generation rate.
function generation(data, node, ::Type{GenerationUniform})

    return data.λ2 * data.params.generationUniform[node.region]
end


# The generation rate ``G``, which occurs in the right-hand side of the
# continuity equations obeying the Beer-Lambert law.
# only works in 1D till now; adjust node, when multidimensions
function generation(data, node, ::Type{GenerationBeerLambert})

    params = data.params
    ireg = node.region
    node = node.coord[node.index]

    return data.λ2 .* params.generationIncidentPhotonFlux[ireg] .* params.generationAbsorption[ireg] .* exp.(- params.invertedIllumination .* params.generationAbsorption[ireg] .* (node .- params.generationPeak))

end


# The generation rate ``G``, which occurs in the right-hand side of the
# continuity equations with a user defined generation rate. `data.generationData` is either
# an array of nodal values or a function `(node, data) -> G`, which can depend on space
# (`node.coord[node.index]`), region (`node.region`) and time (`node.time`).
# For a time-dependent generation in a transient solve, set `data.generationModel = GenerationNone`
# before `equilibrium_solve!` and switch to `GenerationUserDefined` afterwards.
function generation(data, node, ::Type{GenerationUserDefined})

    return data.λ2 .* user_generation(data.generationData, node, data)

end

user_generation(G::AbstractArray, node, data) = G[node.index]
user_generation(G::Function, node, data) = G(node, data)

generation(data, node, ::Type{GenerationNone}) = 0.0

"""
$(SIGNATURES)
Beer-Lambert function for the visualization of this type of photogeneration profile.
"""

function BeerLambert(ctsys, ireg, node)

    data = ctsys.fvmsys.physics.data
    params = data.params

    return params.generationIncidentPhotonFlux[ireg] .* params.generationAbsorption[ireg] .* exp.(- params.invertedIllumination .* params.generationAbsorption[ireg] .* (node .- params.generationPeak))

end
