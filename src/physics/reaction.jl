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

    q = data.constants.q

    # carrier densities defined as function to take into account different usages (e.g. full system or poissonOnly = true)
    # Here: poissonOnly = true, from ψ with vanishing quasi Fermi potentials
    carrierDensity = icc -> _equilibrium_density!(u[ipsi], node, data, icc)
    # add Σ z_α (n_α - C_α) over electrons, holes and the ions and traps present in node.region
    f[ipsi] = _space_charge(carrierDensity, node, data, f[ipsi])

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

    # carrier densities defined as function to take into account different usages (e.g. full system or poissonOnly = true)
    # Here: full system, from the solution u
    carrierDensity = icc -> get_density!(u, node, data, icc)
    # add Σ z_α (n_α - C_α) over electrons, holes and the ions and traps present in node.region
    f[ipsi] = _space_charge(carrierDensity, node, data, f[ipsi])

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
