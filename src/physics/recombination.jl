# ##########################################################
# recombination kernels for calculating recombination currents
# ##########################################################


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

function Photogeneration!(f, u, node, data)

    generationTerm = generation(data, node, data.generationModel)

    for icc in data.electricCarrierList
        icc = data.chargeCarrierList[icc] # based on user index and regularity of solution quantities or integers are used and depicted here
        f[icc] = data.constants.q * data.params.chargeNumbers[icc] * generationTerm
    end

    return
end

"""
$(TYPEDSIGNATURES)
No trap: Do nothing
"""
function addTrapCaptureEscape!(f, u, node, data, ::Type{NoTrap})
    return nothing
end
"""
$(TYPEDSIGNATURES)
Recombination with a trap with one state that can either be filled or empty

The reaction rate is give by:\\
R ∝ sₙ (1 - f) - eₙ f [if the trap and band have the same charge] \\
R ∝ sₙ f - eₙ (1 - f) [if the trap and band have opposite charges].

sₙ and eₙ are the capture and escape rate, which are related via detailed balance:\\
eₙ = sₙ Nc γ exp( zc (Ec - Et) / kT ).

The formalism works when the trap statistics are treated with FermiDiracMinusOne, GaussFermiPaasch or GaussFermiSimpson13.
"""
function addTrapCaptureEscape!(f, u, node, data, ::Type{TrapCaptureEscape})

    (; k_B, q) = data.constants

    capture = data.params.recombinationTrapCaptureRates
    T = data.params.temperature

    for icc in data.chargeCarrierList
        ncc = get_density!(u, node, data, icc)
        Nc = data.params.densityOfStates[icc]

        # Account for non-Boltzmann statistics in detailed balance to compute escape rate.
        # It is assumed that the trap is described using FermiDiracMinusOne. The correction
        # is of F(η)/exp(η) where F is the function used in the carrier state equation.
        nonBoltzmannReductionFactor = ncc / (Nc * exp(etaFunction!(u, node, data, icc)))


        Ec = data.params.bandEdgeEnergy[icc]
        zc = data.params.chargeNumbers[icc]

        for iitc in data.trapCarrierList
            # add trap carriers only in defined regions (otherwise get NaN error)
            if node.region ∈ iitc.regions
                itc = iitc.trapCarrier            # species number chosen by user
                itc = data.chargeCarrierList[itc] # find correct index within chargeCarrierList
                s = capture[itc, icc, node.region]

                if s > 0 # Only compute where there is capture
                    zt = data.params.chargeNumbers[itc]

                    ntc = get_density!(u, node, data, itc)
                    Nt = data.params.densityOfStates[itc]
                    Et = data.params.bandEdgeEnergy[itc]

                    # Allow for both acceptor and donor trap in one line
                    # e.g.  If acceptor traps (trap charge = -1) then reaction with
                    # conduction band is  r = Nt*( s*n*(1-f) - e*f ). Reaction with
                    # the valence band is r = Nt*( s*p*f - e*(1-f) ).
                    # For donor traps the (1-f) and f swaps, which is done
                    # using sign(zc*zt).
                    occupationFactor = (sign(zc * zt) + 1) / 2 + sign(-zc * zt) * ntc / Nt

                    # The reaction rate is rewritten in a more convenient form, namely (zc=zt)
                    # r = Nt s * (1-f(η)) * ( 1 - exp( zc * q/kBT * (φₜ - φₙ) ) )
                    # or (zc=-zt)
                    # r = Nt s * f(η) * ( 1 - exp( zc * q/kBT * (φₜ - φₙ) ) )
                    r = Nt * (s * ncc * occupationFactor) * (1.0 - exp(zc / (k_B * T) * q * (u[itc] - u[icc])))

                    # For the reaction expression we use the charge of the band as (e.g.) holes can enter
                    # an electron trap from the valence band, and using the trap charge would not capture this.
                    f[icc] = f[icc] + q * zc * r    #
                    f[itc] = f[itc] - q * zc * r    #
                end
            end
        end
    end

    return
end
"""
$(TYPEDSIGNATURES)
Include recombination between bands and traps
"""
function addTrapCaptureEscape!(f, u, node, data)
    return addTrapCaptureEscape!(f, u, node, data, data.bulkRecombination.bulk_recomb_trap)
end
