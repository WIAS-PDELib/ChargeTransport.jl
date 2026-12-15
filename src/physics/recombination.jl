##########################################################
# recombination and trap capture/escape in the bulk
##########################################################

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


"""
$(SIGNATURES)
Compute trap densities for a given trap energy.
[Currently, only done for the Boltzmann statistics and for region dependent parameters.]
"""
function trap_density(icc, ireg, params, Et, constants)

    return params.densityOfStates[icc, ireg] * exp(params.chargeNumbers[icc] * (params.bandEdgeEnergy[icc, ireg] - Et) / (constants.k_B * params.temperature))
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
