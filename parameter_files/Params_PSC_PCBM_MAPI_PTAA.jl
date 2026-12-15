# Parameters from Krückemeier et al., Advanced Energy Materials 11, 2003489 (2021), Table S3 of the
# Supporting Information (https://doi.org/10.1002/aenm.202003489)

# representing PCBM | MAPI | PTAA with Schottky contacts (Ag on PCBM, ITO on PTAA)

"""
Parameter set for the perovskite solar cell PCBM | MAPI | PTAA with Schottky contacts, based on Krückemeier et al.,
Advanced Energy Materials 11, 2003489 (2021), see [10.1002/aenm.202003489](https://doi.org/10.1002/aenm.202003489).

The corresponding [`Params`](@ref) are created with `Params(p)` for an instance `p` of this struct.
"""
@kwdef struct Params_PSC_PCBM_MAPI_PTAA

    #####################################################################
    ############################ parameters ############################

    # physical constants
    constants = ChargeTransport.constants
    q = ChargeTransport.constants.q
    k_B = ChargeTransport.constants.k_B

    # used unit factors
    nm = ufac"nm"
    cm = ufac"cm"
    K = ufac"K"
    m = ufac"m"
    s = ufac"s"
    V = ufac"V"

    eV = constants.q * V

    ########## charge carriers ##########

    iphin = 1 # electron quasi Fermi potential
    iphip = 2 # hole quasi Fermi potential
    numberOfCarriers = 2 # electrons and holes

    ########## device geometry ##########

    # region numbers
    regionETL = 1
    regionPero = 2
    regionHTL = 3
    regions = [regionETL, regionPero, regionHTL]
    numberOfRegions = length(regions)

    # boundary region numbers
    bregionLeft = 1
    bregionRight = 2
    bregionJ1 = 3
    bregionJ2 = 4
    numberOfBoundaryRegions = 4

    ## length domains
    h_ETL = 50.0 * nm  # PCBM
    h_Pero = 280.0 * nm # MAPI
    h_HTL = 30.0 * nm  # PTAA
    heightLayers = [h_ETL, h_ETL + h_Pero, h_ETL + h_Pero + h_HTL]
    h_total = heightLayers[end]

    ########## physical values ##########

    ## charge numbers
    zn = -1
    zp = 1

    ## temperature
    T = 300.0 * K

    ## band edge energies (from electron affinity and band gap)
    En = [-3.9, -3.83, -2.23] .* eV
    Ep = [-5.65, -5.43, -5.43] .* eV

    ## effective densities of density of states
    Nn = [2.21e18, 2.21e18, 2.21e18] ./ (cm^3)
    Np = [2.21e18, 2.21e18, 2.21e18] ./ (cm^3)

    ## mobilities
    μn = [1.0e-2, 20.0, 1.0e-3] .* (cm^2) / (V * s)
    μp = [1.0e-2, 20.0, 1.0e-3] .* (cm^2) / (V * s)

    ## relative dielectric permittivity
    ε = [3.5, 30.0, 3.5] .* 1.0

    ## radiative recombination
    r0 = [0.0, 5.0e-11, 0.0] .* cm^3 / s

    ## Auger recombination (C_n = C_p)
    rAuger = [0.0, 4.4e-29, 0.0] .* cm^6 / s

    ## SRH life times (tau_n = tau_p = tau_SRH / 2) with midgap traps
    τn = [5.0e-9, 5.0e-7, 5.0e-9] .* s
    τp = [5.0e-9, 5.0e-7, 5.0e-9] .* s
    ni = sqrt.(Nn .* Np .* exp.(- (En .- Ep) ./ (k_B * T)))
    nτ = ni
    pτ = ni

    ## generation: Beer-Lambert in MAPI with light entering from the PTAA side,
    ## photon flux such that 20 mA/cm^2 are generated
    absorption = [0.0, 4π * 0.666 / (498.0 * nm), 0.0]
    incidentPhotonFlux = [0.0, 20.0e-3 / (cm^2) / q / (1 - exp(- absorption[2] * h_Pero)), 0.0]
    generationPeak = h_ETL + h_Pero
    invertedIllumination = -1

    ## work functions of the contacts and surface velocity of both carriers at the contacts
    WFLeft = 4.05 * eV      # Ag
    WFRight = 5.329774 * eV # ITO
    contactVelocity = 1.0e5 * m / s
end


"""
$(SIGNATURES)

Create a `ChargeTransport.Params` object directly from `Params_PSC_PCBM_MAPI_PTAA`
"""
function Params(p::Params_PSC_PCBM_MAPI_PTAA)

    params = Params(
        p.numberOfRegions,
        p.numberOfBoundaryRegions,
        p.numberOfCarriers
    )

    params.temperature = p.T
    params.chargeNumbers[p.iphin] = p.zn
    params.chargeNumbers[p.iphip] = p.zp

    params.dielectricConstant = p.ε * p.constants.ε_0

    ## effective DOS, band edge energy and mobilities
    params.densityOfStates[p.iphin, :] = p.Nn
    params.densityOfStates[p.iphip, :] = p.Np

    params.bandEdgeEnergy[p.iphin, :] = p.En
    params.bandEdgeEnergy[p.iphip, :] = p.Ep

    params.mobility[p.iphin, :] = p.μn
    params.mobility[p.iphip, :] = p.μp

    for ireg in 1:p.numberOfRegions ## interior region data

        ## recombination parameters
        params.recombinationRadiative[ireg] = p.r0[ireg]
        params.recombinationAuger[p.iphin, ireg] = p.rAuger[ireg]
        params.recombinationAuger[p.iphip, ireg] = p.rAuger[ireg]
        params.recombinationSRHLifetime[p.iphin, ireg] = p.τn[ireg]
        params.recombinationSRHLifetime[p.iphip, ireg] = p.τp[ireg]
        params.recombinationSRHTrapDensity[p.iphin, ireg] = p.nτ[ireg]
        params.recombinationSRHTrapDensity[p.iphip, ireg] = p.pτ[ireg]

        ## generation parameters
        params.generationIncidentPhotonFlux[ireg] = p.incidentPhotonFlux[ireg]
        params.generationAbsorption[ireg] = p.absorption[ireg]
    end

    ##############################################################
    ## outer boundaries (Schottky contacts) and inner interfaces
    for (breg, ireg) in (
            (p.bregionLeft, p.regionETL), (p.bregionRight, p.regionHTL),
            (p.bregionJ1, p.regionETL), (p.bregionJ2, p.regionPero),
        )
        params.bDensityOfStates[p.iphin, breg] = p.Nn[ireg]
        params.bDensityOfStates[p.iphip, breg] = p.Np[ireg]
        params.bBandEdgeEnergy[p.iphin, breg] = p.En[ireg]
        params.bBandEdgeEnergy[p.iphip, breg] = p.Ep[ireg]
    end

    ## Schottky barriers (Fermi level of the metal below the conduction band edge)
    params.SchottkyBarrier[p.bregionLeft] = p.WFLeft + p.En[p.regionETL]
    params.SchottkyBarrier[p.bregionRight] = p.WFRight + p.En[p.regionHTL]
    params.bVelocity[p.iphin, p.bregionLeft] = p.contactVelocity
    params.bVelocity[p.iphip, p.bregionLeft] = p.contactVelocity
    params.bVelocity[p.iphin, p.bregionRight] = p.contactVelocity
    params.bVelocity[p.iphip, p.bregionRight] = p.contactVelocity

    ## parameters of the Beer-Lambert generation
    params.generationPeak = p.generationPeak
    params.invertedIllumination = p.invertedIllumination

    return params
end
