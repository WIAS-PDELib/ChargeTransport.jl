##########################################################
# time derivatives in the bulk (storage!) and on the boundary (bstorage!)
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
