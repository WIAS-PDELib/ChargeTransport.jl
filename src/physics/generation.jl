##########################################################
# photogeneration
##########################################################

function addGeneration!(f, u, node, data)

    generationTerm = generation(data, node, data.generationModel)

    for icc in data.electricCarrierList
        icc = data.chargeCarrierList[icc] # based on user index and regularity of solution quantities or integers are used and depicted here
        f[icc] = f[icc] - data.constants.q * data.params.chargeNumbers[icc] * generationTerm
    end

    return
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
