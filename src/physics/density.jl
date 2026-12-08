##########################################################
##########################################################

"""
$(TYPEDSIGNATURES)

Defining locally the effective DOS for interior nodes (analogously for boundary nodes and edges).
"""
function get_DOS!(icc::QType, node::VoronoiFVM.Node, data)

    data.tempDOS1[icc] = data.params.densityOfStates[icc, node.region] + data.paramsnodal.densityOfStates[icc, node.index]

    return

end

# Defining locally the effective DOS for boundary nodes.
function get_DOS!(icc::QType, bnode::VoronoiFVM.BNode, data)

    data.tempDOS1[icc] = data.params.bDensityOfStates[icc, bnode.region] + data.paramsnodal.densityOfStates[icc, bnode.index]

    return

end

# Defining locally the effective DOS for edges.
function get_DOS!(icc::QType, edge::VoronoiFVM.Edge, data)

    data.tempDOS1[icc] = data.params.densityOfStates[icc, edge.region] + data.paramsnodal.densityOfStates[icc, edge.node[1]]
    data.tempDOS2[icc] = data.params.densityOfStates[icc, edge.region] + data.paramsnodal.densityOfStates[icc, edge.node[2]]

    return
end

# Calculate the DOS on a given interior region.
function get_DOS(icc::QType, ireg::Int, ctsys)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data

    return data.params.densityOfStates[icc, ireg] .+ view(data.paramsnodal.densityOfStates[icc, :], subgrid(grid, [ireg])) # view nodal dependent DOS on respective grid
end

##########################################################
##########################################################

"""
$(TYPEDSIGNATURES)

Defining locally the band-edge energy for interior nodes (analogously for boundary nodes and edges).
"""
function get_BEE!(icc::QType, node::VoronoiFVM.Node, data)

    return data.tempBEE1[icc] = data.params.bandEdgeEnergy[icc, node.region] + data.paramsnodal.bandEdgeEnergy[icc, node.index]

end

# Defining locally the band-edge energy for boundary nodes.
function get_BEE!(icc::QType, bnode::VoronoiFVM.BNode, data)

    data.tempBEE1[icc] = data.params.bBandEdgeEnergy[icc, bnode.region] + data.paramsnodal.bandEdgeEnergy[icc, bnode.index]

    return

end

# Defining locally the band-edge energy for edges.
function get_BEE!(icc::QType, edge::VoronoiFVM.Edge, data)

    data.tempBEE1[icc] = data.params.bandEdgeEnergy[icc, edge.region] + data.paramsnodal.bandEdgeEnergy[icc, edge.node[1]]
    data.tempBEE2[icc] = data.params.bandEdgeEnergy[icc, edge.region] + data.paramsnodal.bandEdgeEnergy[icc, edge.node[2]]

    return

end

# Calculate the band-edge energy on a given interior region.
function get_BEE(icc::QType, ireg::Int, ctsys)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data

    return data.params.bandEdgeEnergy[icc, ireg] .+ view(data.paramsnodal.bandEdgeEnergy[icc, :], subgrid(grid, [ireg]))

end
##########################################################
##########################################################

"""
$(TYPEDSIGNATURES)

The argument of the statistics function for interior nodes.
"""
function etaFunction!(u, node::VoronoiFVM.Node, data, icc)

    get_BEE!(icc, node::VoronoiFVM.Node, data)

    E = data.tempBEE1[icc]

    return data.params.chargeNumbers[icc] / (data.constants.k_B * data.params.temperature) * ((u[icc] - u[data.index_psi]) * data.constants.q + E)

end

"""
$(TYPEDSIGNATURES)

The argument of the statistics function for boundary nodes.
"""
function etaFunction!(u, bnode::VoronoiFVM.BNode, data, icc) # bnode.index refers to index in overall mesh


    get_BEE!(icc, bnode::VoronoiFVM.BNode, data)
    E = data.tempBEE1[icc]

    return data.params.chargeNumbers[icc] / (data.constants.k_B * data.params.temperature) * ((u[icc] - u[data.index_psi]) * data.constants.q + E)
end


"""
$(TYPEDSIGNATURES)

The argument of the statistics function for edges.
"""

function etaFunction!(u, edge::VoronoiFVM.Edge, data, icc)

    get_BEE!(icc, edge::VoronoiFVM.Edge, data)

    E1 = data.tempBEE1[icc];  E2 = data.tempBEE2[icc]

    return etaFunction(u[data.index_psi, 1], u[icc, 1], data.params.temperature, E1, data.params.chargeNumbers[icc], data.constants),
        etaFunction(u[data.index_psi, 2], u[icc, 2], data.params.temperature, E2, data.params.chargeNumbers[icc], data.constants)
end

"""
$(TYPEDSIGNATURES)

The argument of the statistics function for a given solution on a given interior region.
"""
function etaFunction(sol, ireg::Int, ctsys, icc::QType)

    grid = ctsys.fvmsys.grid
    data = ctsys.fvmsys.physics.data

    Ecc = get_BEE(icc, ireg, ctsys)
    # view solution on respective grid
    solcc = view(sol[icc, :], subgrid(grid, [ireg]))
    solpsi = view(sol[data.index_psi, :], subgrid(grid, [ireg]))

    return @. data.params.chargeNumbers[icc] / (data.constants.k_B * data.params.temperature) * ((solcc - solpsi) * data.constants.q + Ecc)
end


"""
$(TYPEDSIGNATURES)

The argument of the statistics function for given ``\\varphi_\\alpha``
and ``\\psi``

``z_\\alpha / (k_B  T)   ( (\\varphi_\\alpha - \\psi) * q + E_\\alpha ).``

The parameters ``E_\\alpha`` and ``z_\\alpha`` are given as vectors.
This function may be used to compute the charge density, i.e. the
right-hand side of the Poisson equation.
"""
function etaFunction(psi, phi, temperature, E, z, constants)
    return @. z / (constants.k_B * temperature) * ((phi - psi) * constants.q + E)
end

##########################################################
##########################################################

"""

$(TYPEDSIGNATURES)

For given potentials, compute corresponding densities for interior nodes.

"""
function get_density!(u, node::VoronoiFVM.Node, data, icc)

    get_DOS!(icc, node, data)

    Ncc = data.tempDOS1[icc]
    eta = etaFunction!(u, node, data, icc) # calls etaFunction!(u,node::VoronoiFVM.Node,data,icc)

    return Ncc * data.F[icc](eta)

end

"""

$(TYPEDSIGNATURES)

For given potentials, compute corresponding densities for interior nodes.

"""
function get_density!(u, bnode::VoronoiFVM.BNode, data, icc)

    get_DOS!(icc, bnode, data)

    Ncc = data.tempDOS1[icc]
    eta = etaFunction!(u, bnode, data, icc) # calls etaFunction!(u,node::VoronoiFVM.BNode,data,icc)

    return Ncc * data.F[icc](eta)

end


"""

$(TYPEDSIGNATURES)

For given potentials, compute corresponding densities for edges.

"""
function get_density!(u, edge::VoronoiFVM.Edge, data, icc)

    get_DOS!(icc, edge, data)

    Ncc1 = data.tempDOS1[icc]
    Ncc2 = data.tempDOS2[icc]

    eta1, eta2 = etaFunction!(u, edge, data, icc) # calls etaFunction!(u, edge::VoronoiFVM.Edge, data, icc)

    return Ncc1 * data.F[icc](eta1), Ncc2 * data.F[icc](eta2)

end


"""

$(TYPEDSIGNATURES)

For given potentials, compute corresponding densities for given interior region corresponding
to a homogeneous set of parameters.

"""
function get_density(sol, ireg::Int, ctsys, icc::QType)

    data = ctsys.fvmsys.physics.data

    Ncc = get_DOS(icc, ireg, ctsys)
    eta = etaFunction(sol, ireg, ctsys, icc)

    return Ncc .* data.F[icc].(eta)

end


"""
$(TYPEDSIGNATURES)

The densities for given potentials  ``\\varphi_\\alpha``
and ``\\psi``

"""
function get_density(sol, data, icc, ireg, ; inode)

    N = data.params.densityOfStates[icc, ireg]
    E = data.params.bandEdgeEnergy[icc, ireg]
    z = data.params.chargeNumbers[icc]

    eta = etaFunction(sol[data.index_psi, inode], sol[icc, inode], data.params.temperature, E, z, data.constants)

    return N .* data.F[icc].(eta)
end
