# Fluxes

## What is it?

The current density of a carrier is driven by the gradient of its quasi Fermi potential:

```math
\mathbf{j}_\alpha = - z_\alpha^2 q \mu_\alpha n_\alpha \nabla \varphi_\alpha .
```

With the state equation from [Carriers and densities](carriers.md), it can be rewritten in the well-known form with a drift and a diffusion part.

In the simulation, the current density is approximated between two neighbouring grid cells. The schemes are thermodynamically consistent: if ``\varphi_\alpha`` is constant, the numerical flux vanishes as well.

## How do I use it?

You do not need to choose anything: the default, the excess chemical potential scheme, works for all statistics functions. If you want to change it:

```julia
data.fluxApproximation .= ScharfetterGummel
```

| Scheme | Use |
|:---|:---|
| [`ExcessChemicalPotential`](@ref) | default |
| [`ScharfetterGummel`](@ref) | for Boltzmann statistics |
| [`DiffusionEnhanced`](@ref) | alternative for other statistics functions |
| [`GeneralizedSG`](@ref) | for Blakemore-type statistics functions |
| [`ScharfetterGummelGraded`](@ref) | for parameters which vary in space, see below |

### Graded interfaces

By default, the parameters jump at the interface between two materials. If they should change gradually instead, you need three things:

1. a thin additional region at each interface
2. a flux scheme for parameters which vary in space
3. one parameter value per grid node

```julia
regionDonor, regionJunction1, regionIntrinsic, regionJunction2, regionAcceptor = 1, 2, 3, 4, 5

data.fluxApproximation .= ScharfetterGummelGraded

paramsnodal = ParamsNodal(grid, numberOfCarriers)
paramsnodal.bandEdgeEnergy[iphin, :] = Ec_nodal
paramsnodal.densityOfStates[iphin, :] = Nc_nodal

data.paramsnodal = paramsnodal
```

`Ec_nodal` and `Nc_nodal` contain the values at all grid nodes. They are added to the values per region, so do not set `params.bandEdgeEnergy` and `params.densityOfStates` here. [Ex105](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex105_PSC_gradedFlux.jl) shows how to calculate them for a linear transition.

!!! note "Planned"
    A sketch of two neighbouring cells, and a comparison of the schemes.

**Example:** [Ex105](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex105_PSC_gradedFlux.jl) (graded interfaces)
