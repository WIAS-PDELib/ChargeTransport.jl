# Carriers and densities

## What is it?

The unknowns are always the electric potential ``\psi`` and the quasi Fermi potentials ``\varphi_\alpha``. The densities follow from them via the **state equation**

```math
n_\alpha = N_\alpha \mathcal{F}_\alpha ( \eta_\alpha ), \qquad
\eta_\alpha = z_\alpha \frac{ q ( \varphi_\alpha - \psi ) + E_\alpha }{ k_B T } .
```

The statistics function ``\mathcal{F}_\alpha`` is always positive, and so are the densities.

## How do I use it?

### Parameters

Every carrier has a charge number, an effective density of states ``N_\alpha`` and a band-edge energy ``E_\alpha``:

```julia
params.chargeNumbers[iphin] = -1
params.densityOfStates[iphin, ireg] = Nc
params.bandEdgeEnergy[iphin, ireg] = Ec
```

### Statistics function

The default is Boltzmann. You can choose another function for all carriers, or for each one:

```julia
data.F .= FermiDiracOneHalfTeSCA
data.F[iphin] = FermiDiracOneHalfTeSCA
```

| Function | Meaning |
|:---|:---|
| [`Boltzmann`](@ref) | exponential function, for low densities |
| [`Blakemore`](@ref) | ``1 / ( \exp(-\eta) + \gamma )`` with ``\gamma = 0.27`` |
| [`FermiDiracOneHalfTeSCA`](@ref), [`FermiDiracOneHalfBednarczyk`](@ref) | two approximations of the Fermi-Dirac integral of order ``1/2`` |
| [`FermiDiracZero`](@ref) | for a two-dimensional density of states |
| [`FermiDiracMinusOne`](@ref) | limits the density to ``N_\alpha``, used for [ions](ions.md) and [traps](traps.md) |
| [`GaussFermiPaasch`](@ref), [`GaussFermiSimpson13`](@ref) | Gaussian density of states, used for [traps](traps.md) |

### Doping

Usually, the doping is constant in each region:

```julia
params.doping[iphin, regionDonor] = Nd
params.doping[iphip, regionAcceptor] = Na
```

It can also depend on the position. Then you give one value per grid node, with ``\kappa`` for the steepness of the transition:

```julia
paramsnodal = ParamsNodal(grid, numberOfCarriers)

for icoord in 1:length(coord)
    x = coord[icoord] / μm
    paramsnodal.doping[icoord] = 0.5 * NDoping * (tanh((0.1 - x) * κ) - tanh((x - 0.2) * κ))
end

data.paramsnodal = paramsnodal
```

Here, positive values stand for acceptors and negative ones for donors. Band-edge energies, densities of states, mobilities and the dielectric constant can be given per node in the same way, see [Fluxes](fluxes.md). The values per node are added to the values per region, so leave the latter at zero if you only need one of them.

**Example:** [Ex102](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex102_PIN_nodal_doping.jl) (nodal doping)

More carriers than electrons and holes: [Mobile ions](ions.md), [Traps](traps.md)
