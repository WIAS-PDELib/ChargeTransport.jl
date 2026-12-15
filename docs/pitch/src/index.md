# ChargeTransport.jl

`ChargeTransport.jl` simulates charge transport in semiconductor devices. It solves the drift-diffusion equations with the Voronoi finite volume method, based on [VoronoiFVM.jl](https://github.com/WIAS-PDELib/VoronoiFVM.jl).

## Where to start

| You want to ... | Go to |
|:---|:---|
| see which equations are solved | [Mathematical model: At a glance](model/overview.md) |
| run a first device | [Getting started: PIN diode](pin.md) |
| choose densities, fluxes, reactions or boundary conditions | [Carriers and densities](model/carriers.md), [Fluxes](model/fluxes.md), [Reactions](model/reactions.md), [Boundary and interface conditions](model/boundary.md) |
| calculate an equilibrium, an I-V curve or a voltage scan | [Equilibrium, voltage and time stepping](simulation/solving.md) |
| calculate currents or plot results | [Currents, densities and plots](simulation/results.md) |
| see what is possible | [Applications](applications/overview.md) |
| look up a function | [API reference](api.md) |
| understand the code structure or change the package itself | [For developers](developers.md) |

## Features

- heterostructures in 1D, 2D and 3D
- stationary and transient simulations, I-V curves and scan protocols
- an arbitrary number of charge carriers: electrons, holes, ions, traps
- different statistics functions per carrier: Boltzmann, Blakemore, Fermi-Dirac
- Auger, radiative and Shockley-Read-Hall recombination
- uniform, Beer-Lambert and user-defined photogeneration
- ohmic, Schottky and gate contacts
- thermodynamically consistent numerical fluxes

## Installation

```julia
using Pkg
Pkg.add("ChargeTransport")
```
