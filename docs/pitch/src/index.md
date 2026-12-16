# ChargeTransport.jl

**Look inside your semiconductor device.** `ChargeTransport.jl` simulates J-V curves, hysteresis and degradation of perovskite solar cells, memristors and other devices, including mobile ions and traps.

## Simulate your experiment

| Experiment | Question |
|:---|:---|
| [J-V curves and hysteresis](experiments/jv_hysteresis.md) | Why do forward and reverse scan differ? |
| [Degradation and recovery](experiments/degradation.md) | How does the efficiency change under light? |
| [Switching of memristors](experiments/memristor_switching.md) | How do moving defects change the resistance? |

[All experiments, and how to translate them into a simulation](experiments/overview.md)

!!! note "Planned"
    A result plot for each experiment, which links to its page.

## Where to start

| You want to ... | Go to |
|:---|:---|
| see which equations are solved | [Mathematical model: At a glance](model/overview.md) |
| run a first device | [Getting started: PIN diode](pin.md) |
| simulate a measurement | [Simulate your experiment](experiments/overview.md) |
| include mobile ions or traps | [Mobile ions](model/ions.md), [Traps](model/traps.md) |
| choose densities, fluxes, reactions or boundary conditions | [Carriers and densities](model/carriers.md), [Fluxes](model/fluxes.md), [Reactions](model/reactions.md), [Boundary and interface conditions](model/boundary.md) |
| calculate an equilibrium, an I-V curve or a voltage scan | [Equilibrium, voltage and time stepping](simulation/solving.md) |
| calculate currents or plot results | [Currents, densities and plots](simulation/results.md) |
| find a device similar to yours | [Applications](applications/overview.md) |
| look up a function | [API reference](api.md) |
| understand the code structure or change the package itself | [For developers](developers.md) |

## Features

`ChargeTransport.jl` solves the drift-diffusion equations with the Voronoi finite volume method, based on [VoronoiFVM.jl](https://github.com/WIAS-PDELib/VoronoiFVM.jl).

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

## Run an example

All examples are in the folder `examples` of the package. Each one is a module with a function `main`. From this folder, you can run:

```julia
using PythonPlot

include("Ex103_PSC_IVMeasurement.jl")
Ex103_PSC_IVMeasurement.main()
Ex103_PSC_IVMeasurement.main(Plotter = PythonPlot) # with plots
```

You can load as many examples as you like. If you want to change one, [Revise.jl](https://github.com/timholy/Revise.jl) with `includet` is helpful.

## License

`ChargeTransport.jl` is free software under the GNU Affero General Public License (AGPL). Companies can contact the authors for a commercial license.
