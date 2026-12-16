# At a glance

This page shows the mathematical model once and as a whole. Each term has its own page, which explains both the equations and how to use them in the code.

If you prefer to start with an example, go straight to [Getting started: PIN diode](../pin.md).

## The equations

The unknowns are the electric potential ``\psi`` and one quasi Fermi potential ``\varphi_\alpha`` per charge carrier ``\alpha``, for example electrons, holes and ions. They solve **Poisson's equation**

```math
- \nabla \cdot ( \varepsilon_s \nabla \psi ) = q \sum_\alpha z_\alpha ( n_\alpha - C_\alpha )
```

coupled to one **continuity equation** per carrier

```math
\underbrace{z_\alpha q \, \partial_t n_\alpha}_{\text{storage}}
+ \underbrace{\nabla \cdot \mathbf{j}_\alpha}_{\text{flux}}
= \underbrace{z_\alpha q \, r_\alpha}_{\text{reaction}} .
```

The reaction term ``r_\alpha`` contains everything that creates, removes or converts carriers, for example recombination, photogeneration or reactions between ions and holes.

The densities and fluxes depend on the unknowns via

```math
n_\alpha = N_\alpha \mathcal{F}_\alpha ( \eta_\alpha ), \qquad
\eta_\alpha = z_\alpha \frac{ q ( \varphi_\alpha - \psi ) + E_\alpha }{ k_B T }, \qquad
\mathbf{j}_\alpha = - z_\alpha^2 q \mu_\alpha n_\alpha \nabla \varphi_\alpha .
```

## Where to find each term

| Term | Question | Page |
|:---|:---|:---|
| ``n_\alpha`` | Which carriers exist, and which statistics do they follow? | [Carriers and densities](carriers.md), [Mobile ions](ions.md), [Traps](traps.md) |
| ``\mathbf{j}_\alpha`` | How do the carriers move? | [Fluxes](fluxes.md) |
| ``r_\alpha`` | How are carriers created, removed or converted? | [Reactions](reactions.md) |
| boundary | What happens at contacts and interfaces? | [Boundary and interface conditions](boundary.md) |
| ``\partial_t n_\alpha`` | Stationary or time-dependent? | [Equilibrium, voltage and time stepping](../simulation/solving.md) |

## At the boundary

![Boundary conditions for the different contact types](../assets/boundary_conditions.svg)

Which condition holds depends on the contact type, see [Boundary and interface conditions](boundary.md).

## From the equations to a simulation

Every simulation follows the same steps:

![Workflow from the grid to the results](../assets/workflow.svg)

[Getting started: PIN diode](../pin.md) goes through these steps one by one.

### Where the input is stored

| Object | Content |
|:---|:---|
| [`Data`](@ref) | all choices about the model, such as statistics functions, contact types, recombination, generation and fluxes |
| [`Params`](@ref), stored in `data.params` | the numbers per region, such as mobilities, band-edge energies and doping |
| [`ParamsNodal`](@ref), stored in `data.paramsnodal` | optional: numbers per grid node, for parameters which vary in space |

## Notation

| Symbol | Meaning | Symbol | Meaning |
|:---:|:---|:---:|:---|
| ``\psi`` | electric potential | ``\varphi_\alpha`` | quasi Fermi potential |
| ``n_\alpha`` | carrier density | ``C_\alpha`` | doping or background charge |
| ``z_\alpha`` | charge number | ``\mathbf{j}_\alpha`` | current density |
| ``N_\alpha`` | effective density of states | ``E_\alpha`` | band-edge energy |
| ``\mathcal{F}_\alpha`` | statistics function | ``\mu_\alpha`` | mobility |
| ``r_\alpha`` | reaction rate | ``\varepsilon_s`` | dielectric permittivity |
| ``q`` | elementary charge | ``k_B`` | Boltzmann constant |
| ``T`` | temperature | | |

## Further reading

1. P. Farrell, D. H. Doan, M. Kantner, J. Fuhrmann, T. Koprucki, and N. Rotundo. [Drift-Diffusion Models](https://www.taylorfrancis.com/chapters/edit/10.4324/9781315152318-25/drift-diffusion-models-patricio-farrell-nella-rotundo-duy-hai-doan-markus-kantner-j%C3%BCrgen-fuhrmann-thomas-koprucki). In: Optoelectronic Device Modeling and Simulation: Fundamentals, Materials, Nanostructures, LEDs, and Amplifiers. CRC Press Taylor & Francis Group, 2017, pp. 733–771.
2. S. Selberherr. [Analysis and Simulation of Semiconductor Devices](https://link.springer.com/book/10.1007/978-3-7091-8752-4). Springer-Verlag, 1984.
3. S. M. Sze and K. K. Ng. [Physics of Semiconductor Devices](https://onlinelibrary.wiley.com/doi/book/10.1002/0470068329). Wiley, 2006.
