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
| ``n_\alpha`` | Which carriers exist, and which statistics do they follow? | [Carriers and densities](carriers.md) |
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
