# Currents, densities and plots

## What is it?

The solution contains the potentials at all grid nodes: one row per carrier with ``\varphi_\alpha``, and the last one with ``\psi``.

```julia
solution[iphin, :]          # quasi Fermi potential of electrons
solution[data.index_psi, :] # electric potential
```

All other quantities are calculated from it.

## Currents

**Stationary:**

```julia
current = get_current_val(ctsys, solution)
```

**Time-dependent:** here, the previous time step is needed as well, because a changing electric field also contributes to the current (displacement current).

```julia
IV = Float64[]
for i in 2:length(sol.t)
    Δt = sol.t[i] - sol.t[i - 1]
    push!(IV, get_current_val(ctsys, sol.u[i], sol.u[i - 1], Δt))
end
```

`get_current_val` calculates the current between the boundary regions 1 and 2. For devices with more contacts, see [Ex205](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex205_MOSFET.jl).

**Contributions of single processes**, for example how much is lost by recombination, per carrier and region:

```julia
integrate(ctsys, SRHRecombination!, solution)
integrate(ctsys, RadiativeRecombination!, solution)
integrate(ctsys, Photogeneration!, solution)
```

## Densities

```julia
n = get_density(solution, ireg, ctsys, iphin) # at all nodes of region ireg

N = integrated_density(ctsys, sol = solution, icc = iphin, ireg = ireg)
average = N / data.regionVolumes[ireg]
```

## Open-circuit voltage

From the voltages and currents of an illuminated solar cell:

```julia
Voc = compute_open_circuit_voltage(collect(biasValues), IV)
```

## Plots

The plots are based on [GridVisualize.jl](https://github.com/WIAS-PDELib/GridVisualize.jl). You choose the plotting package yourself; the examples support PythonPlot and GLMakie.

```julia
using GridVisualize, PythonPlot

vis = GridVisualizer(; Plotter = PythonPlot, layout = (2, 2))
label_solution, label_density, label_energy = set_plotting_labels(data)

plot_energies!(vis[1, 1], ctsys, solution, "Energies", label_energy)
plot_densities!(vis[1, 2], ctsys, solution, "Densities", label_density)
plot_solution!(vis[2, 1], ctsys, solution, "Solution", label_solution)
plot_IV!(vis[2, 2], biasValues, IV, "I-V curve")

reveal(vis)
```

These functions are made for 1D. `set_plotting_labels` covers electrons and holes; labels for ions or traps need to be added, see [Ex104](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex104_PSC_Photogeneration.jl).

!!! note "Planned"
    - one picture for each plot
    - plots in 2D and 3D

**Examples:** [Ex101](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex101_PIN.jl) (all plots), [Ex104](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex104_PSC_Photogeneration.jl) (time-dependent current, labels for ions)
