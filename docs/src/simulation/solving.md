# Equilibrium, voltage and time stepping

## What is it?

The equations are nonlinear and are solved with Newton's method. It needs a good initial guess, so we go from the simple to the difficult problem: first the equilibrium, then the voltage in small steps. Each solution is the initial guess for the next step.

The solver is controlled by `SolverControl` from VoronoiFVM:

```julia
control = SolverControl()
control.maxiters = 300      # maximum number of Newton steps
control.damp_initial = 0.5  # smaller first Newton steps
control.damp_growth = 1.21  # how fast the damping is reduced
```

## Equilibrium

```julia
solution = equilibrium_solve!(ctsys; control)
```

Without voltage and light, no current flows and all quasi Fermi potentials are zero. Only Poisson's equation remains.

**With light:** if a generation model is chosen, `equilibrium_solve!` then switches on the light step by step. The result is the solution under illumination at zero voltage.

**With ions:** the average ion density needs to be fixed as well, see [Mobile ions](../model/ions.md).

## Stationary: increase the voltage

```julia
data.modelType = Stationary # before calling System
```

```julia
inival = solution

for Δu in range(0, stop = 1.5 * V, length = 32)
    set_contact!(ctsys, bregionAcceptor, Δu = Δu)
    solution = solve(ctsys; inival, control)
    inival .= solution
end
```

## Time-dependent: scan protocols

Here, the voltage is a function of time. It is passed to `Data`, with one function per boundary region:

```julia
scanrate = 1.0 * V / s
tend = 1.2 * V / scanrate

scan(t) = scanrate * t

data = Data(grid, numberOfCarriers, contactVoltageFunction = [zeroVoltage, scan])
data.modelType = Transient
```

The time steps are chosen automatically. `control.Δt_max` limits their size.

```julia
sol = solve(ctsys; inival = solution, times = (0.0, tend), control)
```

`sol` contains all time steps: `sol.t` are the times, `sol.u[i]` is the solution at time `sol.t[i]`, and `sol(t)` gives the solution at any time in between.

Every other protocol works in the same way, for example a sinusoidal voltage:

```julia
scan(t) = amplitude * sin(2 * pi * frequency * t)
```

!!! tip
    Let the protocol start with zero voltage, so that it fits to the equilibrium.

!!! note "Planned"
    What to try if the solver does not converge.

**Examples:** [Ex101](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex101_PIN.jl) (bias loop), [Ex103](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex103_PSC_IVMeasurement.jl) (scan protocols), [Ex113](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex113_PSC_SeriesShuntResistance.jl) (series and shunt resistance)
