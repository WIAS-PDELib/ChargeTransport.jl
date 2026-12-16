# J-V curves and hysteresis

## What is measured?

The voltage at an illuminated solar cell is increased and then decreased again, while the current is measured. In perovskite solar cells, both curves often differ: this is the **J-V hysteresis**. It depends on how fast the voltage is changed, because the ions in the perovskite move much more slowly than electrons and holes.

![Voltage during a forward and a reverse scan](../assets/scan_jv.svg)

## What do we simulate?

| In the lab | In the model | In the code |
|:---|:---|:---|
| forward and reverse scan | time-dependent voltage at one [contact](../model/boundary.md) | `contactVoltageFunction` |
| illumination | [photogeneration](../model/reactions.md) | `GenerationBeerLambert` |
| slow ions | [mobile ions](../model/ions.md) in the perovskite layer | `enable_ionic_carrier!` |
| scan rate | time-dependent problem | `Transient` |

## How do I do it?

These are the important lines of [`Ex104_PSC_Photogeneration.jl`](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex104_PSC_Photogeneration.jl). If the basic steps are new to you, start with [Getting started: PIN diode](../pin.md).

**1. Describe the voltage as a function of time**

```julia
scanrate = 0.04 * V / s
tend = 1.2 * V / scanrate # time at the end of the forward scan

scanProtocol(t) = t <= tend ? scanrate * t : scanrate * (2 * tend - t)
```

**2. Pass it to the model, together with light and ions**

The first contact stays at zero voltage, the scan is applied at the second one.

```julia
data = Data(grid, numberOfCarriers, contactVoltageFunction = [zeroVoltage, scanProtocol])
data.modelType = Transient
data.generationModel = GenerationBeerLambert

enable_ionic_carrier!(data, ionicCarrier = iphia, regions = [regionIntrinsic])
```

**3. Solve: equilibrium, forward scan, reverse scan**

Each solution is the starting point for the next step.

```julia
solution = equilibrium_solve!(ctsys; control)
forward = solve(ctsys; inival = solution, times = (0.0, tend), control)
reverse = solve(ctsys; inival = forward(tend), times = (tend, 2 * tend), control)
```

## What do I get?

- the current density for both scan directions
- open-circuit voltage, fill factor and efficiency
- and, unlike in the lab: densities, potentials and ions **inside** the device at any time

!!! note "Planned"
    - a figure with both J-V curves, and the ion density during the scan
    - the same scan at different scan rates, and without mobile ions

## Try it yourself

| What if ...? | Change |
|:---|:---|
| the scan is faster | `scanrate` |
| there are no mobile ions | leave out `enable_ionic_carrier!` |
| the interfaces are worse | recombination at the [interfaces](../model/boundary.md), see [Ex106](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex106_PSC_SurfaceRecombination.jl) |
| the cell is preconditioned before the scan | voltage protocol, see [Ex112](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex112_PSC_TwoIonicCarriers.jl) and [Ex201](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex201_PSC_Textured.jl) |

**Examples:** [Ex104](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex104_PSC_Photogeneration.jl) (main example), [Ex106](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex106_PSC_SurfaceRecombination.jl) (recombination at interfaces), [Ex112](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex112_PSC_TwoIonicCarriers.jl) (two ionic carriers), [Ex201](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex201_PSC_Textured.jl) (textured cell in 2D)
