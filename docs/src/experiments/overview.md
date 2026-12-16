# Overview

You know the measurement from the lab and want to see what happens inside the device? This page shows which experiments `ChargeTransport.jl` can simulate and where to find them.

| Experiment | Typical question | Where |
|:---|:---|:---|
| **J-V curve and hysteresis** | Why do forward and reverse scan differ? | [J-V curves and hysteresis](jv_hysteresis.md) |
| **Degradation and recovery** | How does the efficiency change under light? | [Degradation and recovery](degradation.md) |
| **Switching of memristors** | How do moving defects change the resistance? | [Switching of memristors](memristor_switching.md) |
| Series and shunt resistance | How much do losses outside of the device cost? | [Ex113](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex113_PSC_SeriesShuntResistance.jl) |
| Transistor output curve | How does the current depend on the drain voltage? | [Ex205](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex205_MOSFET.jl) |

## From the lab to the code

Every experiment consists of the same few building blocks. This table translates them:

| In the lab | In the model | In the code |
|:---|:---|:---|
| apply a voltage or a voltage scan | [boundary condition](../model/boundary.md), which may depend on time | `contactVoltageFunction` |
| switch on the light | photogeneration in the [reaction term](../model/reactions.md) | `generationModel` |
| slow response of the device | [mobile ions](../model/ions.md) | `enable_ionic_carrier!` |
| defects which capture carriers | [traps](../model/traps.md) | `enable_trap_carrier!` |
| choose the metal of the contact | [contact type](../model/boundary.md) | `boundaryType` |
| measure the current | total current at a contact | `get_current_val`, `integrate` |

New to the package? [Getting started: PIN diode](../pin.md) first shows the basic steps.

!!! note "Planned"
    - a small result plot for each experiment
    - voltage pulses for memristors
