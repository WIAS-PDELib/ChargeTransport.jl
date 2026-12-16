# Degradation and recovery

## What is measured?

A solar cell is kept under light at a constant voltage. From time to time, a J-V curve is measured to see how the efficiency changes.

## What do we simulate?

| In the lab | In the model | In the code |
|:---|:---|:---|
| switch on the light | time-dependent [photogeneration](../model/reactions.md) | `GenerationUserDefined` |
| the material degrades and recovers | holes are converted into anion vacancies and back | `customReaction!` |
| J-V scans in between | scans which do not disturb the simulation | `contactVoltageFunction` |

!!! note "Planned"
    **How do I do it?** The important lines of [Ex111](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex111_PSC_DegradationRecovery.jl):
    - write the reaction between holes and vacancies as a function
    - switch on the light smoothly
    - start a J-V scan from the solution at a given time

    **What do I get?** The average densities and the efficiency during 30 minutes of light.

**Example:** [Ex111](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex111_PSC_DegradationRecovery.jl)

More details: [Reactions](../model/reactions.md), [Mobile ions](../model/ions.md)
