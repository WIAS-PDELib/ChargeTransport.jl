# Switching of memristors

## What is measured?

The voltage runs through a full cycle of positive and negative values. The current then depends not only on the voltage, but also on what happened before: the device remembers its state.

![Voltage cycle for a memristor](../assets/scan_memristor.svg)

## What do we simulate?

| In the lab | In the model | In the code |
|:---|:---|:---|
| voltage cycle | time-dependent voltage at one [contact](../model/boundary.md) | `contactVoltageFunction` |
| moving defects | [mobile ions](../model/ions.md) | `enable_ionic_carrier!` |
| defects which capture electrons | [traps](../model/traps.md) | `enable_trap_carrier!` |
| metal contacts | [Schottky contacts](../model/boundary.md), with or without barrier lowering | `SchottkyContact`, `SchottkyBarrierLowering` |

!!! note "Planned"
    **How do I do it?** The important lines of [Ex107](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex107_MoS2_withIons_BarrierLowering.jl) and [Ex110](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex110_MoS2_withIons_withTraps.jl)

    **What do I get?** The I-V curve of the whole cycle, with and without barrier lowering and traps

    **Voltage pulses:** switching with short pulses instead of a cycle (new example)

**Examples:** [Ex107](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex107_MoS2_withIons_BarrierLowering.jl) (ions, barrier lowering), [Ex110](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex110_MoS2_withIons_withTraps.jl) (ions, traps)

The device itself is described in [Memristors](../applications/memristors.md).
