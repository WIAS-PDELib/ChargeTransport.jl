# Memristors

In a memristor, the resistance depends on the voltage applied before. In the MoS₂ devices considered here, this is caused by charged defects that slowly move through the material.

!!! note "Planned"
    **Device:** a MoS₂ layer between two metal contacts, with a picture

    **Model**
    - carriers: electrons, holes, mobile ions and, optionally, immobile traps
    - boundary: Schottky contacts, with or without barrier lowering
    - time-dependent voltage cycle

    **Important lines of code**
    - `enable_ionic_carrier!` for the mobile defects
    - `enable_trap_carrier!` for the traps
    - `SchottkyBarrierLowering` as contact type

    **Result:** I-V curve with hysteresis, and the effect of barrier lowering and traps

    **Examples:** [Ex107](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex107_MoS2_withIons_BarrierLowering.jl) (ions, barrier lowering), [Ex110](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex110_MoS2_withIons_withTraps.jl) (ions, traps, barrier lowering)

Experiment: [Switching of memristors](../experiments/memristor_switching.md)

More details: [Mobile ions](../model/ions.md), [Traps](../model/traps.md), [Boundary and interface conditions](../model/boundary.md)
