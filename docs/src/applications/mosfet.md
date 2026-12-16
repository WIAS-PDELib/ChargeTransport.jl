# MOSFET

In a MOSFET, the voltage at the gate controls the current between source and drain.

!!! note "Planned"
    **Device:** an n-channel silicon MOSFET in 2D, with a picture

    **Model**
    - carriers: electrons and holes
    - boundary: gate contact, and ohmic contacts at source, drain and bulk
    - stationary

    **Important lines of code**
    - `GateContact` and the oxide parameters
    - first increasing the gate voltage, then the drain voltage

    **Result:** drain current for different gate voltages

    **Example:** [Ex205](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex205_MOSFET.jl)

More details: [Boundary and interface conditions](../model/boundary.md), [Equilibrium, voltage and time stepping](../simulation/solving.md)
