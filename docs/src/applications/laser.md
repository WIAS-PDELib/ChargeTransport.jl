# Laser

In a laser diode, electrons and holes recombine in the active region and amplify the light. The charge transport is therefore coupled to an optical mode.

!!! note "Planned"
    **Device:** a laser structure with five layers in 2D, with a picture

    **Model**
    - carriers: electrons and holes
    - stimulated recombination in addition to Auger, radiative and Shockley-Read-Hall recombination
    - optical mode, given by an eigenvalue and its eigenvector
    - boundary: ohmic contacts
    - stationary

    **Important lines of code**
    - `ParamsOptical` for the optical parameters
    - how the optical mode is passed to the system

    **Result:** to be decided

    **Example:** [Ex204](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex204_Laser_simple.jl)

More details: [Reactions](../model/reactions.md)
