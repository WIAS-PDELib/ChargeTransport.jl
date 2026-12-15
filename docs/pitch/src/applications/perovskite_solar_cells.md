# Perovskite solar cells

A perovskite solar cell converts light into current. It combines layers of different materials with photogeneration and slowly moving ions.

!!! note "Planned"
    **Device:** a perovskite layer between two transport layers, with a picture

    **Model**
    - carriers: electrons, holes and mobile ions in the perovskite layer
    - photogeneration: Beer-Lambert
    - boundary: ohmic contacts, optionally with recombination at the interfaces
    - time-dependent voltage scan, forward and backward

    **Result:** I-V curve, with and without mobile ions

    **Variants**
    - *textured cell:* 2D unstructured grid (Ex201)
    - *degradation and recovery:* own reactions (Ex111)
    - *two ionic carriers:* anion and cation vacancies (Ex112)
    - *series and shunt resistance:* external circuit (Ex113)

    **Main example:** Ex104

More details: [Carriers and densities](../model/carriers.md), [Reactions](../model/reactions.md), [Equilibrium, voltage and time stepping](../simulation/solving.md)
