# Reactions

!!! note "Planned"
    **What is it?** The reaction term ``r_\alpha`` collects everything that creates, removes or converts carriers. For electrons and holes, it is often written as ``r_\alpha = G - R``:
    - ``R`` is the net recombination rate. It includes thermal generation and vanishes in equilibrium.
    - ``G`` is the photogeneration rate, so it describes only carriers created by light.

    **How do I use it?**
    - *recombination:* radiative, Auger, Shockley-Read-Hall
    - *photogeneration:* uniform, Beer-Lambert, user-defined
    - *traps:* capture and escape
    - *lasers:* stimulated recombination
    - *your own reactions* with `customReaction!`, for example between holes and ions

    **Examples:** Ex104 (photogeneration), Ex110 (traps), Ex111 (own reactions), Ex204 (laser)
