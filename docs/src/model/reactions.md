# Reactions

## What is it?

The reaction term ``r_\alpha`` collects everything that creates, removes or converts carriers. For electrons and holes, it is often written as ``r_\alpha = G - R``:

- ``R`` is the net recombination rate. It includes thermal generation and vanishes in equilibrium.
- ``G`` is the photogeneration rate, so it describes only carriers created by light.

## How do I use it?

### Recombination

All three processes have the form

```math
R = k \, n p \left( 1 - \exp \left( \frac{ q ( \varphi_n - \varphi_p ) }{ k_B T } \right) \right) ,
```

and differ only in the factor ``k``:

| Process | Factor ``k`` | Parameters |
|:---|:---|:---|
| radiative | ``r_0`` | `recombinationRadiative` |
| Auger | ``C_n n + C_p p`` | `recombinationAuger` |
| Shockley-Read-Hall | ``\left( \tau_p ( n + n_\tau ) + \tau_n ( p + p_\tau ) \right)^{-1}`` | `recombinationSRHLifetime`, `recombinationSRHTrapDensity` |

Without any choice, there is no recombination. Switch on the processes you need and set their parameters in each region:

```julia
data.bulkRecombination = set_bulk_recombination(;
    iphin = iphin, iphip = iphip,
    bulk_recomb_Auger = false,
    bulk_recomb_radiative = true,
    bulk_recomb_SRH = true
)

params.recombinationRadiative[ireg] = r0
params.recombinationSRHLifetime[iphin, ireg] = τn
params.recombinationSRHLifetime[iphip, ireg] = τp
params.recombinationSRHTrapDensity[iphin, ireg] = nτ
params.recombinationSRHTrapDensity[iphip, ireg] = pτ
```

Recombination at an interface is described in [Boundary and interface conditions](boundary.md).

### Photogeneration

**Uniform:** the same rate everywhere in a region.

```julia
data.generationModel = GenerationUniform
params.generationUniform[ireg] = G0
```

**Beer-Lambert:** the light gets weaker on its way through the device. With the photon flux ``F_\text{ph}`` and the absorption coefficient ``\alpha_g``, the rate is

```math
G(x) = F_\text{ph} \, \alpha_g \exp ( - \alpha_g ( x - x_0 ) ) .
```

```julia
data.generationModel = GenerationBeerLambert
params.generationIncidentPhotonFlux[ireg] = F_ph
params.generationAbsorption[ireg] = α_g
params.generationPeak = x0
params.invertedIllumination = -1 # only if the light enters from the right
```

This model works in 1D.

**User-defined:** your own profile, with one value per grid node or as a function of position and time. Use this in 2D and 3D, for example for results of an optical simulation.

```julia
data = Data(grid, numberOfCarriers, generationData = generationData)
data.generationModel = GenerationUserDefined
```

The light does not need to be switched on by hand: [`equilibrium_solve!`](@ref) increases it step by step, see [Equilibrium, voltage and time stepping](../simulation/solving.md).

!!! note "Planned"
    - *traps:* capture and escape, see [Traps](traps.md)
    - *lasers:* stimulated recombination
    - *your own reactions* with `customReaction!`, for example between holes and ions

**Examples:** [Ex104](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex104_PSC_Photogeneration.jl) (photogeneration), [Ex110](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex110_MoS2_withIons_withTraps.jl) (traps), [Ex111](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex111_PSC_DegradationRecovery.jl) (own reactions), [Ex204](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex204_Laser_simple.jl) (laser)
