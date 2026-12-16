# Traps

## What is it?

Traps are defects which capture electrons or holes and release them again later. They do not move, but their charge changes the electric potential, and the capture takes time.

A trap has its own density ``n_\mathrm{t}``, but no flux. It only changes through the [reaction term](reactions.md). For traps which are filled by electrons from the conduction band, the electrons are exchanged at the rate

```math
\underbrace{s \, n_\mathrm{n} ( N_\mathrm{t} - n_\mathrm{t} )}_{\text{capture}} - \underbrace{e \, n_\mathrm{t}}_{\text{escape}} ,
```

with the trap density ``N_\mathrm{t}`` and the capture rate ``s``. The escape rate ``e`` follows from ``s``, because capture and escape are balanced in equilibrium.

**Difference to Shockley-Read-Hall recombination:** there, traps are also responsible for the recombination, but their charge is not calculated. Use the trap model if filling and emptying the traps matters.

## How do I use it?

```julia
enable_trap_carrier!(data, trapCarrier = iphit, regions = [regionflake])

params.chargeNumbers[iphit] = -1                                  # acceptor trap
params.recombinationTrapCaptureRates[iphit, iphin, regionflake] = s # exchange with electrons
```

!!! note "Planned"
    - donor and acceptor traps
    - trap energy: a single level, or a Gaussian distribution of levels
    - traps together with mobile ions

**Example:** [Ex110](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex110_MoS2_withIons_withTraps.jl) (traps and mobile ions in a memristor)
