# Mobile ions

## What is it?

In some materials, not only electrons and holes move, but also ions or ion vacancies, for example in perovskites. They are much slower, so the device still reacts when electrons and holes have long reached their final state. Typical consequences are [hysteresis](../experiments/jv_hysteresis.md) and the [switching of memristors](../experiments/memristor_switching.md).

Ions follow the same equations as electrons and holes, with three differences:

- **They stay in their layer.** You choose the regions where they exist, and they cannot leave them.
- **Their density is limited.** There is only a limited number of places for ions in the material.
- **Their average density is given.** The contacts do not supply any ions.

The limit is part of the statistics function. By default, it is the Fermi-Dirac integral of order ``-1``,

```math
n_\alpha = N_\alpha \mathcal{F}_{-1}(\eta_\alpha), \qquad \mathcal{F}_{-1}(\eta) = \frac{1}{\exp(-\eta) + 1},
```

so that ``n_\alpha`` always stays below the maximum density ``N_\alpha``.

## How do I use it?

```julia
enable_ionic_carrier!(data, ionicCarrier = iphia, regions = [regionIntrinsic])
```

```julia
params.chargeNumbers[iphia] = 1                 # anion vacancies are positively charged
params.mobility[iphia, regionIntrinsic] = μa
params.densityOfStates[iphia, regionIntrinsic] = Na # maximum density
params.doping[iphia, regionIntrinsic] = Ca      # background charge
```

### Average density

In the literature, usually the average ion density is given. No ions can leave their layer ``\Omega_\alpha``, so this average stays the same at all times:

```math
\frac{1}{|\Omega_\alpha|} \int_{\Omega_\alpha} n_\alpha ( \mathbf{x}, t ) \, d\mathbf{x} = \bar n_\alpha^{\,\text{target}} .
```

The unknowns are potentials and not densities, so we cannot prescribe this value directly. Instead, we need the energy level ``E_\alpha`` which leads to the correct average. It can be calculated together with the equilibrium:

```julia
solution = equilibrium_solve!(ctsys; control, vacancyEnergyCalculation = true)
```

By default, the target is the background charge `params.doping`. If there is none, for example for two ionic carriers which compensate each other, you give the target directly:

```julia
enable_ionic_carrier!(data, ionicCarrier = iphia, regions = [regionIntrinsic], averageDensity = [Ca])
enable_ionic_carrier!(data, ionicCarrier = iphic, regions = [regionIntrinsic], averageDensity = [Ca])
```

| Option | Meaning | Default |
|:---|:---|:---|
| `energyDigits` | decimal places of the energy in eV | 4, so 0.1 meV |
| `ionDensityTol` | tolerance for the average density | 0.0, so off |
| `verboseEnergy` | print the iterations | `false` |

To check the result:

```julia
integral = integrated_density(ctsys, sol = solution, icc = iphia, ireg = regionIntrinsic)
println("Average density: ", integral / data.regionVolumes[regionIntrinsic])
println("Energy in eV: ", data.params.bandEdgeEnergy[iphia, regionIntrinsic] / data.constants.q)
```

!!! tip
    In 1D, the calculation is fast. In 2D and 3D, calculate the energy once and store it, if you use the same parameters several times.

!!! details "Is the energy unique?"
    Yes, as long as ``\psi`` is fixed at the contacts. Charge neutrality is not needed for this.

    We sketch the proof for anion and cation vacancies, ``\alpha \in \{a, c\}``. We take two solutions and set ``w = \psi^* - \psi``, ``\Delta E_\alpha = E_\alpha^* - E_\alpha`` and ``\Delta n_\alpha = n_\alpha^* - n_\alpha``.

    *Step 1: multiply by ``w`` and integrate.* We subtract the two Poisson equations, multiply by ``w`` and integrate. Since ``w = 0`` at the contacts, we get

    ```math
    \int_\Omega \varepsilon_s |\nabla w|^2 \, d\mathbf{x} = \underbrace{q \int_\Omega ( \Delta n_p - \Delta n_n ) \, w \, d\mathbf{x}}_{\le 0} + \sum_\alpha q z_\alpha \int_{\Omega_\alpha} \Delta n_\alpha \, w \, d\mathbf{x} .
    ```

    *Step 2: add a constant.* The average densities are fixed, so ``\int_{\Omega_\alpha} \Delta n_\alpha \, d\mathbf{x} = 0``. Hence, we can add a constant to ``w`` without changing the ion terms:

    ```math
    q z_\alpha \int_{\Omega_\alpha} \Delta n_\alpha \, w \, d\mathbf{x} = - \int_{\Omega_\alpha} \Delta n_\alpha \, z_\alpha ( \Delta E_\alpha - q w ) \, d\mathbf{x} .
    ```

    *Step 3: compare the signs.* Since ``\mathcal{F}_{-1}`` is increasing, ``\Delta n_\alpha`` and ``z_\alpha ( \Delta E_\alpha - q w )`` have the same sign, so every ion term is non-positive. The same holds for electrons and holes, whose energies are fixed anyway.

    Thus, ``\int_\Omega \varepsilon_s |\nabla w|^2 \, d\mathbf{x} \le 0``, which gives ``w = 0`` and then also ``\Delta E_a = \Delta E_c = 0``. The same argument works for any number of ionic carriers.

    With only Neumann boundary conditions, all energies could be shifted together with ``\psi``, and the solution would no longer be unique.

!!! details "How is the energy calculated?"
    **Root-finding problem.** For ``m`` ionic carriers, we look for ``\mathbf{E} \in \mathbb{R}^m`` with ``\mathbf{G}(\mathbf{E}) = \mathbf{0}``, where

    ```math
    G_\alpha(\mathbf{E}) = \mathcal{F}_{-1}^{-1} \left( \frac{\bar n_\alpha(\mathbf{E})}{N_\alpha} \right) - \mathcal{F}_{-1}^{-1} \left( \frac{\bar n_\alpha^{\,\text{target}}}{N_\alpha} \right), \qquad
    \bar n_\alpha(\mathbf{E}) = \frac{1}{|\Omega_\alpha|} \int_{\Omega_\alpha} n_\alpha ( \psi[\mathbf{E}], E_\alpha ) \, d\mathbf{x} .
    ```

    We apply ``\mathcal{F}_{-1}^{-1}``, because this makes ``\mathbf{G}`` nearly linear in ``\mathbf{E}``.

    **Newton's method** would use

    ```math
    \mathbf{E}^{k+1} = \mathbf{E}^k - J(\mathbf{E}^k)^{-1} \mathbf{G}(\mathbf{E}^k), \qquad J_{\alpha\beta} = \frac{\partial G_\alpha}{\partial E_\beta} .
    ```

    However, ``\mathbf{G}`` depends on ``\mathbf{E}`` through ``\psi[\mathbf{E}]``, so the Jacobian is not known explicitly.

    **Broyden's method.** Instead, the Jacobian is approximated by finite differences once at the start, and then updated from the last two iterates. With ``\mathbf{s}^k = \mathbf{E}^{k+1} - \mathbf{E}^k`` and ``\Delta \mathbf{G}^k = \mathbf{G}(\mathbf{E}^{k+1}) - \mathbf{G}(\mathbf{E}^k)``,

    ```math
    J_{k+1} = J_k + \frac{ ( \Delta \mathbf{G}^k - J_k \mathbf{s}^k ) ( \mathbf{s}^k )^T }{ \| \mathbf{s}^k \|^2 } .
    ```

    Thus, each iteration costs only one solution of the equilibrium problem. For one ionic carrier, this is the secant method.

    **Stopping.** All energies are rounded to `energyDigits` decimal places in eV. The iteration stops once rounding gives back the same energies. It also stops once ``\max_\alpha |G_\alpha(\mathbf{E}^k)| <`` `ionDensityTol`. This helps with several ionic carriers, where the rounded energies may jump in the last digit; ``5 \cdot 10^{-5}`` corresponds to a relative deviation of about 0.005 %.

!!! note "Planned"
    Reactions between ions and holes with `customReaction!`.

**Examples:** [Ex104](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex104_PSC_Photogeneration.jl) (one ionic carrier), [Ex112](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex112_PSC_TwoIonicCarriers.jl) (two ionic carriers), [Ex111](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex111_PSC_DegradationRecovery.jl) (reactions with ions)
