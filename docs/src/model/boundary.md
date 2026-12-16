# Boundary and interface conditions

## What is it?

At the outer boundary of a device, we need to say what happens to the electric potential ``\psi`` and to the charge carriers. This depends on the type of contact. At an inner interface between two materials, additional recombination can take place.

![Boundary conditions for the different contact types](../assets/boundary_conditions.svg)

Boundaries without a chosen model are insulating: no current and no electric field pass through them (homogeneous Neumann conditions).

## Overview

| Type | Where | Typical use | Example |
|:---|:---|:---|:---|
| [`OhmicContact`](@ref) | outer | ideal metal contact on a doped layer | [Ex101](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex101_PIN.jl) |
| [`SchottkyContact`](@ref) | outer | metal contact with an energy barrier | [Ex113](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex113_PSC_SeriesShuntResistance.jl) |
| [`SchottkyBarrierLowering`](@ref) | outer, 1D only | Schottky contact with image force effect | [Ex107](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex107_MoS2_withIons_BarrierLowering.jl) |
| [`MixedOhmicSchottkyContact`](@ref) | outer | barrier for ``\psi``, ohmic for the carriers | [Ex112](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex112_PSC_TwoIonicCarriers.jl) |
| [`GateContact`](@ref) | outer | gate separated by an oxide layer | [Ex205](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex205_MOSFET.jl) |
| [`InterfaceRecombination`](@ref) | inner | losses between two materials | [Ex201](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex201_PSC_Textured.jl) |
| [`InterfaceNone`](@ref) | inner | no additional model (default) | |

## How do I use it?

Choose one type per boundary region, before calling `System`:

```julia
data.boundaryType[bregionLeft] = OhmicContact
data.boundaryType[bregionRight] = SchottkyContact
```

### Ohmic contact

The contact is charge neutral, and the quasi Fermi potentials equal the applied voltage ``U``:

```math
\psi = \psi_0 + U, \qquad \varphi_n = \varphi_p = U .
```

Here, ``\psi_0`` is the potential at the contact in equilibrium. It is calculated automatically, so no further parameters are needed.

### Schottky contact

The barrier ``\phi_S`` fixes the potential. Electrons and holes leave or enter the device with a velocity ``v_\alpha``:

```math
\psi = - \frac{\phi_S - E_c}{q} + U, \qquad
\mathbf{j}_\alpha \cdot \boldsymbol{\nu} = z_\alpha q v_\alpha ( n_\alpha - n_{\alpha,0} ) .
```

The equilibrium density ``n_{\alpha,0}`` follows from the barrier. You provide the barrier and the velocities:

```julia
params.SchottkyBarrier[bregionRight] = 0.7 * eV
params.bVelocity[iphin, bregionRight] = vn
params.bVelocity[iphip, bregionRight] = vp
```

With `SchottkyBarrierLowering`, the barrier is additionally reduced by the electric field at the contact. This type works only in 1D and needs to be set at both contacts. It also needs `params.dielectricConstantImageForce`.

### Gate contact

The gate acts on the semiconductor through an oxide layer with thickness ``d_\text{ox}`` and permittivity ``\varepsilon_\text{ox}``. No current flows through it:

```math
\varepsilon_s \nabla \psi \cdot \boldsymbol{\nu} + \frac{\varepsilon_\text{ox}}{d_\text{ox}} ( \psi - U_G ) = Q_\text{ss}, \qquad
\mathbf{j}_\alpha \cdot \boldsymbol{\nu} = 0 .
```

```julia
params.dielectricConstantOxideGate[bregionGate] = εr_ox * ε_0
params.thicknessOxideGate[bregionGate] = d_ox
params.surfaceChargeDensityGate[bregionGate] = q * Nss
```

Here, ``\boldsymbol{\nu}`` is the outer normal vector of the semiconductor, and ``Q_\text{ss} = q N_\text{ss}`` the surface charge density at the interface.

!!! details "Where does this condition come from?"
    We look at the semiconductor ``\Omega_s`` and the oxide layer ``\Omega_\text{ox}`` separately.

    ![Gate contact with oxide layer](../images/Gate-boundary-condition.png)

    In both domains, Poisson's equation holds:

    ```math
    \begin{aligned}
    - \nabla \cdot ( \varepsilon_s \nabla \psi_s ) &= q ( C + p - n ) && \text{in } \Omega_s , \\
    - \nabla \cdot ( \varepsilon_\text{ox} \nabla \psi_\text{ox} ) &= 0 && \text{in } \Omega_\text{ox} .
    \end{aligned}
    ```

    At the interface ``\Gamma_I`` between them, Gauss's law connects the electric fields on both sides with the surface charge ``Q_\text{ss}``:

    ```math
    \varepsilon_s \nabla \psi_s \cdot \boldsymbol{\nu} - \varepsilon_\text{ox} \nabla \psi_\text{ox} \cdot \boldsymbol{\nu} = Q_\text{ss} .
    ```

    The oxide is thin, so we assume that the potential changes linearly across it:

    ```math
    \nabla \psi_\text{ox} \cdot \boldsymbol{\nu} = \frac{ U_G - \psi_s }{ d_\text{ox} } .
    ```

    Inserting this with ``\psi = \psi_s`` gives the condition above.

### Recombination at an interface

Electrons and holes can recombine at the interface between two materials:

```math
R_\text{surf} = \frac{ n p \left( 1 - \exp \left( \frac{ q ( \varphi_n - \varphi_p ) }{ k_B T } \right) \right) }
{ \frac{1}{v_p} ( n + n_\tau ) + \frac{1}{v_n} ( p + p_\tau ) } .
```

```julia
data.boundaryType[bregionJ1] = InterfaceRecombination

params.recombinationSRHvelocity[iphin, bregionJ1] = vn
params.recombinationSRHvelocity[iphip, bregionJ1] = vp
params.bRecombinationSRHTrapDensity[iphin, bregionJ1] = nτ
params.bRecombinationSRHTrapDensity[iphip, bregionJ1] = pτ
```

## Applying a voltage

**Constant voltage**, for example in a bias loop:

```julia
set_contact!(ctsys, bregionRight, Δu = 0.5 * V)
```

**Time-dependent voltage**, with one function per outer boundary:

```julia
scan(t) = scanrate * t
data = Data(grid, numberOfCarriers, contactVoltageFunction = [zeroVoltage, scan])
```

At a gate contact, only `set_contact!` has an effect.

## Coupling to an external circuit

A contact can also be part of a circuit. Then the voltage ``V`` at the contact is not known in advance, but follows from an additional **algebraic equation**. With a series resistance ``R_s`` and a shunt resistance ``R_{sh}`` (per unit area), Kirchhoff's current law reads

```math
\frac{V_\text{app} - V}{R_s} - J(V) - \frac{V}{R_{sh}} = 0 ,
```

where ``V_\text{app}`` is the applied voltage and ``J(V)`` the current density through the device.

**The trick:** the drift-diffusion system itself stays unchanged. The circuit equation is solved around it with a secant method. For each trial value of ``V``, we set the contact voltage, solve the system and calculate the current:

```julia
function device(inival, V)
    set_contact!(ctsys, bregionRight, Δu = V)
    solution = solve(ctsys; inival, control)
    return solution, get_current_val(ctsys, solution)
end
```

The same idea works for other algebraic equations that depend on the contact voltage and the current. See [`Ex113_PSC_SeriesShuntResistance.jl`](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex113_PSC_SeriesShuntResistance.jl) for the complete example, including the sign convention of the current.

## See also

- [Getting started: PIN diode](../pin.md) for ohmic contacts in a complete example
- [API reference](../api.md) for all functions
