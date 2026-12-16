# Perovskite solar cells

A perovskite solar cell converts light into current. It combines layers of different materials with photogeneration and slowly moving ions.

## The device

The perovskite layer lies between two transport layers: one for electrons (ETL) and one for holes (HTL).

## The model

| Part | Choice |
|:---|:---|
| carriers | electrons and holes everywhere, anion vacancies only in the perovskite layer |
| light | [photogeneration](../model/reactions.md), uniform or Beer-Lambert |
| contacts | [ohmic](../model/boundary.md), optionally with recombination at the interfaces |
| voltage | time-dependent [scan](../simulation/solving.md), forward and backward |

The unknowns are the quasi Fermi potentials ``\varphi_n, \varphi_p, \varphi_a`` and the electric potential ``\psi``. In the perovskite layer, they solve

```math
\begin{aligned}
- \nabla \cdot ( \varepsilon_s \nabla \psi ) &= q \Big( ( n_p - C_p ) - ( n_n - C_n ) + ( n_a - C_a ) \Big) , \\
- q \, \partial_t n_n + \nabla \cdot \mathbf{j}_n &= - q \, ( G - R ) , \\
q \, \partial_t n_p + \nabla \cdot \mathbf{j}_p &= q \, ( G - R ) , \\
q \, \partial_t n_a + \nabla \cdot \mathbf{j}_a &= 0 .
\end{aligned}
```

In the transport layers, the equations are the same, but without the vacancies. Further ionic carriers, for example cation vacancies, can be added in the same way. For more details on the model, see [Abdel et al. (2021)](https://www.sciencedirect.com/science/article/abs/pii/S0013468621009865).

Compared to the [PIN diode](../pin.md), new are: the ions, jumps of the parameters between the layers, the light, and the time dependence.

## In 2D and 3D

![Grid and electric potential of a two-dimensional device](../assets/example_2d.png)

The model and the code stay the same, only the grid changes:

| Grid | Package | Example |
|:---|:---|:---|
| structured, 2D | [ExtendableGrids.jl](https://github.com/WIAS-PDELib/ExtendableGrids.jl) | Ex202 |
| unstructured, 2D | [Triangulate.jl](https://github.com/JuliaGeometry/Triangulate.jl) | Ex201, `PSC_2D_unstructuredGrid.jl` |
| unstructured, 3D | [TetGen.jl](https://github.com/JuliaGeometry/TetGen.jl) | `Grid_3D.jl` |

## Variants

| Variant | Example |
|:---|:---|
| recombination at the interfaces | Ex106 |
| graded interfaces | Ex105 |
| textured cell in 2D | Ex201 |
| degradation and recovery | Ex111 |
| anion and cation vacancies | Ex112 |
| series and shunt resistance | Ex113 |

!!! note "Planned"
    - a picture of the device
    - the J-V curve, with and without mobile ions

**Main example:** Ex104

Experiments: [J-V curves and hysteresis](../experiments/jv_hysteresis.md), [Degradation and recovery](../experiments/degradation.md)

More details: [Mobile ions](../model/ions.md), [Reactions](../model/reactions.md), [Equilibrium, voltage and time stepping](../simulation/solving.md)
