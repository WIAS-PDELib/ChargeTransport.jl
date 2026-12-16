# Overview

`ChargeTransport.jl` is not limited to one type of device. This section is sorted by device. If you are looking for a measurement, go to [Simulate your experiment](../experiments/overview.md).

Each application combines different parts of the mathematical model:

| Application | Dimension | Special features |
|:---|:---:|:---|
| [Perovskite solar cells](perovskite_solar_cells.md) | 1D, 2D, 3D | photogeneration, mobile ions, textured interfaces |
| [Memristors](memristors.md) | 1D | mobile ions, traps, Schottky barrier lowering |
| [MOSFET](mosfet.md) | 2D | gate contact, four contacts |
| [Laser](laser.md) | 2D | stimulated recombination, coupling to an optical mode |

Each page has the same structure: the device, its equations and boundary conditions, the important lines of code, and a result.

!!! note "Planned"
    - a small picture of each device
    - a list of all example files, including those without an own page, such as the PIN diodes ([Ex101](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex101_PIN.jl), [Ex102](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex102_PIN_nodal_doping.jl)) and the non-dimensional examples ([Ex109](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex109_PSC_NonDimensional.jl), [Ex203](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex203_LBIC_NonDimensional.jl))
