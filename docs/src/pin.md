# Getting started: PIN diode

We simulate a GaAs diode with three layers (p-doped, intrinsic, n-doped) and calculate its I-V curve. The device has only electrons and holes and is stationary, so it shows the basic workflow without any extras.

This is a shortened version of [`Ex101_PIN.jl`](https://github.com/WIAS-PDELib/ChargeTransport.jl/blob/master/examples/Ex101_PIN.jl), which also contains the plots.

## Step 0: Packages and units

```julia
using ChargeTransport
using ExtendableGrids

@local_unitfactors μm cm s ns V K
(; q, k_B, ε_0) = ChargeTransport.constants
eV = q * V
```

## Step 1: Grid

The grid needs to know which **region** each cell belongs to. Later, every region gets its own parameters. The two outer **boundary regions** are the contacts; in 1D, the left one has number 1 and the right one number 2.

```julia
regionAcceptor, regionIntrinsic, regionDonor = 1, 2, 3
bregionAcceptor, bregionDonor = 1, 2

h = 2.0 * μm # thickness of each layer
coord = collect(range(0.0, stop = 3 * h, length = 34))
grid = simplexgrid(coord)

cellmask!(grid, [0.0], [h], regionAcceptor)
cellmask!(grid, [h], [2 * h], regionIntrinsic)
cellmask!(grid, [2 * h], [3 * h], regionDonor)
```

## Step 2: Model

`Data` collects all choices about the model. Here, we say which carriers exist, which recombination processes are active and which contacts we have.

```julia
iphin, iphip = 1, 2 # electrons, holes
numberOfCarriers = 2

data = Data(grid, numberOfCarriers)
data.modelType = Stationary
data.bulkRecombination = set_bulk_recombination(;
    iphin, iphip,
    bulk_recomb_Auger = true,
    bulk_recomb_radiative = true,
    bulk_recomb_SRH = true
)
data.boundaryType[bregionAcceptor] = OhmicContact
data.boundaryType[bregionDonor] = OhmicContact
```

More on these choices: [Reactions](model/reactions.md), [Boundary and interface conditions](model/boundary.md)

## Step 3: Parameters

`Params` contains the numbers that belong to the model. Most of them are given per carrier and region.

```julia
Nc = 4.35e17 / cm^3
Nv = 9.14e18 / cm^3

params = Params(grid[NumCellRegions], grid[NumBFaceRegions], numberOfCarriers)
params.temperature = 300.0 * K
params.chargeNumbers[iphin] = -1
params.chargeNumbers[iphip] = 1

for ireg in 1:3
    params.dielectricConstant[ireg] = 12.9 * ε_0

    params.densityOfStates[iphin, ireg] = Nc
    params.densityOfStates[iphip, ireg] = Nv
    params.bandEdgeEnergy[iphin, ireg] = 1.424 * eV
    params.bandEdgeEnergy[iphip, ireg] = 0.0 * eV
    params.mobility[iphin, ireg] = 8500.0 * cm^2 / (V * s)
    params.mobility[iphip, ireg] = 400.0 * cm^2 / (V * s)

    params.recombinationRadiative[ireg] = 1.0e-10 * cm^3 / s
    for icc in (iphin, iphip)
        params.recombinationSRHLifetime[icc, ireg] = 1.0 * ns
        params.recombinationSRHTrapDensity[icc, ireg] = 1.0e10 / cm^3
        params.recombinationAuger[icc, ireg] = 1.0e-29 * cm^6 / s
    end
end

params.doping[iphin, regionDonor] = Nc
params.doping[iphip, regionAcceptor] = 0.46 * Nv

data.params = params
ctsys = System(grid, data)
```

!!! tip
    Call `System` only after all model choices and parameters are set.

## Step 4: Equilibrium

We first solve the problem without any applied voltage.

```julia
control = SolverControl()
solution = equilibrium_solve!(ctsys; control)
```

**Why equilibrium first?** Without an applied voltage, no current flows and all quasi Fermi potentials are zero. Only Poisson's equation remains, which is much easier to solve. The result is a good initial guess for everything that follows.

## Step 5: I-V curve

We increase the voltage in small steps. Each solution is the initial guess for the next step.

```julia
biasValues = range(0, stop = 1.5 * V, length = 32)
IV = Float64[]
inival = solution

for Δu in biasValues
    set_contact!(ctsys, bregionAcceptor, Δu = Δu)
    solution = solve(ctsys; inival, control)
    inival .= solution
    push!(IV, get_current_val(ctsys, solution))
end
```

`IV` now contains the current density for each voltage.

!!! note "Planned"
    A figure with the band diagram and the I-V curve.

## Where to go next

- Another contact type: [Boundary and interface conditions](model/boundary.md)
- Other statistics functions: [Carriers and densities](model/carriers.md)
- More carriers: [Mobile ions](model/ions.md), [Traps](model/traps.md)
- Light, ions and a time-dependent scan: [J-V curves and hysteresis](experiments/jv_hysteresis.md)
