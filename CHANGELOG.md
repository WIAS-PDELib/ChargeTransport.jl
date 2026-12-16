# Changelog


All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

-----------------------------------------------------------------------------------------------
## [Unreleased]

### Added
- Logo in the documentation, and a variant of the logo for dark mode (README and documentation).

## [1.13.0]

### Added
- Example `Ex113_PSC_SeriesShuntResistance` and parameter file `Params_PSC_C60_TripleCation_PTAA`: stationary I-V curves of a PSC connected to an external circuit with series and shunt resistance (additional algebraic equation), solved with a secant method for the terminal voltage.
- Logo for ChargeTransport.jl to top of README.md
- Docstrings for all exported names, and a test which checks this for Julia >= 1.11.

### Changed
- Keyword `poissonOnly` in `equilibrium_solve!` (default `true`): calculate the equilibrium by solving only the Poisson equation, with zero quasi Fermi potentials and the electroneutral potential as initial guess.
- Faster and more robust `equilibrium_solve!` with photogeneration: the generation is now turned on via VoronoiFVM embedding.

### Fixed
- Deprecated method `plot_IV` no longer fails due to an undefined variable.

## v1.12.1

### Changed
- Internal file layout: `ct_physics.jl` and `ct_system.jl` were split into smaller units
  located in `src/physics/` and `src/system/`. No changes to the public API.

## v1.12.0

### Added
- Statistics function `FermiDiracZero` corresponding to a 2-D density of states.
- Keyword `ionDensityTol` in `equilibrium_solve!` (default 0.0, i.e. off): additional stopping criterion for the ionic energy calculation, `maximum(abs, y) < ionDensityTol`, with `y` as the deviation of the mean ionic densities from their targets. Useful for several ionic carriers, where the rounded energies may oscillate in the last digit and never satisfy `E_new == E`.

## v1.11.0

### Added
- Optional keyword `averageDensity` in `enable_ionic_carrier!` to prescribe the mean ionic
  density per region (e.g. for compensating carriers without background charge).
- Keyword `energyDigits` in `equilibrium_solve!` to set the rounding of the ionic band-edge energies (default 4, i.e. 0.1 meV).
- Keyword `verboseEnergy` in `equilibrium_solve!` to print the iterations of the ionic energy calculation.
- Example with two ionic carriers for PSCs

### Changed
- Ionic band-edge energies are now computed simultaneously with Broyden's method (secant method for one ionic carrier).

### Deprecated
- Keywords `ytol` and `yabstol` of `equilibrium_solve!` are no longer used.

### Fixed
- Case without ionic carriers and energy calculation for several ionic carriers.
- Density plots: vacancy densities are now only plotted in the regions where they are defined.


## v1.10.1

### Fixed
- integrated_density so it will work for general charge numbers


## v1.10.0

### Added
- `generationData` can now also be a function `(node, data) -> G` used with `GenerationUserDefined`, e.g. for a space-, region- or time-dependent generation rate (`node.time`); previously only arrays of nodal values were supported
- new example `Ex111_PSC_Degradation.jl`: perovskite solar cell with a degradation/recovery model between holes and anion vacancies, implemented via `data.customReaction!`

## v1.9.0

### Added
- data.customReaction! : Where a user can pass a custom function which takes arguments f, u, node, data.
- data.paramsuser : Struct where user stores constants needed in function  data.customReaction!

## v1.8.0

### Added
- statistics functions to approximate the solution to Gauss-Fermi integrals, `GaussFermiPaasch` and `GaussFermiSimpson13`
- basic unit tests for statistics functions

### Changed
- the trap reaction function to a mathematically equivalent formalism which is more flexible and numerically more stable
- name of abstract type `SingleStateTrap` to `TrapCaptureEscape`

## v1.7.1

### Fixed
- internal vacancy energy calculation now works for charge numbers beyond one


## v1.7.0

### Added

- Added gate-related parameters `thicknessOxideGate`, `surfaceChargeDensityGate`, `dielectricConstantOxideGate`
- Added new boundary reaction type `GateContact`
- Added 2D metal-oxide-semiconductor field-effect transistor (MOSFET) example `Ex205_MOSFET.jl`

## v1.6.0

### Added

- New method `read_diodat(filename)`: Read functions from  WIAS-TeSCA dios "*.dat" output files

## v1.5.0

### Removed

- all hard dependencies for `PyPlot` are removed

### changed

- all library plotting functions in `ct_plotting` are now changed to use a `GridVisualizer`
- the old signature is still available but deprecated
- the user can choose any plotter supported by `GridVisualize` (currently `PythonPlot`, `Makie` flavors and `PlutoVista`)
- `PyPlot` and `Plots` are also supported, but not recommended
- all 1D examples are rewritten to use the new plotting routines
- all 2D examples are still hard-wired to `Py[thon]Plot`, but the users have to provide this package in their own (global) environment

## v1.4.0

### Added

  - Added example Ex201_PSC_Textured.jl which computes the charges in textured 2D solar cell.

## v1.3.1

### Fixed

  - default for the boundary values of the parameters `doping`, `densityOfStates`, and `bandEdgeEnergy` should only be set, if user did not declare them

## v1.3.0

### Added

  - Implemented single state traps as a carrier spiecies with no flux
  - Added addTrapCaptureEscape! function to compute reaction between traps and mobile electrical species.
  - Added example Ex110_MoS2_withIons_withTraps.jl to test traps

## v1.2.7

### Changed
  - we rely now more on default values and deleted the definition of the `fluxApproximation` and the statistics function `F` (if Boltzmann) from the examples

### Fixed
  - The default for the boundary values of the parameters `doping`, `densityOfStates`, and `bandEdgeEnergy` can be set as in the neighboring region. This was not done correctly.

## v1.2.6

### Changed
  - removed manual time stepping in all perovskite solar cell examples

### Fixed
  - displacement current was missing in current calculation


## v1.2.5

### Changed
  - removed `pause` call in `plot_IV`

## v1.2.4

### Changed
  - Cleanup of return values of plotting functions, all return `nothing` now.
  - no implicit `show` call in potting functions; do this explicitly if needed

## v1.2.3

### Changed
  - Density of states and mobilities are by default now set one, while band edge energies are set to zero.
  - If the user does not define `data.bulkRecombination`, by default recombination is set off. Caution: For semiconductor applications with electrons and holes, this method does method may still need to be initialized, e.g., when working with the Schottky barrier lowering boundary model.


## v1.2.2

### Added
  - In `equilibrium_solve!()`, we have now two additional inputs: `verbose` and `yabstol` to control the secant method for finding vacancy energy levels

## v1.2.1

### Fixed
  - Fixed broken math mode in docs
  - fixed some plotting, by properly including parameters
  - fixed unnecessary photogeneration loop in notebook

## v1.2.0

### Added
  - Modified `equilibrium_solve!()`. Directly computes now the correct energy level such that the average vacancy density matches the user-defined target, if the argument is `vacancyEnergyCalculation = true`. Check the [package documentation](https://wias-pdelib.github.io/ChargeTransport.jl/stable/PSC/) for more information
  - Added method integrated_density, which computes the integrated carrier density for a given species `icc` and region `ireg`
  - Extended Data structure with `data.regionVolumes`, which stores the volume (measure) of each subregion

### Changed
  - loop for increasing photogeneration rate is now also included internally, see Ex103. There is now no need to do this by the user.

## v1.1.0

### Fixed
  - fixed broken v1.0.0 release

## v1.0.0

### Added
  - `Params` can be constructed with `numberOfRegions`, `numberOfBoundaryRegions` and `numberOfCarriers`
  - `Params` can be constructed directly from problem specific parameter structs

### Changed
  - parameter files are replaced by parameter structs with explicit parameter access: `p = parameter_set(); p.foo` to access parameter `foo`;
    you can specify in the examples which `parameter_set` is used.
  - all examples scripts are overhauled with the new parameter set usage
  - global unit factors are removed: we rely on local unit factors from `LessUnitFul.jl`, provided by `@local_unitfactors` and `ufac""`
  - new globally available dimensionless `constants` object, containing the default physical constants
  - new application specific `teSCA_constants`, `pdelib_constants`, `unit_constants` are also available
  - `Data` needs a `constants` object as a key word argument, defaults to standard constants
  - notebook folder name from `pluto-examples` to `notebooks`

### Removed
  - Thermal voltage `UT` is no longer part of the `Params`, since this value may depend on different definitions of the elementary charge `q`
  - methods taking `UT` as an argument take the temperature now instead
  - exported global physical constants
  - `enable_trap_carrier!()` method as the underlying model and discretization were not correctly set up

## v0.6.0 July 23, 2025

#### Fixed
  - documentation via Documenter.jl

## v0.5.0 July 17, 2025

#### Added
  - functions for internal data handling: datadir, examplesdir, parametersdir
  - possibility to add a stimulated recombination term for laser applications
  - struct ParamsOptical to hold fields for laser applications
#### Fixed
  - correct inclusion of parameter files independent of folder, from which they are started
  - corrected definition of numberOfNodes in function ParamsNodal
#### Changed
  - adjusted argument inival for function equilibrium_solve! to be inserted if desired

## v0.4.0 May 26, 2025

#### Changed
  - adjusted global (constants and units) are mutable globals now for compatibility with julia 1.2 (will change with a proper export in upcoming 1.0 release)


## v0.3.0 April 29, 2025

#### Added
  - code quality checks
  - Runic code formatting
  - post-process methods
