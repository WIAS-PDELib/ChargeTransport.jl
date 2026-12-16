# API reference

The functions and types are grouped by topic, in the same order as the documentation.

```@docs
ChargeTransport.ChargeTransport
```

## Setting up a problem

```@autodocs
Modules = [ChargeTransport]
Pages = ["system/params.jl", "system/data.jl", "system/build.jl"]
```

## Carriers and densities

```@autodocs
Modules = [ChargeTransport]
Pages = ["ct_distributions.jl", "physics/density.jl", "physics/storage.jl", "system/species.jl"]
```

## Fluxes

```@autodocs
Modules = [ChargeTransport]
Pages = ["physics/flux.jl"]
```

## Reactions

```@autodocs
Modules = [ChargeTransport]
Pages = ["physics/reaction.jl", "physics/recombination.jl", "physics/generation.jl"]
```

## Boundary and interface conditions

```@autodocs
Modules = [ChargeTransport]
Pages = ["physics/boundary.jl"]
```

## Solving

```@autodocs
Modules = [ChargeTransport]
Pages = ["system/solve.jl"]
```

## Results

```@autodocs
Modules = [ChargeTransport]
Pages = ["physics/postprocessing.jl", "ct_plotting.jl"]
```

## Model choices

```@autodocs
Modules = [ChargeTransport]
Pages = ["ct_datatypes.jl"]
```

## Constants and input

```@autodocs
Modules = [ChargeTransport]
Pages = ["ct_constants.jl", "ct_io.jl"]
```

## Parameter sets

```@autodocs
Modules = [ChargeTransport]
Pages = ["Params_Laser_simple.jl", "Params_MOSFET_Si.jl", "Params_PSC_PCBM_MAPI_Pedot.jl", "Params_PSC_TiO2_MAPI_spiro.jl", "Params_PSC_C60_TripleCation_PTAA.jl", "Params_PSC_PCBM_MAPI_PTAA.jl"]
```

