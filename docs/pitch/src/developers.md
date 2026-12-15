# For developers

This page is for changing the package itself. If you only want to use your own reactions or scan protocols, the pages of the [mathematical model](model/overview.md) and of [solving and results](simulation/solving.md) are the right place.

## Package structure

| Folder | Content |
|:---|:---|
| `src/physics` | what is solved: one file per process, such as `flux.jl` or `boundary.jl` |
| `src/system` | how it is set up and solved: parameters, data, system, solver |
| `parameter_files` | predefined parameter sets |
| `examples` | examples, which are also used as tests |

## Connection to VoronoiFVM

Each term of the [model](model/overview.md) is passed to VoronoiFVM as one function:

| Term | Function | File |
|:---|:---|:---|
| ``z_\alpha q \, \partial_t n_\alpha`` | `storage!` | `physics/storage.jl` |
| ``\nabla \cdot \mathbf{j}_\alpha`` and ``\nabla \cdot (\varepsilon_s \nabla \psi)`` | `flux!` | `physics/flux.jl` |
| ``z_\alpha q \, r_\alpha`` and the space charge | `reaction!` | `physics/reaction.jl` |
| boundary and interface conditions | `breaction!` | `physics/boundary.jl` |

!!! note "Planned"
    - **How to add a new model:** one worked example, from the new type to the test
    - **Conventions:** naming, units, adding an example, changelog entry, and a docstring for every exported name
