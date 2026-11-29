# LingXiaoIO.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://henry2004y.github.io/LingXiaoIO.jl/stable)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://henry2004y.github.io/LingXiaoIO.jl/dev)
[![CI](https://github.com/henry2004y/LingXiaoIO.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/henry2004y/LingXiaoIO.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

Shared simulation output scheduling, zero-allocation diagnostic/output callbacks, SWMF/BATSRUS `.out` ASCII & binary writers, BATSRUS `ModUserMars` crustal spherical-harmonic coefficient reader, and optional weak-dependency extensions for `AMReX`, `JLD2`, `MPI`, `WriteVTK`, and `ReadVTK` across the **LingXiaoPlasma** suite.

## Key Features

- **Event Scheduling (`EventSchedule`, `should_trigger!`)**: Cadence descriptor firing every `dn > 0` steps and/or every `dt > 0` simulation time units with `O(1)` time-jump catchup, `Inf` handling, and `0 B` heap allocations.
- **Zero-Allocation Callbacks (`CallbackSet`)**: Concrete `LingXiaoBase.AbstractCallback` wrappers (`SummaryCallback`, `VTKCallback`, `CheckpointCallback`, `PlotfileCallback`) bundled into a tuple-unrolled `CallbackSet` with lifecycle hooks (`initialize_callbacks!`, `run_callbacks!`, `finalize_callbacks!`).
- **SWMF / BATSRUS `.out` Writers (`write_swmf_out`)**: Pure-Julia 1D, 2D, and 3D rectilinear `.out` snapshot writers supporting `:ascii`, `:real4`, and `:real8` Fortran unformatted record layouts readable by `Batsrus.jl` and `flekspy`.
- **Crustal Coefficient Reader (`read_crustal_coefficients`)**: Fast zero-overhead parser for BATSRUS `ModUserMars` / C++ FLEKS crustal spherical-harmonic tables returning `n_max × n_max` `(C, D)` matrices compatible with `MagnetostaticsCore.SphericalHarmonicField` and `LingXiaoPIC.CrustalField`.
- **Optional Package Extensions**: Heavy I/O and parallel backends live in `[weakdeps]` and activate on demand without bloating core precompilation:

| Extension | Trigger Package | Exported Functions |
|---|---|---|
| `LingXiaoIOJLD2Ext` | `JLD2` | `save_checkpoint`, `load_checkpoint` |
| `LingXiaoIOVTKExt` | `WriteVTK` | `write_vtk_rectilinear` |
| `LingXiaoIOReadVTKExt` | `ReadVTK` | `read_vtk_rectilinear` |
| `LingXiaoIOMPIExt` | `MPI` | `mpi_reduce_swmf_arrays!` |
| `LingXiaoIOAMReXExt` | `AMReX` | `write_amrex_plotfile`, `write_amrex_swmf_out` |

## Installation

Add `LingXiaoRegistry` (needed for `LingXiaoBase` and `LingXiaoIO`) and install `LingXiaoIO`:

```julia
using Pkg
Pkg.Registry.add(RegistrySpec(url = "https://github.com/henry2004y/LingXiaoRegistry.git"))
Pkg.add("LingXiaoIO")
```

Or for local development inside the `LingXiaoPlasma` workspace:

```julia
using Pkg
Pkg.develop(path = "/path/to/LingXiaoIO.jl")
```

## Quick Start

### 1. Scheduling & Callbacks

```julia
using LingXiaoBase
using LingXiaoIO

struct DemoSim <: LingXiaoBase.AbstractPlasmaSimulation
    step::Int
    time::Float64
end

cb_sum = SummaryCallback(s -> println("step = ", s.step, ", t = ", s.time); schedule = EventSchedule(; dn = 10))
cb_out = VTKCallback((s, prefix) -> println("write ", prefix, "_", s.step); prefix = "run", schedule = EventSchedule(; dt = 0.5))
callbacks = CallbackSet(cb_sum, cb_out)

sim = DemoSim(10, 0.5)
initialize_callbacks!(callbacks, sim)
run_callbacks!(callbacks, sim)
finalize_callbacks!(callbacks, sim)
```

### 2. Writing a 2D SWMF `.out` Snapshot

```julia
using LingXiaoIO

xs = 0.5:1.0:3.5
ys = 0.5:1.0:2.5
rho = [Float64(i + j) for i in 1:4, j in 1:3]

write_swmf_out(
    "out/snapshot.out",
    (xs, ys),
    ["rho" => rho];
    step = 10,
    time = 0.5,
    params = ["gamma" => 5 / 3],
    format = :real4,
)
```

## Documentation

Full guides, file format specifications, extension details, and the API reference are available in the [documentation](https://henry2004y.github.io/LingXiaoIO.jl/dev).

## Testing

Run the full unit, hygiene (`Aqua.jl` and `ExplicitImports.jl`), type-inference, `0 B` allocation regression, `Batsrus.jl` round-trip, and extension test suite:

```bash
julia --project=LingXiaoIO.jl -e 'using Pkg; Pkg.test()'
```

## License

`LingXiaoIO.jl` is licensed under the [MIT License](LICENSE).
