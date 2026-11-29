# Getting Started

## Design & Package Scope

`LingXiaoIO.jl` separates general simulation cadence/I/O utilities from heavy storage and MPI backends:

- **Core module (`src/`)**: depends only on `LingXiaoBase`, `PrecompileTools`, and `Printf`. It provides:
  - Step/time event scheduling (`EventSchedule`, `should_trigger!`).
  - Zero-allocation callback wrappers and lifecycle orchestration (`SummaryCallback`, `VTKCallback`, `CheckpointCallback`, `PlotfileCallback`, `CallbackSet`, `initialize_callbacks!`, `run_callbacks!`, `finalize_callbacks!`).
  - 1D/2D/3D SWMF/BATSRUS `.out` snapshot writer (`write_swmf_out`).
  - BATSRUS `ModUserMars` crustal spherical-harmonic table reader (`read_crustal_coefficients`).
- **Weak-dependency extensions (`ext/`)**: `JLD2`, `WriteVTK`, `ReadVTK`, `MPI`, and `AMReX` are registered under `[weakdeps]` and loaded only when the user environment imports those packages.

## Installation

`LingXiaoIO.jl` requires Julia `1.11` or newer and depends on `LingXiaoBase`, which is distributed through `LingXiaoRegistry`:

```julia
using Pkg
Pkg.Registry.add(RegistrySpec(url = "https://github.com/henry2004y/LingXiaoRegistry.git"))
Pkg.add("LingXiaoIO")
```

For local workspace development inside `LingXiaoPlasma`:

```julia
using Pkg
Pkg.develop(path = "/path/to/LingXiaoIO.jl")
```

To use optional extensions, install and import the corresponding backend package in your project (for example `using JLD2` for checkpoints, `using WriteVTK` for `.vtr` output, `using ReadVTK` for reading VTK XML files, `using MPI` for root-only array reduction, or `using AMReX` for AMReX plotfiles and distributed SWMF `.out` snapshots).

## End-to-End Core Workflow

The core module lets any `LingXiaoBase.AbstractPlasmaSimulation` subtype schedule outputs and write SWMF `.out` snapshots with zero extra packages:

```jldoctest getting_started
julia> using LingXiaoBase, LingXiaoIO

julia> struct SimpleSim <: LingXiaoBase.AbstractPlasmaSimulation
           step::Int
           time::Float64
       end

julia> mktempdir() do dir
           xs = 0.5:1.0:3.5
           rho = Float64[1, 2, 3, 4]
           out_cb = VTKCallback(
               (sim, prefix) -> write_swmf_out(
                   joinpath(dir, "$(prefix)_$(sim.step).out"),
                   (xs,),
                   ["rho" => rho];
                   step = sim.step,
                   time = sim.time,
                   format = :ascii,
               );
               prefix = "snap",
               schedule = EventSchedule(; dn = 2),
           )
           cs = CallbackSet(out_cb)
           run_callbacks!(cs, SimpleSim(2, 0.4))
           isfile(joinpath(dir, "snap_2.out"))
       end
true
```

## Performance Invariants

- `should_trigger!` is `@inline`, `@inferred`, and allocates `0 B` on the heap.
- `CallbackSet` stores callbacks in a concrete `Tuple` and recurses with `first`/`Base.tail`, avoiding heterogeneous `Vector{AbstractCallback}` boxing so non-triggering `run_callbacks!(cs, sim)` calls allocate `0 B`.
- `write_swmf_out` preformats 1D/2D/3D coordinate axes once per call and streams rows or binary records through reusable buffers, supporting contiguous `Array`s, `AbstractRange` coordinates, and strided `SubArray` slices without full-grid temporary copies.
