# Optional Extensions

`LingXiaoIO.jl` keeps backend storage and parallel libraries in `[weakdeps]` so users only pay for the formats and runtimes they load. Each extension function is exported by `LingXiaoIO`; calling it without first loading its trigger package raises a clear error telling you which `using <Package>` is required.

| Extension | Trigger Package | Exported Functions |
|---|---|---|
| `LingXiaoIOJLD2Ext` | `JLD2` | [`save_checkpoint`](@ref), [`load_checkpoint`](@ref) |
| `LingXiaoIOVTKExt` | `WriteVTK` | [`write_vtk_rectilinear`](@ref) |
| `LingXiaoIOReadVTKExt` | `ReadVTK` | [`read_vtk_rectilinear`](@ref) |
| `LingXiaoIOMPIExt` | `MPI` | [`mpi_reduce_swmf_arrays!`](@ref) |
| `LingXiaoIOAMReXExt` | `AMReX` | [`write_amrex_plotfile`](@ref), [`write_amrex_swmf_out`](@ref) |

## JLD2 Checkpoints (`LingXiaoIOJLD2Ext`)

Load `JLD2` to enable [`save_checkpoint`](@ref) and [`load_checkpoint`](@ref):

```julia
using JLD2
using LingXiaoIO

save_checkpoint("checkpoints/ckpt_0010.jld2", "step" => 10, "time" => 0.5, "rho" => rho)
# Or pass an AbstractDict{<:AbstractString}:
save_checkpoint("checkpoints/ckpt_0010.jld2", Dict("step" => 10, "time" => 0.5))

state = load_checkpoint("checkpoints/ckpt_0010.jld2")  # Dict{String, Any}
```

Parent directories are created automatically before writing.

## Rectilinear VTK I/O (`LingXiaoIOVTKExt` & `LingXiaoIOReadVTKExt`)

Load `WriteVTK` to write rectilinear `.vtr` grids via [`write_vtk_rectilinear`](@ref), and load `ReadVTK` to open VTK XML files via [`read_vtk_rectilinear`](@ref):

```julia
using LingXiaoIO
using ReadVTK
using WriteVTK

xs = 0.0:1.0:3.0
ys = 0.0:1.0:2.0
rho = [Float64(i + j) for i in 1:4, j in 1:3]

outfiles = write_vtk_rectilinear("vtk/grid2d", (xs, ys), ["rho" => rho]; time = 1.5)
vtr_path = only(filter(f -> endswith(f, ".vtr"), outfiles))

vtk = read_vtk_rectilinear(vtr_path)  # returns ReadVTK.VTKFile
```

`read_vtk_rectilinear` is a thin wrapper around `ReadVTK.VTKFile(String(filepath))` and returns the `ReadVTK.VTKFile` handle directly so callers can inspect point data, cell data, or coordinates with `ReadVTK` accessors.

## MPI Reduction (`LingXiaoIOMPIExt`)

Load `MPI` to enable [`mpi_reduce_swmf_arrays!`](@ref):

```julia
using LingXiaoIO
using MPI

MPI.Init()
bufs = [local_rho, local_p]
mpi_reduce_swmf_arrays!(bufs; root = 0, comm = MPI.COMM_WORLD)
```

`mpi_reduce_swmf_arrays!` runs `MPI.Reduce!(arr, +, comm; root = root)` in-place for every buffer in `data_arrays`. Unlike `LingXiaoBase.global_reduce!` (which performs an all-reduce across all ranks), only rank `root` receives the reduced sum—matching the pattern needed before rank `root` writes a single SWMF `.out` snapshot.

## AMReX Plotfiles & Distributed SWMF `.out` (`LingXiaoIOAMReXExt`)

Load `AMReX` to enable [`write_amrex_plotfile`](@ref) and [`write_amrex_swmf_out`](@ref):

```julia
using AMReX
using LingXiaoIO

# Single-level or multi-level AMReX plotfile
write_amrex_plotfile("output/plt00010", mf, geom; varnames = ["rho", "p"], time = 0.25, step = 10)
write_amrex_plotfile(
    "output/plt_ml",
    mfs,
    geoms;
    varnames = ["rho", "p"],
    time = 0.25,
    step = [10, 20],
    ref_ratios = [2],
)

# Gather distributed MultiFab across MPI ranks and write 1D/2D/3D SWMF .out on I/O rank
write_amrex_swmf_out(
    "output/box2d.out",
    mf,
    geom,
    ["rho", "p"];
    step = 10,
    time = 0.25,
    active_dims = 2,
    format = :ascii,
)
```

For multi-level `write_amrex_plotfile`, empty `ref_ratios` defaults to `(2, 2, 2)`, and non-empty scalar entries `r` expand to isotropic `(r, r, r)` refinement ratios. `write_amrex_swmf_out` reduces the distributed `MultiFab` with `AMReX.parallel_reduce_sum_real_vec!` and writes the 1D, 2D, or 3D (`active_dims`) snapshot only on `AMReX.parallel_ioprocessor()`.
