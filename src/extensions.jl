"""
    save_checkpoint(filepath, data::AbstractDict{<:AbstractString}) -> String
    save_checkpoint(filepath, pairs::Pair...) -> String

Save simulation state to `filepath` in JLD2 format via `LingXiaoIOJLD2Ext` (requires
`using JLD2`). Parent directories are created automatically if needed, and `String(filepath)`
is returned.
"""
function save_checkpoint(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOJLD2Ext) === nothing &&
        error("JLD2 must be loaded (`using JLD2`) before calling `save_checkpoint`.")
    throw(MethodError(save_checkpoint, args))
end

"""
    load_checkpoint(filepath) -> Dict{String, Any}

Load a JLD2 checkpoint dictionary from `filepath` via `LingXiaoIOJLD2Ext` (requires
`using JLD2`).
"""
function load_checkpoint(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOJLD2Ext) === nothing &&
        error("JLD2 must be loaded (`using JLD2`) before calling `load_checkpoint`.")
    throw(MethodError(load_checkpoint, args))
end

"""
    write_vtk_rectilinear(prefix, coords, fields; time = nothing)

Write a rectilinear VTK grid file (`.vtr`) at `prefix` from coordinate vectors `coords`
and name-array pairs `fields` via `LingXiaoIOVTKExt` (requires `using WriteVTK`). Parent
directories are created automatically, an optional scalar `time` field is attached when
provided, and the list of written file paths is returned.
"""
function write_vtk_rectilinear(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOVTKExt) === nothing &&
        error("WriteVTK must be loaded (`using WriteVTK`) before calling `write_vtk_rectilinear`.")
    throw(MethodError(write_vtk_rectilinear, args))
end

"""
    write_pvtr_rectilinear(prefix, coords, fields; part, extents, ismain = (part == 1), time = nothing)

Write a parallel rectilinear VTK piece (`.vtr`) and optional main `.pvtr` descriptor via
`LingXiaoIOVTKExt` (requires `using WriteVTK`). Parent directories are created automatically.
"""
function write_pvtr_rectilinear(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOVTKExt) === nothing &&
        error("WriteVTK must be loaded (`using WriteVTK`) before calling `write_pvtr_rectilinear`.")
    throw(MethodError(write_pvtr_rectilinear, args))
end

"""
    paraview_collection(f, pvd_path; append = false)
    paraview_collection(pvd_path; append = false)

Create or open a ParaView `.pvd` time-series collection file via `LingXiaoIOVTKExt`
(requires `using WriteVTK`). Parent directories are created automatically.
"""
function paraview_collection(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOVTKExt) === nothing &&
        error("WriteVTK must be loaded (`using WriteVTK`) before calling `paraview_collection`.")
    throw(MethodError(paraview_collection, args))
end

"""
    read_vtk_rectilinear(filepath) -> ReadVTK.VTKFile

Open a VTK XML file at `filepath` via `ReadVTK.VTKFile(String(filepath))` using
`LingXiaoIOReadVTKExt` (requires `using ReadVTK`) and return the `ReadVTK.VTKFile` handle.
"""
function read_vtk_rectilinear(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOReadVTKExt) === nothing &&
        error("ReadVTK must be loaded (`using ReadVTK`) before calling `read_vtk_rectilinear`.")
    throw(MethodError(read_vtk_rectilinear, args))
end

"""
    mpi_reduce_swmf_arrays!(data_arrays; root = 0, comm = nothing)

Perform an in-place sum reduction (`MPI.Reduce!(arr, +, comm; root = root)`) over each
array in `data_arrays` onto rank `root` using `LingXiaoIOMPIExt` (requires `using MPI`).
When `comm === nothing`, `MPI.COMM_WORLD` is used. Unlike `LingXiaoBase.global_reduce!`,
which performs an all-reduce across all ranks, only rank `root` receives the reduced sum
(suitable for single-rank SWMF `.out` snapshots).
"""
function mpi_reduce_swmf_arrays!(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOMPIExt) === nothing &&
        error("MPI must be loaded (`using MPI`) before calling `mpi_reduce_swmf_arrays!`.")
    throw(MethodError(mpi_reduce_swmf_arrays!, args))
end

"""
    write_amrex_plotfile(
        outdir,
        mf,
        geom;
        varnames = String[],
        time = 0.0,
        step = 0,
        ref_ratios = Int[],
    )
    write_amrex_plotfile(
        outdir,
        mfs,
        geoms;
        varnames = String[],
        time = 0.0,
        step = 0,
        ref_ratios = Int[],
    )

Write a single-level or multi-level AMReX plotfile to `outdir` via `LingXiaoIOAMReXExt`
(requires `using AMReX`). For multi-level inputs, `ref_ratios` defaults to `(2, 2, 2)` when
empty; otherwise each scalar ratio `r` is expanded to the isotropic tuple `(r, r, r)`.
"""
function write_amrex_plotfile(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOAMReXExt) === nothing &&
        error("AMReX must be loaded (`using AMReX`) before calling `write_amrex_plotfile`.")
    throw(MethodError(write_amrex_plotfile, args))
end

"""
    write_amrex_swmf_out(
        filepath,
        mf,
        geom,
        varnames;
        step = 0,
        time = 0.0,
        active_dims = 3,
        format = :ascii,
        headline = "LingXiaoIO AMReX output",
    ) -> String

Gather a distributed AMReX `MultiFab` across all MPI ranks with
`AMReX.parallel_reduce_sum_real_vec!` and write a `1`D, `2`D, or `3`D (`active_dims`)
SWMF `.out` snapshot on the I/O rank via [`write_swmf_out`](@ref). Supported `format`
values are `:ascii`, `:real4`, and `:real8`. Returns `String(filepath)`.
"""
function write_amrex_swmf_out(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOAMReXExt) === nothing &&
        error("AMReX must be loaded (`using AMReX`) before calling `write_amrex_swmf_out`.")
    throw(MethodError(write_amrex_swmf_out, args))
end

"""
    write_amrex_plotfile_hdf5(
        outdir,
        mf,
        geom;
        varnames = String[],
        time = 0.0,
        step = 0,
        ref_ratios = Int[],
        compression = "None@0",
    )
    write_amrex_plotfile_hdf5(
        outdir,
        mfs,
        geoms;
        varnames = String[],
        time = 0.0,
        step = 0,
        ref_ratios = Int[],
        compression = "None@0",
    )

Write a single-level or multi-level HDF5-backed AMReX plotfile via `LingXiaoIOAMReXExt`
(requires `using AMReX`).
"""
function write_amrex_plotfile_hdf5(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOAMReXExt) === nothing &&
        error("AMReX must be loaded (`using AMReX`) before calling `write_amrex_plotfile_hdf5`.")
    throw(MethodError(write_amrex_plotfile_hdf5, args))
end

"""
    save_amr_hierarchy(dir, amr; n_levels = nothing) -> String

Serialize the `BoxArray` geometry hierarchy of an `AMReX.JlAmrCore` to `joinpath(dir, "AMRHierarchy")`
on the I/O processor in a rank-independent text format via `LingXiaoIOAMReXExt` (requires `using AMReX`).
"""
function save_amr_hierarchy(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOAMReXExt) === nothing &&
        error("AMReX must be loaded (`using AMReX`) before calling `save_amr_hierarchy`.")
    throw(MethodError(save_amr_hierarchy, args))
end

"""
    restore_amr_hierarchy!(amr, dir) -> Int

Read `joinpath(dir, "AMRHierarchy")` and rebuild each level's `BoxArray`, fresh
`DistributionMapping` for the active MPI communicator, and `finest_level` on `amr` via
`LingXiaoIOAMReXExt` (requires `using AMReX`). Enables rank-independent checkpoint restarts
across different MPI process counts. Returns the restored number of AMR levels.
"""
function restore_amr_hierarchy!(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOAMReXExt) === nothing &&
        error("AMReX must be loaded (`using AMReX`) before calling `restore_amr_hierarchy!`.")
    throw(MethodError(restore_amr_hierarchy!, args))
end

"""
    write_level_mfs!(dir, mfs, name) -> String
    write_level_mfs!(dir, mf, name; lev = 0) -> String

Write per-level `AMReX.JlMultiFab` data to `joinpath(dir, "Level_\$(lev)", name)` using
`AMReX.vismf_write` via `LingXiaoIOAMReXExt` (requires `using AMReX`).
"""
function write_level_mfs!(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOAMReXExt) === nothing &&
        error("AMReX must be loaded (`using AMReX`) before calling `write_level_mfs!`.")
    throw(MethodError(write_level_mfs!, args))
end

"""
    read_level_mfs!(mfs, dir, name)
    read_level_mfs!(mf, dir, name; lev = 0)

Read per-level `AMReX.JlMultiFab` data from `joinpath(dir, "Level_\$(lev)", name)` using
`AMReX.vismf_read!` via `LingXiaoIOAMReXExt` (requires `using AMReX`).
"""
function read_level_mfs!(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOAMReXExt) === nothing &&
        error("AMReX must be loaded (`using AMReX`) before calling `read_level_mfs!`.")
    throw(MethodError(read_level_mfs!, args))
end
