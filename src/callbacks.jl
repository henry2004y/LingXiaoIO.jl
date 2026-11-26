"""
    SummaryCallback(fn; schedule = EventSchedule(; dn = 10)) <: AbstractCallback

Periodic console/diagnostic summary callback invoking `fn(sim)` according to `schedule`.
"""
struct SummaryCallback{F} <: AbstractCallback
    fn::F
    schedule::EventSchedule
end

SummaryCallback(fn; schedule::EventSchedule = EventSchedule(; dn = 10)) =
    SummaryCallback{typeof(fn)}(fn, schedule)

"""
    VTKCallback(fn; prefix = "output", schedule = EventSchedule(; dt = 1.0)) <: AbstractCallback

Periodic VTK output callback invoking `fn(sim, prefix)` according to `schedule`.
"""
struct VTKCallback{F} <: AbstractCallback
    fn::F
    prefix::String
    schedule::EventSchedule
end

function VTKCallback(
        fn;
        prefix::AbstractString = "output",
        schedule::EventSchedule = EventSchedule(; dt = 1.0),
    )
    return VTKCallback{typeof(fn)}(fn, String(prefix), schedule)
end

"""
    CheckpointCallback(fn; dir = "checkpoints", schedule = EventSchedule(; dn = 100)) <: AbstractCallback

Periodic restart-checkpoint callback invoking `fn(sim, dir)` according to `schedule`.
"""
struct CheckpointCallback{F} <: AbstractCallback
    fn::F
    dir::String
    schedule::EventSchedule
end

function CheckpointCallback(
        fn;
        dir::AbstractString = "checkpoints",
        schedule::EventSchedule = EventSchedule(; dn = 100),
    )
    return CheckpointCallback{typeof(fn)}(fn, String(dir), schedule)
end

"""
    PlotfileCallback(fn; prefix = "plt", schedule = EventSchedule(; dn = 10)) <: AbstractCallback

Periodic AMReX plotfile callback invoking `fn(sim, prefix)` according to `schedule`.
"""
struct PlotfileCallback{F} <: AbstractCallback
    fn::F
    prefix::String
    schedule::EventSchedule
end

function PlotfileCallback(
        fn;
        prefix::AbstractString = "plt",
        schedule::EventSchedule = EventSchedule(; dn = 10),
    )
    return PlotfileCallback{typeof(fn)}(fn, String(prefix), schedule)
end

function (cb::SummaryCallback)(sim; force::Bool = false)
    if should_trigger!(cb.schedule, LingXiaoBase.simulation_step(sim), LingXiaoBase.simulation_time(sim); force = force)
        return cb.fn(sim)
    end
    return nothing
end

function (cb::VTKCallback)(sim; force::Bool = false)
    if should_trigger!(cb.schedule, LingXiaoBase.simulation_step(sim), LingXiaoBase.simulation_time(sim); force = force)
        return cb.fn(sim, cb.prefix)
    end
    return nothing
end

function (cb::CheckpointCallback)(sim; force::Bool = false)
    if should_trigger!(cb.schedule, LingXiaoBase.simulation_step(sim), LingXiaoBase.simulation_time(sim); force = force)
        return cb.fn(sim, cb.dir)
    end
    return nothing
end

function (cb::PlotfileCallback)(sim; force::Bool = false)
    if should_trigger!(cb.schedule, LingXiaoBase.simulation_step(sim), LingXiaoBase.simulation_time(sim); force = force)
        return cb.fn(sim, cb.prefix)
    end
    return nothing
end

"""
    CallbackSet(callbacks...)

Ordered container bundling multiple `AbstractCallback` instances invoked uniformly during
simulation initialization, stepping, and finalization.
"""
struct CallbackSet{T <: Tuple} <: AbstractCallback
    callbacks::T
end

CallbackSet(callbacks::AbstractCallback...) = CallbackSet(callbacks)

function initialize_callbacks!(cs::CallbackSet, sim)
    for cb in cs.callbacks
        LingXiaoBase.initialize_callback!(cb, sim)
    end
    return nothing
end

function run_callbacks!(cs::CallbackSet, sim; force::Bool = false)
    for cb in cs.callbacks
        cb(sim; force = force)
    end
    return nothing
end

function finalize_callbacks!(cs::CallbackSet, sim)
    for cb in cs.callbacks
        LingXiaoBase.finalize_callback!(cb, sim)
    end
    return nothing
end

"""
    save_checkpoint(filepath, data)

Save simulation state to `filepath` using `JLD2` via `LingXiaoIOJLD2Ext`.
"""
function save_checkpoint(args...; kwargs...)
    ext = Base.get_extension(@__MODULE__, :LingXiaoIOJLD2Ext)
    ext === nothing && error("JLD2 must be loaded (`using JLD2`) before calling `save_checkpoint`.")
    return ext._save_checkpoint(args...; kwargs...)
end

"""
    load_checkpoint(filepath)

Load a `JLD2` checkpoint dictionary from `filepath` via `LingXiaoIOJLD2Ext`.
"""
function load_checkpoint(args...; kwargs...)
    ext = Base.get_extension(@__MODULE__, :LingXiaoIOJLD2Ext)
    ext === nothing && error("JLD2 must be loaded (`using JLD2`) before calling `load_checkpoint`.")
    return ext._load_checkpoint(args...; kwargs...)
end

"""
    write_vtk_rectilinear(prefix, coords, fields; time = nothing)

Write a rectilinear VTK grid file via `WriteVTK` (`LingXiaoIOVTKExt`).
"""
function write_vtk_rectilinear(args...; kwargs...)
    ext = Base.get_extension(@__MODULE__, :LingXiaoIOVTKExt)
    ext === nothing && error("WriteVTK must be loaded (`using WriteVTK`) before calling `write_vtk_rectilinear`.")
    return ext._write_vtk_rectilinear(args...; kwargs...)
end

"""
    read_vtk_rectilinear(filepath)

Open a VTK file via `ReadVTK` (`LingXiaoIOReadVTKExt`).
"""
function read_vtk_rectilinear(args...; kwargs...)
    ext = Base.get_extension(@__MODULE__, :LingXiaoIOReadVTKExt)
    ext === nothing && error("ReadVTK must be loaded (`using ReadVTK`) before calling `read_vtk_rectilinear`.")
    return ext._read_vtk_rectilinear(args...; kwargs...)
end

"""
    mpi_reduce_swmf_arrays!(data_arrays; root = 0, comm = nothing)

Sum-reduce distributed field buffers to `root` using `MPI.Reduce!` via `LingXiaoIOMPIExt`.
"""
function mpi_reduce_swmf_arrays!(args...; kwargs...)
    ext = Base.get_extension(@__MODULE__, :LingXiaoIOMPIExt)
    ext === nothing && error("MPI must be loaded (`using MPI`) before calling `mpi_reduce_swmf_arrays!`.")
    return ext._mpi_reduce_swmf_arrays!(args...; kwargs...)
end

"""
    write_amrex_plotfile(dirname, mf_or_mfs, geom_or_geoms; varnames, time = 0.0, step = 0, ref_ratios = Int[])

Write a single-level or multi-level AMReX plotfile via `LingXiaoIOAMReXExt`.
"""
function write_amrex_plotfile(args...; kwargs...)
    ext = Base.get_extension(@__MODULE__, :LingXiaoIOAMReXExt)
    ext === nothing && error("AMReX must be loaded (`using AMReX`) before calling `write_amrex_plotfile`.")
    return ext._write_amrex_plotfile(args...; kwargs...)
end

"""
    write_amrex_swmf_out(filepath, mf, geom, varnames; step = 0, time = 0.0, format = :ascii, headline = "LingXiaoIO AMReX output")

Gather a distributed AMReX `MultiFab` across all MPI ranks with
`AMReX.parallel_reduce_sum_real_vec!` and write a SWMF `.out` file on the I/O rank.
"""
function write_amrex_swmf_out(args...; kwargs...)
    ext = Base.get_extension(@__MODULE__, :LingXiaoIOAMReXExt)
    ext === nothing && error("AMReX must be loaded (`using AMReX`) before calling `write_amrex_swmf_out`.")
    return ext._write_amrex_swmf_out(args...; kwargs...)
end
