"""
    SummaryCallback(fn; schedule = EventSchedule(; dn = 10)) <: AbstractCallback

Periodic console/diagnostic summary callback invoking `fn(sim)` according to `schedule`.
"""
struct SummaryCallback{F} <: AbstractCallback
    fn::F
    schedule::EventSchedule
end

SummaryCallback(fn::F; schedule::EventSchedule = EventSchedule(; dn = 10)) where {F} =
    SummaryCallback{F}(fn, schedule)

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
        fn::F;
        prefix::AbstractString = "output",
        schedule::EventSchedule = EventSchedule(; dt = 1.0),
    ) where {F}
    return VTKCallback{F}(fn, String(prefix), schedule)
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
        fn::F;
        dir::AbstractString = "checkpoints",
        schedule::EventSchedule = EventSchedule(; dn = 100),
    ) where {F}
    return CheckpointCallback{F}(fn, String(dir), schedule)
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
        fn::F;
        prefix::AbstractString = "plt",
        schedule::EventSchedule = EventSchedule(; dn = 10),
    ) where {F}
    return PlotfileCallback{F}(fn, String(prefix), schedule)
end

@inline function (cb::SummaryCallback)(sim; force::Bool = false)
    if should_trigger!(cb.schedule, LingXiaoBase.simulation_step(sim), LingXiaoBase.simulation_time(sim); force = force)
        return cb.fn(sim)
    end
    return nothing
end

@inline function (cb::VTKCallback)(sim; force::Bool = false)
    if should_trigger!(cb.schedule, LingXiaoBase.simulation_step(sim), LingXiaoBase.simulation_time(sim); force = force)
        return cb.fn(sim, cb.prefix)
    end
    return nothing
end

@inline function (cb::CheckpointCallback)(sim; force::Bool = false)
    if should_trigger!(cb.schedule, LingXiaoBase.simulation_step(sim), LingXiaoBase.simulation_time(sim); force = force)
        return cb.fn(sim, cb.dir)
    end
    return nothing
end

@inline function (cb::PlotfileCallback)(sim; force::Bool = false)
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

@inline _initialize_callbacks!(::Tuple{}, sim) = nothing
@inline function _initialize_callbacks!(cbs::Tuple, sim)
    LingXiaoBase.initialize_callback!(first(cbs), sim)
    _initialize_callbacks!(Base.tail(cbs), sim)
    return nothing
end

@inline _run_callbacks!(::Tuple{}, sim, force::Bool) = nothing
@inline function _run_callbacks!(cbs::Tuple, sim, force::Bool)
    first(cbs)(sim; force = force)
    _run_callbacks!(Base.tail(cbs), sim, force)
    return nothing
end

@inline _finalize_callbacks!(::Tuple{}, sim) = nothing
@inline function _finalize_callbacks!(cbs::Tuple, sim)
    LingXiaoBase.finalize_callback!(first(cbs), sim)
    _finalize_callbacks!(Base.tail(cbs), sim)
    return nothing
end

@inline (cs::CallbackSet)(sim; force::Bool = false) = run_callbacks!(cs, sim; force = force)

@inline function initialize_callbacks!(cs::CallbackSet, sim)
    _initialize_callbacks!(cs.callbacks, sim)
    return nothing
end

@inline function run_callbacks!(cs::CallbackSet, sim; force::Bool = false)
    _run_callbacks!(cs.callbacks, sim, force)
    return nothing
end

@inline function finalize_callbacks!(cs::CallbackSet, sim)
    _finalize_callbacks!(cs.callbacks, sim)
    return nothing
end

"""
    save_checkpoint(filepath, data)

Save simulation state to `filepath` using `JLD2` via `LingXiaoIOJLD2Ext`.
"""
function save_checkpoint(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOJLD2Ext) === nothing &&
        error("JLD2 must be loaded (`using JLD2`) before calling `save_checkpoint`.")
    throw(MethodError(save_checkpoint, args))
end

"""
    load_checkpoint(filepath)

Load a `JLD2` checkpoint dictionary from `filepath` via `LingXiaoIOJLD2Ext`.
"""
function load_checkpoint(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOJLD2Ext) === nothing &&
        error("JLD2 must be loaded (`using JLD2`) before calling `load_checkpoint`.")
    throw(MethodError(load_checkpoint, args))
end

"""
    write_vtk_rectilinear(prefix, coords, fields; time = nothing)

Write a rectilinear VTK grid file via `WriteVTK` (`LingXiaoIOVTKExt`).
"""
function write_vtk_rectilinear(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOVTKExt) === nothing &&
        error("WriteVTK must be loaded (`using WriteVTK`) before calling `write_vtk_rectilinear`.")
    throw(MethodError(write_vtk_rectilinear, args))
end

"""
    read_vtk_rectilinear(filepath)

Open a VTK file via `ReadVTK` (`LingXiaoIOReadVTKExt`).
"""
function read_vtk_rectilinear(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOReadVTKExt) === nothing &&
        error("ReadVTK must be loaded (`using ReadVTK`) before calling `read_vtk_rectilinear`.")
    throw(MethodError(read_vtk_rectilinear, args))
end

"""
    mpi_reduce_swmf_arrays!(data_arrays; root = 0, comm = nothing)

Sum-reduce distributed field buffers to `root` using `MPI.Reduce!` via `LingXiaoIOMPIExt`.
"""
function mpi_reduce_swmf_arrays!(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOMPIExt) === nothing &&
        error("MPI must be loaded (`using MPI`) before calling `mpi_reduce_swmf_arrays!`.")
    throw(MethodError(mpi_reduce_swmf_arrays!, args))
end

"""
    write_amrex_plotfile(dirname, mf_or_mfs, geom_or_geoms; varnames, time = 0.0, step = 0, ref_ratios = Int[])

Write a single-level or multi-level AMReX plotfile via `LingXiaoIOAMReXExt`.
"""
function write_amrex_plotfile(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOAMReXExt) === nothing &&
        error("AMReX must be loaded (`using AMReX`) before calling `write_amrex_plotfile`.")
    throw(MethodError(write_amrex_plotfile, args))
end

"""
    write_amrex_swmf_out(filepath, mf, geom, varnames; step = 0, time = 0.0, format = :ascii, headline = "LingXiaoIO AMReX output")

Gather a distributed AMReX `MultiFab` across all MPI ranks with
`AMReX.parallel_reduce_sum_real_vec!` and write a SWMF `.out` file on the I/O rank.
"""
function write_amrex_swmf_out(args...; kwargs...)
    Base.get_extension(@__MODULE__, :LingXiaoIOAMReXExt) === nothing &&
        error("AMReX must be loaded (`using AMReX`) before calling `write_amrex_swmf_out`.")
    throw(MethodError(write_amrex_swmf_out, args))
end
