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

"""
    initialize_callbacks!(cs::CallbackSet, sim)

Invoke `LingXiaoBase.initialize_callback!(cb, sim)` on each callback in `cs` in tuple
order before a time-stepping loop begins.
"""
@inline function initialize_callbacks!(cs::CallbackSet, sim)
    _initialize_callbacks!(cs.callbacks, sim)
    return nothing
end

"""
    run_callbacks!(cs::CallbackSet, sim; force::Bool = false)

Evaluate every callback in `cs` on `sim` in tuple order, triggering each callback whose
schedule fires (or all callbacks when `force == true`).
"""
@inline function run_callbacks!(cs::CallbackSet, sim; force::Bool = false)
    _run_callbacks!(cs.callbacks, sim, force)
    return nothing
end

"""
    finalize_callbacks!(cs::CallbackSet, sim)

Invoke `LingXiaoBase.finalize_callback!(cb, sim)` on each callback in `cs` in tuple order
after a time-stepping loop completes.
"""
@inline function finalize_callbacks!(cs::CallbackSet, sim)
    _finalize_callbacks!(cs.callbacks, sim)
    return nothing
end

@inline LingXiaoBase.initialize_callback!(cs::CallbackSet, sim) = initialize_callbacks!(cs, sim)
@inline LingXiaoBase.finalize_callback!(cs::CallbackSet, sim) = finalize_callbacks!(cs, sim)

"""
    LogWriter(filepath, fn; schedule = EventSchedule(; dn = 1), columns = String[], is_ioprocessor = true) <: AbstractCallback

Scheduled ASCII table diagnostic logger. On trigger, `fn(sim)` is invoked on all ranks
(allowing MPI reductions inside `fn`) and the returned row (`NamedTuple`, `Pair` vector,
or scalar tuple/vector paired with `columns`) is written on the I/O rank.
"""
mutable struct LogWriter{F} <: AbstractCallback
    filepath::String
    schedule::EventSchedule
    fn::F
    columns::Vector{String}
    header_written::Bool
    is_ioprocessor::Bool
end

function LogWriter(
        filepath::AbstractString,
        fn::F;
        schedule::EventSchedule = EventSchedule(; dn = 1),
        columns::AbstractVector{<:AbstractString} = String[],
        is_ioprocessor::Bool = true,
    ) where {F}
    cols = columns isa Vector{String} ? copy(columns) : String.(columns)
    return LogWriter{F}(String(filepath), schedule, fn, cols, false, is_ioprocessor)
end

@inline _write_log_val(io::IO, v::Integer) = @printf(io, "%d", Int(v))
@inline _write_log_val(io::IO, v::Real) = @printf(io, "%.10e", Float64(v))
@inline _write_log_val(io::IO, v) = print(io, v)

function _write_log_header!(io::IO, writer::LogWriter, row::NamedTuple)
    cols = isempty(writer.columns) ? String.(collect(keys(row))) : writer.columns
    println(io, join(cols, " "))
    return nothing
end

function _write_log_header!(io::IO, writer::LogWriter, row::AbstractVector{<:Pair})
    cols = isempty(writer.columns) ? [String(first(p)) for p in row] : writer.columns
    println(io, join(cols, " "))
    return nothing
end

function _write_log_header!(io::IO, writer::LogWriter, row)
    isempty(writer.columns) &&
        throw(ArgumentError("LogWriter requires `columns` when `fn(sim)` returns unnamed values of type $(typeof(row))"))
    println(io, join(writer.columns, " "))
    return nothing
end

function _write_log_values!(io::IO, row::NamedTuple)
    vals = values(row)
    for i in eachindex(vals)
        i > 1 && write(io, UInt8(' '))
        _write_log_val(io, vals[i])
    end
    write(io, UInt8('\n'))
    return nothing
end

function _write_log_values!(io::IO, row::AbstractVector{<:Pair})
    for i in eachindex(row)
        i > 1 && write(io, UInt8(' '))
        _write_log_val(io, last(row[i]))
    end
    write(io, UInt8('\n'))
    return nothing
end

function _write_log_values!(io::IO, row::Union{Tuple, AbstractVector})
    for i in eachindex(row)
        i > 1 && write(io, UInt8(' '))
        _write_log_val(io, row[i])
    end
    write(io, UInt8('\n'))
    return nothing
end

"""
    write_log!(writer::LogWriter, sim; force::Bool = false, is_ioprocessor::Bool = writer.is_ioprocessor) -> Bool

Evaluate `writer.schedule` on all ranks; when triggered, compute `writer.fn(sim)` on all
ranks and append a formatted row to `writer.filepath` when `is_ioprocessor` is `true`.
"""
function write_log!(
        writer::LogWriter,
        sim;
        force::Bool = false,
        is_ioprocessor::Bool = writer.is_ioprocessor,
    )::Bool
    should_trigger!(
        writer.schedule,
        LingXiaoBase.simulation_step(sim),
        LingXiaoBase.simulation_time(sim);
        force = force,
    ) || return false

    row = writer.fn(sim)
    if is_ioprocessor
        mkpath(dirname(abspath(writer.filepath)))
        mode = writer.header_written ? "a" : "w"
        open(writer.filepath, mode) do io
            if !writer.header_written
                _write_log_header!(io, writer, row)
            end
            _write_log_values!(io, row)
        end
    end
    writer.header_written = true
    return true
end

@inline function (w::LogWriter)(sim; force::Bool = false)
    write_log!(w, sim; force = force)
    return nothing
end

"""
    SimulationController(callbacks::CallbackSet)
    SimulationController(callbacks::AbstractCallback...)

Unified output, checkpoint, and diagnostic orchestrator wrapping a heterogeneous tuple-typed
[`CallbackSet`](@ref) and invoked via [`process_outputs!`](@ref) without dynamic dispatch.
"""
struct SimulationController{C <: CallbackSet} <: AbstractCallback
    callbacks::C
end

SimulationController(callbacks::AbstractCallback...) = SimulationController(CallbackSet(callbacks...))

@inline (ctrl::SimulationController)(sim; force::Bool = false) = run_callbacks!(ctrl.callbacks, sim; force = force)
@inline initialize_callbacks!(ctrl::SimulationController, sim) = initialize_callbacks!(ctrl.callbacks, sim)
@inline finalize_callbacks!(ctrl::SimulationController, sim) = finalize_callbacks!(ctrl.callbacks, sim)
@inline LingXiaoBase.initialize_callback!(ctrl::SimulationController, sim) = initialize_callbacks!(ctrl.callbacks, sim)
@inline LingXiaoBase.finalize_callback!(ctrl::SimulationController, sim) = finalize_callbacks!(ctrl.callbacks, sim)

"""
    process_outputs!(ctrl::Union{SimulationController, CallbackSet}, sim; force::Bool = false)

Evaluate all scheduled output, checkpoint, and log callbacks on `sim`.
"""
@inline process_outputs!(ctrl::SimulationController, sim; force::Bool = false) =
    run_callbacks!(ctrl.callbacks, sim; force = force)
@inline process_outputs!(cs::CallbackSet, sim; force::Bool = false) =
    run_callbacks!(cs, sim; force = force)
