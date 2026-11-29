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
