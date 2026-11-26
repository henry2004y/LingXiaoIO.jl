"""
    EventSchedule

Cadence descriptor triggering output or diagnostic actions every `dn > 0` steps and/or
every `dt > 0` time units.
"""
mutable struct EventSchedule
    dn::Int
    dt::Float64
    t_next::Float64
end

function EventSchedule(; dn::Integer = 0, dt::Real = 0.0, t_next::Real = Float64(dt))
    dn >= 0 || throw(ArgumentError("dn must be non-negative (got $dn)"))
    dt >= 0 || throw(ArgumentError("dt must be non-negative (got $dt)"))
    return EventSchedule(Int(dn), Float64(dt), Float64(t_next))
end

"""
    should_trigger!(sched::EventSchedule, step::Integer, time::Real; force::Bool = false) -> Bool

Return `true` if `sched` fires at `(step, time)` (or if `force == true`), advancing
`sched.t_next` when triggered by simulation time `dt > 0`.
"""
function should_trigger!(
        sched::EventSchedule,
        step::Integer,
        time::Real;
        force::Bool = false,
    )
    triggered = force
    if !triggered && sched.dn > 0 && step >= 0 && (step % sched.dn == 0)
        triggered = true
    end
    t = Float64(time)
    if sched.dt > 0 && t + 1.0e-12 * sched.dt >= sched.t_next
        triggered = true
    end
    if triggered && sched.dt > 0
        while sched.t_next <= t + 1.0e-12 * sched.dt
            sched.t_next += sched.dt
        end
    end
    return triggered
end
