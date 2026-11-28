"""
    EventSchedule

Cadence descriptor triggering output or diagnostic actions every `dn > 0` steps and/or
every `dt > 0` time units.
"""
mutable struct EventSchedule
    const dn::Int
    const dt::Float64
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
@inline function should_trigger!(
        sched::EventSchedule,
        step::Integer,
        time::Real;
        force::Bool = false,
    )
    dn = sched.dn
    dt = sched.dt
    tol = 1.0e-12 * dt
    t = Float64(time)

    triggered = force
    if !triggered && dn > 0 && step >= 0 && (step % dn == 0)
        triggered = true
    end
    if dt > 0 && t + tol >= sched.t_next
        triggered = true
    end
    if triggered && dt > 0 && sched.t_next <= t + tol
        sched.t_next += dt
        if sched.t_next <= t + tol
            if isfinite(t)
                q = (t + tol - sched.t_next) / dt
                if q < 9.0e18
                    k = floor(Int, q) + 1
                    sched.t_next += k * dt
                else
                    sched.t_next = t + dt
                end
            else
                sched.t_next = t
            end
        end
    end
    return triggered
end
