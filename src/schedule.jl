"""
    EventSchedule(; dn = 0, dt = 0.0, t_next = nothing, t_start = -Inf, t_end = Inf, next_step = nothing)

Cadence descriptor triggering output or diagnostic actions every `dn > 0` steps and/or
every `dt > 0` time units within `[t_start, t_end]`. Non-positive `dn <= 0` or `dt <= 0`
values disable the corresponding trigger criterion.
"""
mutable struct EventSchedule
    const dn::Int
    const dt::Float64
    const t_start::Float64
    const t_end::Float64
    t_next::Float64
    count::Int
    last_step::Int
    next_step::Int
    last_time::Float64
end

function EventSchedule(;
        dn::Integer = 0,
        dt::Real = 0.0,
        t_next::Union{Nothing, Real} = nothing,
        t_start::Real = -Inf,
        t_end::Real = Inf,
        next_step::Union{Nothing, Integer} = nothing,
    )
    dn_val = dn <= 0 ? 0 : Int(dn)
    dt_val = dt <= 0 ? 0.0 : Float64(dt)
    ts = Float64(t_start)
    te = Float64(t_end)
    tn = if t_next === nothing
        dt_val > 0.0 ? (isfinite(ts) ? ts : dt_val) : 0.0
    else
        Float64(t_next)
    end
    ns = next_step === nothing ? (dn_val > 0 ? 0 : typemax(Int)) : Int(next_step)
    return EventSchedule(dn_val, dt_val, ts, te, tn, 0, -1, ns, -Inf)
end

"""
    next_event_time(sched::EventSchedule, t::Real = -Inf) -> Float64

Return the next scheduled simulation trigger time at or after `t` within `sched.t_end`, or
`Inf` when time-based triggering (`dt > 0`) is inactive or exhausted.
"""
@inline function next_event_time(sched::EventSchedule, t::Real = -Inf)::Float64
    dt = sched.dt
    dt <= 0.0 && return Inf
    tol = 1.0e-12 * dt
    tn = sched.t_next
    tf = Float64(t)
    if isfinite(tf) && tn < tf - tol
        q = (tf - tol - tn) / dt
        if q < 9.0e18
            k = floor(Int, q) + 1
            tn += k * dt
        else
            tn = tf + dt
        end
    end
    return tn <= sched.t_end + tol ? tn : Inf
end

"""
    should_trigger!(sched::EventSchedule, step::Integer, time::Real; force::Bool = false) -> Bool

Return `true` if `sched` fires at `(step, time)` (or if `force == true`), advancing
`sched.t_next`, `sched.next_step`, `sched.count`, `sched.last_step`, and `sched.last_time`.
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
    st = Int(step)

    if !force && (t < sched.t_start - tol || t > sched.t_end + tol)
        return false
    end

    triggered = force
    step_hit = false
    if !triggered && dn > 0 && st >= 0 && (st % dn == 0)
        triggered = true
        step_hit = true
    end
    if dt > 0.0 && t + tol >= sched.t_next
        triggered = true
    end
    if triggered
        sched.count += 1
        sched.last_step = st
        sched.last_time = t
        if dn > 0 && (step_hit || (st >= 0 && (st % dn == 0)))
            sched.next_step = st + dn
        elseif dn > 0 && sched.next_step <= st
            q_s = fld(st - sched.next_step, dn) + 1
            sched.next_step += q_s * dn
        end
        if dt > 0.0 && sched.t_next <= t + tol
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
    end
    return triggered
end
