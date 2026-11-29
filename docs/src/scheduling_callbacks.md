```@meta
DocTestSetup = quote
    using LingXiaoBase, LingXiaoIO
end
```

# Scheduling & Callbacks

## Event Scheduling

[`EventSchedule`](@ref) tracks both step-interval (`dn`) and simulation-time (`dt`) output cadences:

- `dn > 0`: triggers whenever `step >= 0 && step % dn == 0` (including step `0`).
- `dt > 0`: triggers whenever `time + 1e-12 * dt >= sched.t_next` (default `t_next = Float64(dt)`).
- Setting `dn = 0` or `dt = 0.0` disables that trigger axis.

When triggered at or past `sched.t_next`, [`should_trigger!`](@ref) advances `sched.t_next` in $O(1)$ time even across large time jumps and handles non-finite times (`Inf`) safely without looping. Passing `force = true` triggers immediately while still advancing `t_next` if `time` has reached `t_next`.

```jldoctest sched_demo
julia> sched = EventSchedule(; dn = 5, dt = 0.5);

julia> should_trigger!(sched, 0, 0.0)   # step 0 triggers via dn = 5
true

julia> should_trigger!(sched, 1, 0.1)
false

julia> should_trigger!(sched, 2, 0.5)   # triggers via dt = 0.5; advances t_next to 1.0
true

julia> should_trigger!(sched, 3, 10.0)  # O(1) jump advances t_next past 10.0
true

julia> sched.t_next
10.5
```

## Concrete Callback Wrappers

`LingXiaoIO.jl` provides four concrete `LingXiaoBase.AbstractCallback` wrappers, each parametrized on the user callable `F` so no dynamic dispatch occurs during stepping:

| Callback Type | Callable Signature | Default Schedule |
|---|---|---|
| [`SummaryCallback`](@ref) | `fn(sim)` | `EventSchedule(; dn = 10)` |
| [`VTKCallback`](@ref) | `fn(sim, prefix)` | `EventSchedule(; dt = 1.0)` |
| [`CheckpointCallback`](@ref) | `fn(sim, dir)` | `EventSchedule(; dn = 100)` |
| [`PlotfileCallback`](@ref) | `fn(sim, prefix)` | `EventSchedule(; dn = 10)` |

Each wrapper extracts `LingXiaoBase.simulation_step(sim)` and `LingXiaoBase.simulation_time(sim)` and evaluates [`should_trigger!`](@ref) before invoking `fn`:

```jldoctest cb_wrappers
julia> struct StepSim <: LingXiaoBase.AbstractPlasmaSimulation
           step::Int
           time::Float64
       end

julia> hits = Symbol[];

julia> cb_sum = SummaryCallback(s -> push!(hits, :summary); schedule = EventSchedule(; dn = 2));

julia> cb_vtk = VTKCallback((s, p) -> push!(hits, Symbol(p)); prefix = "vtk", schedule = EventSchedule(; dn = 3));

julia> cb_ckpt = CheckpointCallback((s, d) -> push!(hits, Symbol(d)); dir = "ckpt", schedule = EventSchedule(; dn = 4));

julia> cb_plt = PlotfileCallback((s, p) -> push!(hits, Symbol(p)); prefix = "plt", schedule = EventSchedule(; dn = 6));

julia> cs = CallbackSet(cb_sum, cb_vtk, cb_ckpt, cb_plt);

julia> cs(StepSim(0, 0.0)); hits
4-element Vector{Symbol}:
 :summary
 :vtk
 :ckpt
 :plt

julia> empty!(hits); cs(StepSim(3, 1.0)); hits
1-element Vector{Symbol}:
 :vtk
```

## Callback Lifecycle & Nested `CallbackSet`

A [`CallbackSet`](@ref) bundles any combination of `LingXiaoBase.AbstractCallback` instances into a tuple and exposes three lifecycle entry points:

- [`initialize_callbacks!`](@ref)`(cs, sim)`: calls `LingXiaoBase.initialize_callback!(cb, sim)` on each member in order.
- [`run_callbacks!`](@ref)`(cs, sim; force = false)` (also callable as `cs(sim; force = false)`): runs each member in order.
- [`finalize_callbacks!`](@ref)`(cs, sim)`: calls `LingXiaoBase.finalize_callback!(cb, sim)` on each member in order.

`LingXiaoIO` also forwards `LingXiaoBase.initialize_callback!` and `LingXiaoBase.finalize_callback!` on `CallbackSet`, so nested `CallbackSet` hierarchies propagate lifecycle hooks automatically:

```jldoctest nested_cb
julia> struct CustomLifecycleCb <: LingXiaoBase.AbstractCallback
           events::Vector{Symbol}
       end

julia> LingXiaoBase.initialize_callback!(cb::CustomLifecycleCb, _) = (push!(cb.events, :init); nothing);

julia> LingXiaoBase.finalize_callback!(cb::CustomLifecycleCb, _) = (push!(cb.events, :finalize); nothing);

julia> (cb::CustomLifecycleCb)(_; force::Bool = false) = (push!(cb.events, :step); nothing);

julia> events = Symbol[];

julia> outer = CallbackSet(CallbackSet(CustomLifecycleCb(events)));

julia> initialize_callbacks!(outer, nothing);

julia> run_callbacks!(outer, nothing);

julia> finalize_callbacks!(outer, nothing);

julia> events
3-element Vector{Symbol}:
 :init
 :step
 :finalize
```
