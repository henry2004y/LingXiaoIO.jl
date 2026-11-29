```@raw html
---
layout: home

hero:
  name: "LingXiaoIO.jl"
  text: "Simulation I/O & Scheduling"
  tagline: "Zero-allocation event scheduling, diagnostic and output callbacks, SWMF/BATSRUS .out writers, crustal harmonic readers, and optional JLD2/VTK/MPI/AMReX extensions."
  actions:
    - theme: brand
      text: Getting Started
      link: /getting_started
    - theme: alt
      text: Scheduling & Callbacks
      link: /scheduling_callbacks
    - theme: alt
      text: SWMF .out Format
      link: /swmf_out
    - theme: alt
      text: API Reference
      link: /api

features:
  - title: Zero-Allocation Scheduling & Callbacks
    details: Step- and time-based EventSchedule triggers combined with tuple-unrolled CallbackSet containers deliver type-stable, 0 B heap allocation dispatch on non-triggering steps.
  - title: SWMF / BATSRUS .out Writers
    details: Pure-Julia 1D, 2D, and 3D rectilinear snapshot writers supporting :ascii, :real4, and :real8 Fortran unformatted record layouts compatible with Batsrus.jl and flekspy.
  - title: Crustal Spherical-Harmonic Reader
    details: Fast BATSRUS ModUserMars coefficient table parser returning Schmidt semi-normalized (C, D) matrices ready for MagnetostaticsCore.SphericalHarmonicField and LingXiaoPIC.CrustalField.
  - title: Weak-Dependency Extensions
    details: Minimal core dependencies (LingXiaoBase, PrecompileTools, Printf) with on-demand extensions for JLD2 checkpoints, WriteVTK/ReadVTK rectilinear grids, MPI reductions, and AMReX plotfiles.
---
```

# Overview

**LingXiaoIO.jl** provides the shared I/O and cadence-scheduling layer for the **LingXiaoPlasma** simulation suite. Its core module stays lightweight and pure Julia, while backend-specific formats and parallel collectives live in Julia package extensions (`ext/`) that activate automatically when you load `JLD2`, `WriteVTK`, `ReadVTK`, `MPI`, or `AMReX`.

## Quick Example

```jldoctest index_quick
julia> using LingXiaoBase, LingXiaoIO

julia> struct QuickSim <: LingXiaoBase.AbstractPlasmaSimulation
           step::Int
           time::Float64
       end

julia> log_events = String[];

julia> cb_sum = SummaryCallback(
           s -> push!(log_events, "summary step=$(s.step)");
           schedule = EventSchedule(; dn = 5),
       );

julia> cb_vtk = VTKCallback(
           (s, prefix) -> push!(log_events, "$(prefix) t=$(s.time)");
           prefix = "field",
           schedule = EventSchedule(; dt = 0.5),
       );

julia> callbacks = CallbackSet(cb_sum, cb_vtk);

julia> initialize_callbacks!(callbacks, QuickSim(0, 0.0));

julia> for (step, t) in ((0, 0.0), (1, 0.25), (2, 0.5), (5, 0.6))
           run_callbacks!(callbacks, QuickSim(step, t))
       end

julia> finalize_callbacks!(callbacks, QuickSim(5, 0.6));

julia> log_events
3-element Vector{String}:
 "summary step=0"
 "field t=0.5"
 "summary step=5"
```
