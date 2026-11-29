"""
    LingXiaoIO

Shared simulation output scheduling, zero-allocation diagnostic/output callbacks,
SWMF/BATSRUS `.out` ASCII & binary writers, BATSRUS `ModUserMars` crustal
spherical-harmonic coefficient reader, and package extensions for `AMReX`, `JLD2`, `MPI`,
`WriteVTK`, and `ReadVTK`.
"""
module LingXiaoIO

using LingXiaoBase: AbstractCallback, LingXiaoBase
using PrecompileTools: @compile_workload, @setup_workload
using Printf: Printf, Format, @printf

include("schedule.jl")
include("callbacks.jl")
include("swmf_out.jl")
include("crustal.jl")
include("extensions.jl")

export EventSchedule, should_trigger!
export SummaryCallback, VTKCallback, CheckpointCallback, PlotfileCallback, CallbackSet
export initialize_callbacks!, run_callbacks!, finalize_callbacks!
export write_swmf_out
export read_crustal_coefficients
export save_checkpoint, load_checkpoint
export write_vtk_rectilinear, read_vtk_rectilinear
export mpi_reduce_swmf_arrays!
export write_amrex_plotfile, write_amrex_swmf_out

@setup_workload begin
    @compile_workload begin
        sched = EventSchedule(; dn = 5, dt = 0.5)
        _ = should_trigger!(sched, 5, 0.5)
        cb_sum = SummaryCallback(identity; schedule = EventSchedule(; dn = 10))
        cb_vtk = VTKCallback(Returns(nothing); schedule = EventSchedule(; dt = 1.0))
        cb_ckpt = CheckpointCallback(Returns(nothing); schedule = EventSchedule(; dn = 100))
        cb_plt = PlotfileCallback(Returns(nothing); schedule = EventSchedule(; dn = 10))
        _ = CallbackSet(cb_sum, cb_vtk, cb_ckpt, cb_plt)
    end
end

end # module LingXiaoIO
