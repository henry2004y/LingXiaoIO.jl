"""
    LingXiaoIO

Simulation output scheduling, diagnostic/output callbacks, SWMF/BATSRUS `.out` ASCII &
binary writers, and package extensions for `AMReX`, `JLD2`, `MPI`, `WriteVTK`, and `ReadVTK`.
"""
module LingXiaoIO

using LingXiaoBase: AbstractCallback, LingXiaoBase
using Printf: @sprintf, @printf

include("schedule.jl")
include("callbacks.jl")
include("swmf_out.jl")

export EventSchedule, should_trigger!
export SummaryCallback, VTKCallback, CheckpointCallback, PlotfileCallback, CallbackSet
export initialize_callbacks!, run_callbacks!, finalize_callbacks!
export write_swmf_out
export save_checkpoint, load_checkpoint
export write_vtk_rectilinear, read_vtk_rectilinear
export mpi_reduce_swmf_arrays!
export write_amrex_plotfile, write_amrex_swmf_out

end # module LingXiaoIO
