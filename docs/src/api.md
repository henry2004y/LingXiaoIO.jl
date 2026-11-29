# API Reference

## Package Overview

```@docs
LingXiaoIO
```

## Event Scheduling

```@docs
EventSchedule
should_trigger!
```

## Diagnostic & Output Callbacks

```@docs
SummaryCallback
VTKCallback
CheckpointCallback
PlotfileCallback
CallbackSet
initialize_callbacks!
run_callbacks!
finalize_callbacks!
```

## SWMF `.out` & Crustal Table I/O

```@docs
write_swmf_out
read_crustal_coefficients
```

## Weak-Dependency Extensions

```@docs
save_checkpoint
load_checkpoint
write_vtk_rectilinear
read_vtk_rectilinear
mpi_reduce_swmf_arrays!
write_amrex_plotfile
write_amrex_swmf_out
```
