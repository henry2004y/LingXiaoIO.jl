See [README.md](./README.md) for the overview of `LingXiaoIO.jl` (shared output scheduling, callbacks, SWMF/BATSRUS `.out` ASCII & binary writers, crustal spherical-harmonic reader, and optional `AMReX`/`JLD2`/`MPI`/`ReadVTK`/`WriteVTK` extensions).

# Code, invariants, and commits
- Format Julia code with [Runic.jl](https://github.com/fredrikekre/Runic.jl) (92-char limit; checked by [`.github/workflows/Format.yml`](./.github/workflows/Format.yml)).
- Avoid `Any` in function signatures, use an explicit `;` before keyword arguments in calls, and use explicit imports (`using Pkg: sym`) in `src/` (`ExplicitImports.jl` is enforced in [test/runtests.jl](./test/runtests.jl)).
- Preserve `@inferred` type stability and `0 B` heap allocations on `should_trigger!` ([src/schedule.jl](./src/schedule.jl)) and non-triggering `run_callbacks!` / `CallbackSet` calls ([src/callbacks.jl](./src/callbacks.jl)).
- Verify SWMF `.out` writers ([src/swmf_out.jl](./src/swmf_out.jl)) across 1D/2D/3D and `:ascii`, `:real4`, `:real8` (including `Batsrus.jl` round-trip via `verify_batsrus_out` and Fortran unformatted record markers).
- Keep extension stubs in [src/extensions.jl](./src/extensions.jl) in sync with their implementations in `ext/` and keep `@compile_workload` in [src/LingXiaoIO.jl](./src/LingXiaoIO.jl) in sync with API changes; document every exported symbol.
- Commit titles follow `<type>: brief summary` (e.g., `feat:`, `fix:`, `perf:`, `docs:`) with a brief prose body when needed; link external issues/PRs as `owner/repo#123`.
- Respect manual user edits to code you wrote; explain concerns and ask before reintroducing modified or deleted code.

# Dependencies and environments
- Never edit `Manifest.toml` manually. Manage dependencies with `Pkg.add` and `Pkg.rm`; edit [Project.toml](./Project.toml) directly only for `[compat]` (minimum supported Julia version is `1.11`).
- Keep core `[deps]` minimal (`LingXiaoBase`, `PrecompileTools`, `Printf`) and keep backend format/parallel packages (`AMReX`, `JLD2`, `MPI`, `ReadVTK`, `WriteVTK`) in `[weakdeps]` + `ext/`.

# Testing and docs
- Full test suite (`LingXiaoTest.run_hygiene_checks`, `EventSchedule`/`CallbackSet` inference & `0 B` checks, SWMF `.out` round-trips, `JLD2`/`VTK`/`AMReX`/`MPI` extensions, and crustal reader): `julia --project=. -e 'using Pkg; Pkg.test()'`
- Wrap warmup + `@allocated` checks in helper functions (as in [test/runtests.jl](./test/runtests.jl)) to avoid top-level/`@testset` boxing on Julia 1.11.
- Build documentation locally (`checkdocs = :exports`, `warnonly = false`): `julia --project=docs -e 'using Pkg; Pkg.instantiate(); include("docs/make.jl")'`
