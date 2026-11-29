```@meta
DocTestSetup = quote
    using LingXiaoIO
end
```

# SWMF `.out` Format

[`write_swmf_out`](@ref) writes 1D, 2D, and 3D rectilinear snapshots in the standard SWMF / BATSRUS `.out` format, compatible with `Batsrus.jl` and `flekspy`.

## Supported Formats & Inputs

- **Dimensions**: 1D `(xs,)`, 2D `(xs, ys)`, and 3D `(xs, ys, zs)` coordinate tuples. Coordinate entries can be any `AbstractVector` (including `StepRangeLen` / `UnitRange` or `Vector`).
- **Variables (`vars`)**: `AbstractVector{<:Pair{<:AbstractString, <:AbstractArray}}` containing at least one variable whose `size(arr)` matches `(length(coords[1]), ...)`. Contiguous `Array`s, strided `SubArray` views, and mixed floating-point element types are supported without full-array copies.
- **Metadata (`params`)**: optional `AbstractVector{<:Pair{<:AbstractString, <:Real}}` scalar parameters recorded in the header and variable-name line.
- **Formats**:
  - `:ascii` — human-readable text rows formatted with ` %17.10e`.
  - `:real4` — Fortran unformatted sequential binary records with `Float32` coordinates, parameters, and field data.
  - `:real8` — Fortran unformatted sequential binary records with `Float64` coordinates, parameters, and field data.

Parent directories of `filepath` are created automatically via `mkpath`.

## Fortran Unformatted Binary Record Layout

For `:real4` (`T = Float32`) and `:real8` (`T = Float64`), each record is bracketed by 4-byte `Int32` byte-count markers:

| Record | Contents | Byte Size (`Int32` marker) |
|---|---|---|
| 1 | `headline` (ASCII padded/truncated to 79 bytes) | `79` |
| 2 | `step::Int32`, `time::T`, `ndim::Int32`, `nparam::Int32`, `nw::Int32` | `4 * 4 + sizeof(T)` |
| 3 | `dims[1:ndim]::Int32` | `ndim * 4` |
| 4 *(optional)* | `params[1:nparam]::T` (written only if `nparam > 0`) | `nparam * sizeof(T)` |
| 5 | `var_header` (`x [y [z]] <vars...> <params...>`, padded to 79 bytes) | `79` |
| 6 | Coordinates: `x`, then `y` (2D/3D), then `z` (3D), each expanded on the grid | `ndim * prod(dims) * sizeof(T)` |
| `7 .. 6 + nw` | One record per variable array in column-major `(i, j, k)` order | `prod(dims) * sizeof(T)` |

## Example

```jldoctest swmf_example
julia> xs = 0.5:1.0:2.5;

julia> ys = 0.5:1.0:1.5;

julia> rho = [Float64(i + 10 * j) for i in 1:3, j in 1:2];

julia> mktempdir() do dir
           p_ascii = joinpath(dir, "box_ascii.out")
           write_swmf_out(
               p_ascii,
               (xs, ys),
               ["rho" => rho];
               step = 7,
               time = 1.25,
               headline = "Example 2D box",
               params = ["gamma" => 5 / 3],
               format = :ascii,
           )
           lines = readlines(p_ascii)
           (lines[1], strip(lines[5]), count(!isempty, lines[6:end]))
       end
("Example 2D box", "x y rho gamma", 6)
```

For `:real4` or `:real8` binary files, pass `format = :real4` or `format = :real8`; the resulting files can be read directly with `Batsrus.readdata(filepath)` or `flekspy`.
