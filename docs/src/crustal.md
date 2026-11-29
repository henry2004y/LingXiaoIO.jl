```@meta
DocTestSetup = quote
    using LingXiaoIO
end
```

# Crustal Coefficients

[`read_crustal_coefficients`](@ref) parses spherical-harmonic crustal magnetic field tables in the BATSRUS `ModUserMars` layout used by C++ FLEKS and planetary magnetosphere simulations.

## File Layout & Matrix Convention

A crustal coefficient file consists of:

1. **Three header lines** (skipped during parsing).
2. **Coefficient triples** `(n, m, value)` separated by ASCII whitespace, ordered for each degree `i = 1..n_max`:
   - One `n m value` triple with `m == 0` for $g_{n,0}$.
   - Followed by `i` pairs of triples for $m = 1 \dots i$: the first entry populates $g_{n,m}$ (`C`) and the second entry populates $h_{n,m}$ (`D`). The $h_{n,m}$ rows may use signed negative orders (`-m`), which are mapped via `abs(mm)`.

Consistent with the $n = 0 \dots n_{\max}-1$ evaluation loop in C++ FLEKS and `MagnetostaticsCore.SphericalHarmonicField`, only degrees `1 <= n < n_max` are retained. `read_crustal_coefficients(path, n_max)` returns `(C, D)`, a pair of `n_max × n_max` `Matrix{Float64}` arrays indexed `[n + 1, m + 1]` in the file's native units (commonly `nT`).

## Example

```jldoctest crustal_example
julia> table = """
       # Mars crustal field example
       # degree order coeff
       # units: nT
       1 0 12.5
       1 1 -3.2
       1 -1 4.4
       2 0 1.1
       2 1 0.5
       2 -1 -0.6
       2 2 2.2
       2 -2 3.3
       """;

julia> mktempdir() do dir
           p = joinpath(dir, "crustal.txt")
           write(p, table)
           C, D = read_crustal_coefficients(p, 3)
           (size(C), C[2, 1], C[2, 2], D[2, 2], C[3, 3], D[3, 3])
       end
((3, 3), 12.5, -3.2, 4.4, 2.2, 3.3)
```

## Passing Coefficients to Field Evaluators

The `(C, D)` matrices returned by [`read_crustal_coefficients`](@ref) match the Schmidt semi-normalized `[n + 1, m + 1]` convention of both `MagnetostaticsCore.SphericalHarmonicField` and `LingXiaoPIC.CrustalField`:

```julia
using LingXiaoIO
using MagnetostaticsCore

C, D = read_crustal_coefficients("mars_crustal.txt", 60)
ws = SphericalHarmonicWorkspace(60)
field = SphericalHarmonicField(C, D, r_planet)
B_nT = evaluate!(ws, field, (x, y, z))
```

In `LingXiaoPIC.jl`, `CrustalField(path, n_max; r_planet)` wraps `read_crustal_coefficients` directly with unit conversion to code units.
