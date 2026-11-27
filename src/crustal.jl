"""
    read_crustal_coefficients(path::AbstractString, n_max::Integer) -> (C, D)

Read crustal spherical-harmonic coefficients in the BATSRUS `ModUserMars` layout used by
C++ FLEKS: three header lines, then for each degree `i = 1..n_max` one `n m value` triple
for `g(i, 0)` followed by a `g`/`h` pair for every `m = 1..i`. The `h` rows may carry
signed (negative) orders. Only degrees `1..n_max-1` are kept (matching `n = 0..n_max-1`
evaluation). Returns `n_max × n_max` matrices indexed `[n+1, m+1]` in the file's units.
"""
function read_crustal_coefficients(path::AbstractString, n_max::Integer)
    n_max > 0 || throw(ArgumentError("n_max must be positive"))
    C = zeros(n_max, n_max)
    D = zeros(n_max, n_max)
    lines = readlines(path)
    length(lines) > 3 || throw(ArgumentError("crustal file '$path' has no data after the 3 header lines"))
    toks = split(join(lines[4:end], ' '))
    pos = Ref(1)
    function next_triple()
        pos[] + 2 > length(toks) && return nothing
        nn = parse(Int, toks[pos[]])
        mm = parse(Int, toks[pos[] + 1])
        v = parse(Float64, toks[pos[] + 2])
        pos[] += 3
        return (nn, mm, v)
    end
    nread = 0
    for irow in 1:n_max
        t = next_triple()
        t === nothing && break
        nn, mm, v = t
        if 1 <= nn < n_max && mm == 0
            C[nn + 1, 1] = v
        end
        done = false
        for _ in 1:irow
            t = next_triple()
            t === nothing && (done = true; break)
            nn, mm, v = t
            am = abs(mm)
            (1 <= nn < n_max && am < n_max) && (C[nn + 1, am + 1] = v)
            t = next_triple()
            t === nothing && (done = true; break)
            nn, mm, v = t
            am = abs(mm)
            (1 <= nn < n_max && am < n_max) && (D[nn + 1, am + 1] = v)
        end
        nread += 1
        done && break
    end
    nread == 0 && throw(ArgumentError("no coefficient read from '$path'; check n_max against the file layout"))
    return C, D
end
