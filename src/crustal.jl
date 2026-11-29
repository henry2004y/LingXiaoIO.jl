@inline function _is_ascii_ws(b::UInt8)
    return b == UInt8(' ') || b == UInt8('\t') || b == UInt8('\n') ||
        b == UInt8('\r') || b == UInt8('\v') || b == UInt8('\f')
end

@inline function _next_token(cu::Base.CodeUnits{UInt8, String}, pos::Int, nbytes::Int)
    @inbounds while pos <= nbytes && _is_ascii_ws(cu[pos])
        pos += 1
    end
    pos > nbytes && return (0, 0, pos)
    start_pos = pos
    @inbounds while pos <= nbytes && !_is_ascii_ws(cu[pos])
        pos += 1
    end
    return (start_pos, pos - 1, pos)
end

@inline function _next_triple(content::String, cu::Base.CodeUnits{UInt8, String}, pos::Int, nbytes::Int)
    s1, e1, pos = _next_token(cu, pos, nbytes)
    s1 == 0 && return (false, 0, 0, 0.0, pos)
    s2, e2, pos = _next_token(cu, pos, nbytes)
    s2 == 0 && return (false, 0, 0, 0.0, pos)
    s3, e3, pos = _next_token(cu, pos, nbytes)
    s3 == 0 && return (false, 0, 0, 0.0, pos)
    nn = parse(Int, SubString(content, s1, e1))
    mm = parse(Int, SubString(content, s2, e2))
    v = parse(Float64, SubString(content, s3, e3))
    return (true, nn, mm, v, pos)
end

"""
    read_crustal_coefficients(path::AbstractString, n_max::Integer) -> (C, D)

Read crustal spherical-harmonic coefficients in the BATSRUS `ModUserMars` layout used by
C++ FLEKS: three header lines, then for each degree `i = 1..n_max` one `n m value` triple
for `g(i, 0)` followed by a `g`/`h` pair for every `m = 1..i`. The `h` rows may carry
signed (negative) orders. Only degrees `1..n_max-1` are kept (matching `n = 0..n_max-1`
evaluation). Returns `n_max × n_max` matrices `(C, D)` indexed `[n+1, m+1]` in the file's
units, matching `MagnetostaticsCore.SphericalHarmonicField` and `LingXiaoPIC.CrustalField`.
"""
function read_crustal_coefficients(path::AbstractString, n_max::Integer)
    n = Int(n_max)
    n > 0 || throw(ArgumentError("n_max must be positive"))
    C = zeros(Float64, n, n)
    D = zeros(Float64, n, n)
    content = read(String(path), String)
    cu = codeunits(content)
    nbytes = length(cu)

    pos = 1
    header_lines = 0
    @inbounds while pos <= nbytes && header_lines < 3
        if cu[pos] == UInt8('\n')
            header_lines += 1
        end
        pos += 1
    end
    (header_lines < 3 || pos > nbytes) &&
        throw(ArgumentError("crustal file '$path' has no data after the 3 header lines"))

    nread = 0
    @inbounds for irow in 1:n
        ok, nn, mm, v, pos = _next_triple(content, cu, pos, nbytes)
        ok || break
        if 1 <= nn < n && mm == 0
            C[nn + 1, 1] = v
        end
        done = false
        for _ in 1:irow
            ok, nn, mm, v, pos = _next_triple(content, cu, pos, nbytes)
            ok || (done = true; break)
            am = abs(mm)
            (1 <= nn < n && am < n) && (C[nn + 1, am + 1] = v)
            ok, nn, mm, v, pos = _next_triple(content, cu, pos, nbytes)
            ok || (done = true; break)
            am = abs(mm)
            (1 <= nn < n && am < n) && (D[nn + 1, am + 1] = v)
        end
        nread += 1
        done && break
    end
    nread == 0 && throw(ArgumentError("no coefficient read from '$path'; check n_max against the file layout"))
    return C, D
end
