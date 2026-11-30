const _FORTRAN_SPACES_79 = fill(UInt8(' '), 79)
const _SWMF_VAL_FMT = Format(" %17.10e")

@inline function _write_fortran_string_record(io::IO, s::AbstractString, width::Integer = 79)
    w = Int(width)
    cu = codeunits(s)
    ncopy = min(length(cu), w)
    nbytes = Int32(w)
    write(io, nbytes)
    if ncopy > 0
        if s isa Union{String, SubString{String}}
            write(io, @view cu[1:ncopy])
        else
            for i in 1:ncopy
                write(io, cu[i])
            end
        end
    end
    rem = w - ncopy
    while rem > 0
        chunk = min(rem, length(_FORTRAN_SPACES_79))
        write(io, @view _FORTRAN_SPACES_79[1:chunk])
        rem -= chunk
    end
    write(io, nbytes)
    return nothing
end

function _build_var_header(ndim::Int, vars, params)
    return sprint() do io
        print(io, ndim == 1 ? "x" : (ndim == 2 ? "x y" : "x y z"))
        for v in vars
            print(io, ' ', first(v))
        end
        for p in params
            print(io, ' ', first(p))
        end
    end
end

function _preformat_coord(coord::AbstractVector)
    n = length(coord)
    buf = Vector{UInt8}(undef, max(1, n) * 24)
    offs = Vector{Int}(undef, n + 1)
    pos = 1
    @inbounds for i in 1:n
        offs[i] = pos
        if pos + 32 > length(buf)
            resize!(buf, max(2 * length(buf), pos + 32))
        end
        pos = Printf.format(buf, pos, _SWMF_VAL_FMT, Float64(coord[i]))
    end
    offs[n + 1] = pos
    return buf, offs
end

function _write_swmf_ascii_rows!(
        io::IO,
        coords::Tuple{AbstractVector},
        vars,
        dims::NTuple{1, Int},
        outbuf::Vector{UInt8},
        row_budget::Int,
    )
    b1, o1 = _preformat_coord(coords[1])
    nx = dims[1]
    buf_cap = length(outbuf)
    pos = 1
    @inbounds for i in 1:nx
        if pos + row_budget > buf_cap
            write(io, @view outbuf[1:(pos - 1)])
            pos = 1
        end
        len1 = o1[i + 1] - o1[i]
        copyto!(outbuf, pos, b1, o1[i], len1)
        pos += len1
        for v in vars
            pos = Printf.format(outbuf, pos, _SWMF_VAL_FMT, Float64(last(v)[i]))
        end
        outbuf[pos] = UInt8('\n')
        pos += 1
    end
    pos > 1 && write(io, @view outbuf[1:(pos - 1)])
    return nothing
end

function _write_swmf_ascii_rows!(
        io::IO,
        coords::Tuple{AbstractVector, AbstractVector},
        vars,
        dims::NTuple{2, Int},
        outbuf::Vector{UInt8},
        row_budget::Int,
    )
    b1, o1 = _preformat_coord(coords[1])
    b2, o2 = _preformat_coord(coords[2])
    nx, ny = dims
    buf_cap = length(outbuf)
    pos = 1
    @inbounds for j in 1:ny
        s2 = o2[j]
        len2 = o2[j + 1] - s2
        for i in 1:nx
            if pos + row_budget > buf_cap
                write(io, @view outbuf[1:(pos - 1)])
                pos = 1
            end
            s1 = o1[i]
            len1 = o1[i + 1] - s1
            copyto!(outbuf, pos, b1, s1, len1)
            pos += len1
            copyto!(outbuf, pos, b2, s2, len2)
            pos += len2
            for v in vars
                pos = Printf.format(outbuf, pos, _SWMF_VAL_FMT, Float64(last(v)[i, j]))
            end
            outbuf[pos] = UInt8('\n')
            pos += 1
        end
    end
    pos > 1 && write(io, @view outbuf[1:(pos - 1)])
    return nothing
end

function _write_swmf_ascii_rows!(
        io::IO,
        coords::Tuple{AbstractVector, AbstractVector, AbstractVector},
        vars,
        dims::NTuple{3, Int},
        outbuf::Vector{UInt8},
        row_budget::Int,
    )
    b1, o1 = _preformat_coord(coords[1])
    b2, o2 = _preformat_coord(coords[2])
    b3, o3 = _preformat_coord(coords[3])
    nx, ny, nz = dims
    buf_cap = length(outbuf)
    pos = 1
    @inbounds for k in 1:nz
        s3 = o3[k]
        len3 = o3[k + 1] - s3
        for j in 1:ny
            s2 = o2[j]
            len2 = o2[j + 1] - s2
            for i in 1:nx
                if pos + row_budget > buf_cap
                    write(io, @view outbuf[1:(pos - 1)])
                    pos = 1
                end
                s1 = o1[i]
                len1 = o1[i + 1] - s1
                copyto!(outbuf, pos, b1, s1, len1)
                pos += len1
                copyto!(outbuf, pos, b2, s2, len2)
                pos += len2
                copyto!(outbuf, pos, b3, s3, len3)
                pos += len3
                for v in vars
                    pos = Printf.format(outbuf, pos, _SWMF_VAL_FMT, Float64(last(v)[i, j, k]))
                end
                outbuf[pos] = UInt8('\n')
                pos += 1
            end
        end
    end
    pos > 1 && write(io, @view outbuf[1:(pos - 1)])
    return nothing
end

function _write_swmf_ascii(
        io::IO,
        coords::Tuple{Vararg{AbstractVector, N}},
        vars,
        dims::NTuple{N, Int},
        step::Integer,
        time::Real,
        headline::AbstractString,
        params,
        var_header::String,
    ) where {N}
    nparam = length(params)
    nw = length(vars)
    println(io, headline)
    @printf(io, "%10d %18.10e %4d %4d %4d\n", Int(step), Float64(time), N, nparam, nw)
    for d in 1:N
        d > 1 && write(io, UInt8(' '))
        @printf(io, "%10d", dims[d])
    end
    write(io, UInt8('\n'))
    if nparam > 0
        for p in params
            @printf(io, " %17.10e", Float64(last(p)))
        end
        write(io, UInt8('\n'))
    end
    println(io, var_header)

    row_budget = (N + nw) * 32 + 2
    outbuf = Vector{UInt8}(undef, max(65536, row_budget))
    _write_swmf_ascii_rows!(io, coords, vars, dims, outbuf, row_budget)
    return nothing
end

@inline function _strides_contiguous(sz::NTuple{N, Int}, st::NTuple{N, Int}) where {N}
    expected = 1
    for d in 1:N
        sz[d] > 1 && st[d] != expected && return false
        expected *= sz[d]
    end
    return true
end

@inline _is_contiguous_host(::Array{T}, ::Type{T}) where {T} = true
@inline function _is_contiguous_host(a::SubArray{T, N, <:Array{T}}, ::Type{T}) where {T, N}
    isempty(a) && return true
    return _strides_contiguous(size(a), strides(a))
end
@inline _is_contiguous_host(::AbstractArray, ::Type) = false

function _write_vector_as!(io::IO, ::Type{T}, v::AbstractVector, buf::Vector{T}) where {T}
    if v isa Vector{T}
        write(io, v)
        return nothing
    end
    cap = length(buf)
    k = 0
    @inbounds for x in v
        k += 1
        buf[k] = T(x)
        if k == cap
            write(io, @view buf[1:cap])
            k = 0
        end
    end
    k > 0 && write(io, @view buf[1:k])
    return nothing
end

function _write_repeated_val!(io::IO, val::T, count::Int, buf::Vector{T}) where {T}
    count <= 0 && return nothing
    nfill = min(count, length(buf))
    @inbounds for i in 1:nfill
        buf[i] = val
    end
    rem = count
    while rem > 0
        chunk = min(rem, nfill)
        write(io, @view buf[1:chunk])
        rem -= chunk
    end
    return nothing
end

function _write_swmf_binary_coords!(
        io::IO,
        ::Type{T},
        coords::Tuple{AbstractVector},
        dims::NTuple{1, Int},
        buf::Vector{T},
    ) where {T}
    _write_vector_as!(io, T, coords[1], buf)
    return nothing
end

function _write_swmf_binary_coords!(
        io::IO,
        ::Type{T},
        coords::Tuple{AbstractVector, AbstractVector},
        dims::NTuple{2, Int},
        buf::Vector{T},
    ) where {T}
    nx, ny = dims
    c1, c2 = coords
    if c1 isa Vector{T}
        for _ in 1:ny
            write(io, c1)
        end
    elseif nx <= length(buf)
        @inbounds for i in 1:nx
            buf[i] = T(c1[i])
        end
        v1 = @view buf[1:nx]
        for _ in 1:ny
            write(io, v1)
        end
    else
        for _ in 1:ny
            _write_vector_as!(io, T, c1, buf)
        end
    end
    @inbounds for j in 1:ny
        _write_repeated_val!(io, T(c2[j]), nx, buf)
    end
    return nothing
end

function _write_swmf_binary_coords!(
        io::IO,
        ::Type{T},
        coords::Tuple{AbstractVector, AbstractVector, AbstractVector},
        dims::NTuple{3, Int},
        buf::Vector{T},
    ) where {T}
    nx, ny, nz = dims
    c1, c2, c3 = coords
    nyz = ny * nz
    if c1 isa Vector{T}
        for _ in 1:nyz
            write(io, c1)
        end
    elseif nx <= length(buf)
        @inbounds for i in 1:nx
            buf[i] = T(c1[i])
        end
        v1 = @view buf[1:nx]
        for _ in 1:nyz
            write(io, v1)
        end
    else
        for _ in 1:nyz
            _write_vector_as!(io, T, c1, buf)
        end
    end
    @inbounds for _ in 1:nz, j in 1:ny
        _write_repeated_val!(io, T(c2[j]), nx, buf)
    end
    nxy = nx * ny
    @inbounds for k in 1:nz
        _write_repeated_val!(io, T(c3[k]), nxy, buf)
    end
    return nothing
end

@inline function _checked_int32_nbytes(nbytes::Int64, ctx::AbstractString)::Int32
    0 <= nbytes <= Int64(typemax(Int32)) ||
        throw(ArgumentError("$ctx record size ($nbytes bytes) exceeds 32-bit Fortran record limit"))
    return Int32(nbytes)
end

function _write_swmf_binary_var!(io::IO, ::Type{T}, src::AbstractArray, ncells::Int, buf::Vector{T}) where {T}
    nbytes = _checked_int32_nbytes(Int64(ncells) * Int64(sizeof(T)), "SWMF variable")
    write(io, nbytes)
    if _is_contiguous_host(src, T)
        write(io, src)
    else
        cap = length(buf)
        k = 0
        @inbounds for x in src
            k += 1
            buf[k] = T(x)
            if k == cap
                write(io, @view buf[1:cap])
                k = 0
            end
        end
        k > 0 && write(io, @view buf[1:k])
    end
    write(io, nbytes)
    return nothing
end

function _write_swmf_binary(
        io::IO,
        ::Type{T},
        coords::Tuple{Vararg{AbstractVector, N}},
        vars,
        dims::NTuple{N, Int},
        step::Integer,
        time::Real,
        headline::AbstractString,
        params,
        var_header::String,
        header_width::Int,
    ) where {T, N}
    nparam = length(params)
    nw = length(vars)
    ncells = prod(dims)

    _write_fortran_string_record(io, headline, header_width)

    rec2_bytes = Int32(4 * sizeof(Int32) + sizeof(T))
    write(io, rec2_bytes)
    write(io, Int32(step))
    write(io, T(time))
    write(io, Int32(N))
    write(io, Int32(nparam))
    write(io, Int32(nw))
    write(io, rec2_bytes)

    dims_nbytes = Int32(N * sizeof(Int32))
    write(io, dims_nbytes)
    for d in 1:N
        write(io, Int32(dims[d]))
    end
    write(io, dims_nbytes)

    if nparam > 0
        p_nbytes = Int32(nparam * sizeof(T))
        write(io, p_nbytes)
        for p in params
            write(io, T(last(p)))
        end
        write(io, p_nbytes)
    end

    _write_fortran_string_record(io, var_header, max(header_width, ncodeunits(var_header)))

    buf = Vector{T}(undef, min(max(ncells, 1), 8192))

    coord_nbytes = _checked_int32_nbytes(Int64(N) * Int64(ncells) * Int64(sizeof(T)), "SWMF coordinates")
    write(io, coord_nbytes)
    _write_swmf_binary_coords!(io, T, coords, dims, buf)
    write(io, coord_nbytes)

    for v in vars
        _write_swmf_binary_var!(io, T, last(v), ncells, buf)
    end
    return nothing
end

"""
    write_swmf_out(
        filepath::AbstractString,
        coords::Tuple{Vararg{AbstractVector}},
        vars::AbstractVector{<:Pair{<:AbstractString, <:AbstractArray}};
        step::Integer = 0,
        time::Real = 0.0,
        headline::AbstractString = "LingXiaoIO output",
        params::AbstractVector{<:Pair{<:AbstractString, <:Real}} = Pair{String, Float64}[],
        format::Symbol = :ascii,
        header_width::Integer = 79,
    )

Write a 1D, 2D, or 3D SWMF/BATSRUS `.out` snapshot readable by `Batsrus.jl`.
Supported `format` values are `:ascii`, `:real4`, and `:real8`. `header_width` controls the
fixed Fortran record width for binary headlines and minimum variable-header width.
"""
function write_swmf_out(
        filepath::AbstractString,
        coords::Tuple{Vararg{AbstractVector, N}},
        vars::AbstractVector{<:Pair{<:AbstractString, <:AbstractArray}};
        step::Integer = 0,
        time::Real = 0.0,
        headline::AbstractString = "LingXiaoIO output",
        params::AbstractVector{<:Pair{<:AbstractString, <:Real}} = Pair{String, Float64}[],
        format::Symbol = :ascii,
        header_width::Integer = 79,
    ) where {N}
    1 <= N <= 3 || throw(ArgumentError("coords must have length 1, 2, or 3 (got $N)"))
    header_width >= 1 || throw(ArgumentError("header_width must be positive (got $header_width)"))
    nw = length(vars)
    nw >= 1 || throw(ArgumentError("vars must contain at least one variable"))
    dims = ntuple(d -> length(coords[d]), Val(N))
    for (vname, arr) in vars
        size(arr) == dims || throw(
            DimensionMismatch("Variable '$vname' has size $(size(arr)), expected $dims"),
        )
    end
    (format === :ascii || format === :real4 || format === :real8) ||
        throw(ArgumentError("Unsupported SWMF format :$format (expected :ascii, :real4, or :real8)"))

    hw = Int(header_width)
    var_header = _build_var_header(N, vars, params)
    fp = String(filepath)
    mkpath(dirname(abspath(fp)))
    open(fp, "w") do io
        if format === :ascii
            _write_swmf_ascii(io, coords, vars, dims, step, time, headline, params, var_header)
        elseif format === :real4
            _write_swmf_binary(io, Float32, coords, vars, dims, step, time, headline, params, var_header, hw)
        else
            _write_swmf_binary(io, Float64, coords, vars, dims, step, time, headline, params, var_header, hw)
        end
    end
    return fp
end
