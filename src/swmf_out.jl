@inline function _write_fortran_record(io::IO, data::AbstractArray)
    nbytes = Int32(sizeof(data))
    write(io, nbytes)
    write(io, data)
    write(io, nbytes)
    return nothing
end

@inline function _write_fortran_string_record(io::IO, s::AbstractString, width::Integer = 79)
    buf = fill(UInt8(' '), width)
    bytes = Vector{UInt8}(codeunits(String(s)))
    ncopy = min(length(bytes), width)
    if ncopy > 0
        copyto!(buf, 1, bytes, 1, ncopy)
    end
    nbytes = Int32(width)
    write(io, nbytes)
    write(io, buf)
    write(io, nbytes)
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
    )

Write a 1D, 2D, or 3D SWMF/BATSRUS `.out` snapshot readable by `Batsrus.jl`.
Supported `format` values are `:ascii`, `:real4`, and `:real8`.
"""
function write_swmf_out(
        filepath::AbstractString,
        coords::Tuple{Vararg{AbstractVector}},
        vars::AbstractVector{<:Pair{<:AbstractString, <:AbstractArray}};
        step::Integer = 0,
        time::Real = 0.0,
        headline::AbstractString = "LingXiaoIO output",
        params::AbstractVector{<:Pair{<:AbstractString, <:Real}} = Pair{String, Float64}[],
        format::Symbol = :ascii,
    )
    ndim = length(coords)
    1 <= ndim <= 3 || throw(ArgumentError("coords must have length 1, 2, or 3 (got $ndim)"))
    nw = length(vars)
    nw >= 1 || throw(ArgumentError("vars must contain at least one variable"))
    dims = ntuple(d -> length(coords[d]), ndim)
    for (vname, arr) in vars
        size(arr) == dims || throw(
            DimensionMismatch("Variable '$vname' has size $(size(arr)), expected $dims"),
        )
    end
    format in (:ascii, :real4, :real8) ||
        throw(ArgumentError("Unsupported SWMF format :$format (expected :ascii, :real4, or :real8)"))

    coord_names = ndim == 1 ? ["x"] : (ndim == 2 ? ["x", "y"] : ["x", "y", "z"])
    varnames = [String(first(v)) for v in vars]
    paramnames = [String(first(p)) for p in params]
    header_tokens = vcat(coord_names, varnames, paramnames)
    var_header = join(header_tokens, " ")
    nparam = length(params)

    mkpath(dirname(abspath(String(filepath))))
    if format === :ascii
        open(String(filepath), "w") do io
            println(io, headline)
            @printf(io, "%10d %18.10e %4d %4d %4d\n", Int(step), Float64(time), ndim, nparam, nw)
            println(io, join((@sprintf("%10d", n) for n in dims), " "))
            if nparam > 0
                println(io, join((@sprintf(" %17.10e", Float64(last(p))) for p in params), ""))
            end
            println(io, var_header)
            for idx in CartesianIndices(dims)
                for d in 1:ndim
                    print(io, @sprintf(" %17.10e", Float64(coords[d][idx[d]])))
                end
                for v in vars
                    print(io, @sprintf(" %17.10e", Float64(last(v)[idx])))
                end
                println(io)
            end
        end
    else
        T = format === :real4 ? Float32 : Float64
        nx_dims = Int32[dims...]
        open(String(filepath), "w") do io
            _write_fortran_string_record(io, headline, 79)
            rec2_bytes = Int32(4 * sizeof(Int32) + sizeof(T))
            write(io, rec2_bytes)
            write(io, Int32(step))
            write(io, T(time))
            write(io, Int32(ndim))
            write(io, Int32(nparam))
            write(io, Int32(nw))
            write(io, rec2_bytes)

            _write_fortran_record(io, nx_dims)
            if nparam > 0
                _write_fortran_record(io, T[Float64(last(p)) for p in params])
            end
            _write_fortran_string_record(io, var_header, 79)

            xarr = Array{T, ndim + 1}(undef, dims..., ndim)
            for d in 1:ndim
                for idx in CartesianIndices(dims)
                    xarr[idx, d] = T(coords[d][idx[d]])
                end
            end
            _write_fortran_record(io, xarr)

            varr = Array{T, ndim}(undef, dims...)
            for v in vars
                src = last(v)
                @inbounds for idx in CartesianIndices(dims)
                    varr[idx] = T(src[idx])
                end
                _write_fortran_record(io, varr)
            end
        end
    end
    return String(filepath)
end
