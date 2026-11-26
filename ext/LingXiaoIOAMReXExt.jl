module LingXiaoIOAMReXExt

using AMReX: AMReX
using LingXiaoIO: LingXiaoIO, write_swmf_out

function _write_amrex_plotfile(
        outdir::AbstractString,
        mf::AMReX.JlMultiFab,
        geom::AMReX.JlGeometry;
        varnames::AbstractVector{<:AbstractString} = String[],
        time::Real = 0.0,
        step::Integer = 0,
        ref_ratios::AbstractVector{<:Integer} = Int[],
    )
    mkpath(Base.dirname(abspath(String(outdir))))
    return AMReX.write_plotfile(
        String(outdir),
        mf,
        geom;
        varnames = String.(varnames),
        time = Float64(time),
        step = Int(step),
    )
end

function _write_amrex_plotfile(
        outdir::AbstractString,
        mfs::AbstractVector{<:AMReX.JlMultiFab},
        geoms::AbstractVector{<:AMReX.JlGeometry};
        varnames::AbstractVector{<:AbstractString} = String[],
        time::Real = 0.0,
        step::Integer = 0,
        ref_ratios::AbstractVector{<:Integer} = Int[],
    )
    mkpath(Base.dirname(abspath(String(outdir))))
    rr = isempty(ref_ratios) ? (2, 2, 2) :
        [(Int(r), Int(r), Int(r)) for r in ref_ratios]
    return AMReX.write_plotfile(
        String(outdir),
        mfs,
        geoms;
        varnames = String.(varnames),
        time = Float64(time),
        step = step isa Integer ? Int(step) : step,
        ref_ratio = rr,
    )
end

function _write_amrex_swmf_out(
        filepath::AbstractString,
        mf::AMReX.JlMultiFab,
        geom::AMReX.JlGeometry,
        varnames::AbstractVector{<:AbstractString};
        step::Integer = 0,
        time::Real = 0.0,
        active_dims::Integer = 3,
        format::Symbol = :ascii,
        headline::AbstractString = "LingXiaoIO AMReX output",
    )
    dom = AMReX.domain(geom)
    rx_d, ry_d, rz_d = AMReX.bounds(dom)
    nx, ny, nz = length(rx_d), length(ry_d), length(rz_d)
    nv = length(varnames)
    dx = AMReX.cell_sizes(geom)
    plo = AMReX.prob_lo_tuple(geom)

    data = zeros(Float64, nx, ny, nz, nv)
    AMReX.each_fab(mf; tiling = false) do _mfi, bx, arr
        rx, ry, rz = AMReX.bounds(bx)
        @inbounds for n in 1:nv, k in rz, j in ry, i in rx
            ii = i - first(rx_d) + 1
            jj = j - first(ry_d) + 1
            kk = k - first(rz_d) + 1
            data[ii, jj, kk, n] = Float64(arr[i, j, k, n])
        end
    end
    AMReX.parallel_nprocs() > 1 && AMReX.parallel_reduce_sum_real_vec!(vec(data))
    AMReX.parallel_ioprocessor() || return String(filepath)

    xs = [Float64(plo[1]) + (i - 0.5) * Float64(dx[1]) for i in 1:nx]
    ys = [Float64(plo[2]) + (j - 0.5) * Float64(dx[2]) for j in 1:ny]
    zs = [Float64(plo[3]) + (k - 0.5) * Float64(dx[3]) for k in 1:nz]

    ndim = active_dims
    coords = ndim == 1 ? (xs,) : (ndim == 2 ? (xs, ys) : (xs, ys, zs))
    vars = if ndim == 1
        [String(varnames[n]) => vec(@view data[:, 1, 1, n]) for n in 1:nv]
    elseif ndim == 2
        [String(varnames[n]) => Matrix(@view data[:, :, 1, n]) for n in 1:nv]
    else
        [String(varnames[n]) => Array(@view data[:, :, :, n]) for n in 1:nv]
    end
    return write_swmf_out(
        filepath, coords, vars;
        step = step, time = time, headline = headline, format = format,
    )
end

end # module LingXiaoIOAMReXExt
