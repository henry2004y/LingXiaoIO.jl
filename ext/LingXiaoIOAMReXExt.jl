module LingXiaoIOAMReXExt

using AMReX: AMReX
using LingXiaoIO: LingXiaoIO, write_swmf_out

function LingXiaoIO.write_amrex_plotfile(
        outdir::AbstractString,
        mf::AMReX.JlMultiFab,
        geom::AMReX.JlGeometry;
        varnames::AbstractVector{<:AbstractString} = String[],
        time::Real = 0.0,
        step::Integer = 0,
        ref_ratios::AbstractVector{<:Integer} = Int[],
    )
    vnames = varnames isa Vector{String} ? varnames : String.(varnames)
    return AMReX.write_plotfile(
        String(outdir),
        mf,
        geom;
        varnames = vnames,
        time = Float64(time),
        step = Int(step),
    )
end

function LingXiaoIO.write_amrex_plotfile(
        outdir::AbstractString,
        mfs::AbstractVector{<:AMReX.JlMultiFab},
        geoms::AbstractVector{<:AMReX.JlGeometry};
        varnames::AbstractVector{<:AbstractString} = String[],
        time::Real = 0.0,
        step::Union{Integer, AbstractVector{<:Integer}} = 0,
        ref_ratios::AbstractVector{<:Integer} = Int[],
    )
    vnames = varnames isa Vector{String} ? varnames : String.(varnames)
    st = step isa Integer ? Int(step) : step
    if isempty(ref_ratios)
        return AMReX.write_plotfile(
            String(outdir),
            mfs,
            geoms;
            varnames = vnames,
            time = Float64(time),
            step = st,
            ref_ratio = (2, 2, 2),
        )
    else
        rr = [(Int(r), Int(r), Int(r)) for r in ref_ratios]
        return AMReX.write_plotfile(
            String(outdir),
            mfs,
            geoms;
            varnames = vnames,
            time = Float64(time),
            step = st,
            ref_ratio = rr,
        )
    end
end

function LingXiaoIO.write_amrex_swmf_out(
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
    1 <= active_dims <= 3 || throw(ArgumentError("active_dims must be 1, 2, or 3 (got $active_dims)"))
    fp = String(filepath)
    dom = AMReX.domain(geom)
    rx_d, ry_d, rz_d = AMReX.bounds(dom)
    nx, ny, nz = length(rx_d), length(ry_d), length(rz_d)
    nv = length(varnames)
    ox = 1 - first(rx_d)
    oy = 1 - first(ry_d)
    oz = 1 - first(rz_d)
    dx = AMReX.cell_sizes(geom)
    plo = AMReX.prob_lo_tuple(geom)

    data = zeros(Float64, nx, ny, nz, nv)
    AMReX.each_fab(mf; tiling = false) do _mfi, bx, arr
        rx, ry, rz = AMReX.bounds(bx)
        @inbounds for n in 1:nv, k in rz
            kk = k + oz
            for j in ry
                jj = j + oy
                for i in rx
                    data[i + ox, jj, kk, n] = Float64(arr[i, j, k, n])
                end
            end
        end
    end
    AMReX.parallel_nprocs() > 1 && AMReX.parallel_reduce_sum_real_vec!(vec(data))
    AMReX.parallel_ioprocessor() || return fp

    if active_dims == 1
        xs = range(Float64(plo[1]) + 0.5 * Float64(dx[1]); step = Float64(dx[1]), length = nx)
        vars = [String(varnames[n]) => @view(data[:, 1, 1, n]) for n in 1:nv]
        return write_swmf_out(
            fp, (xs,), vars;
            step = step, time = time, headline = headline, format = format,
        )
    elseif active_dims == 2
        xs = range(Float64(plo[1]) + 0.5 * Float64(dx[1]); step = Float64(dx[1]), length = nx)
        ys = range(Float64(plo[2]) + 0.5 * Float64(dx[2]); step = Float64(dx[2]), length = ny)
        vars = [String(varnames[n]) => @view(data[:, :, 1, n]) for n in 1:nv]
        return write_swmf_out(
            fp, (xs, ys), vars;
            step = step, time = time, headline = headline, format = format,
        )
    else
        xs = range(Float64(plo[1]) + 0.5 * Float64(dx[1]); step = Float64(dx[1]), length = nx)
        ys = range(Float64(plo[2]) + 0.5 * Float64(dx[2]); step = Float64(dx[2]), length = ny)
        zs = range(Float64(plo[3]) + 0.5 * Float64(dx[3]); step = Float64(dx[3]), length = nz)
        vars = [String(varnames[n]) => @view(data[:, :, :, n]) for n in 1:nv]
        return write_swmf_out(
            fp, (xs, ys, zs), vars;
            step = step, time = time, headline = headline, format = format,
        )
    end
end

end # module LingXiaoIOAMReXExt
