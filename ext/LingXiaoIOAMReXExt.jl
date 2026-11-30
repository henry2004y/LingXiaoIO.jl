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

function _infer_plotfile_ref_ratio(g_crse::AMReX.JlGeometry, g_fine::AMReX.JlGeometry)
    dc = AMReX.bounds(AMReX.domain(g_crse))
    df = AMReX.bounds(AMReX.domain(g_fine))
    return ntuple(3) do d
        nc = length(dc[d])
        nf = length(df[d])
        nc <= 1 && return 1
        return max(1, fld(nf, nc))
    end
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
    length(mfs) == length(geoms) || throw(
        ArgumentError("mfs ($(length(mfs))) and geoms ($(length(geoms))) must have the same length"),
    )
    vnames = varnames isa Vector{String} ? varnames : String.(varnames)
    st = step isa Integer ? Int(step) : step
    nlev = length(mfs)
    if isempty(ref_ratios)
        rr = nlev <= 1 ? NTuple{3, Int}[] :
            [_infer_plotfile_ref_ratio(geoms[l], geoms[l + 1]) for l in 1:(nlev - 1)]
        return AMReX.write_plotfile(
            String(outdir),
            mfs,
            geoms;
            varnames = vnames,
            time = Float64(time),
            step = st,
            ref_ratio = nlev == 1 ? (2, 2, 2) : rr,
        )
    else
        length(ref_ratios) == max(nlev - 1, 0) || throw(
            ArgumentError("length(ref_ratios) ($(length(ref_ratios))) must equal length(mfs) - 1 ($(max(nlev - 1, 0)))"),
        )
        rr = [
            begin
                    r = Int(ref_ratios[l])
                    inferred = _infer_plotfile_ref_ratio(geoms[l], geoms[l + 1])
                    (
                        inferred[1] == 1 && length(AMReX.bounds(AMReX.domain(geoms[l]))[1]) <= 1 ? 1 : r,
                        inferred[2] == 1 && length(AMReX.bounds(AMReX.domain(geoms[l]))[2]) <= 1 ? 1 : r,
                        inferred[3] == 1 && length(AMReX.bounds(AMReX.domain(geoms[l]))[3]) <= 1 ? 1 : r,
                    )
                end for l in 1:(nlev - 1)
        ]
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
    nv = length(varnames)
    nc = Int(AMReX.n_comp(mf))
    1 <= nv <= nc || throw(ArgumentError("varnames length ($nv) must be in 1:$nc"))
    ba_mf = AMReX.box_array(mf)
    if Int(AMReX.size(ba_mf)) > 0
        b0 = AMReX.get_box(ba_mf, Int32(0))
        (AMReX.is_nodal(b0, Int32(0)) || AMReX.is_nodal(b0, Int32(1)) || AMReX.is_nodal(b0, Int32(2))) &&
            throw(ArgumentError("write_amrex_swmf_out requires cell-centered MultiFab"))
    end
    fp = String(filepath)
    dom = AMReX.domain(geom)
    rx_d, ry_d, rz_d = AMReX.bounds(dom)
    nx, ny, nz = length(rx_d), length(ry_d), length(rz_d)
    ox = 1 - first(rx_d)
    oy = 1 - first(ry_d)
    oz = 1 - first(rz_d)
    dx = AMReX.cell_sizes(geom)
    plo = AMReX.prob_lo_tuple(geom)

    ny_out = active_dims >= 2 ? ny : 1
    nz_out = active_dims == 3 ? nz : 1
    data = zeros(Float64, nx, ny_out, nz_out, nv)
    k0_dom = first(rz_d)
    j0_dom = first(ry_d)
    AMReX.each_fab(mf; tiling = false) do _mfi, bx, arr
        rx, ry, rz = AMReX.bounds(bx)
        krange = active_dims == 3 ? rz : (k0_dom in rz ? (k0_dom:k0_dom) : (1:0))
        jrange = active_dims >= 2 ? ry : (j0_dom in ry ? (j0_dom:j0_dom) : (1:0))
        @inbounds for n in 1:nv, k in krange
            kk = active_dims == 3 ? (k + oz) : 1
            for j in jrange
                jj = active_dims >= 2 ? (j + oy) : 1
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
