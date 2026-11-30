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

function _resolve_plotfile_ref_ratios(
        geoms::AbstractVector{<:AMReX.JlGeometry},
        ref_ratios::AbstractVector{<:Integer},
    )
    nlev = length(geoms)
    if isempty(ref_ratios)
        return nlev <= 1 ? (2, 2, 2) :
            [_infer_plotfile_ref_ratio(geoms[l], geoms[l + 1]) for l in 1:(nlev - 1)]
    end
    length(ref_ratios) == max(nlev - 1, 0) || throw(
        ArgumentError("length(ref_ratios) ($(length(ref_ratios))) must equal length(mfs) - 1 ($(max(nlev - 1, 0)))"),
    )
    return [
        begin
            r = Int(ref_ratios[l])
            inferred = _infer_plotfile_ref_ratio(geoms[l], geoms[l + 1])
            dom_b = AMReX.bounds(AMReX.domain(geoms[l]))
            (
                inferred[1] == 1 && length(dom_b[1]) <= 1 ? 1 : r,
                inferred[2] == 1 && length(dom_b[2]) <= 1 ? 1 : r,
                inferred[3] == 1 && length(dom_b[3]) <= 1 ? 1 : r,
            )
        end for l in 1:(nlev - 1)
    ]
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
    rr = _resolve_plotfile_ref_ratios(geoms, ref_ratios)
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

function LingXiaoIO.write_amrex_plotfile_hdf5(
        outdir::AbstractString,
        mf::AMReX.JlMultiFab,
        geom::AMReX.JlGeometry;
        varnames::AbstractVector{<:AbstractString} = String[],
        time::Real = 0.0,
        step::Integer = 0,
        ref_ratios::AbstractVector{<:Integer} = Int[],
        compression::AbstractString = "None@0",
    )
    vnames = varnames isa Vector{String} ? varnames : String.(varnames)
    return AMReX.write_plotfile_hdf5(
        String(outdir),
        mf,
        geom;
        varnames = vnames,
        time = Float64(time),
        step = Int(step),
        compression = String(compression),
    )
end

function LingXiaoIO.write_amrex_plotfile_hdf5(
        outdir::AbstractString,
        mfs::AbstractVector{<:AMReX.JlMultiFab},
        geoms::AbstractVector{<:AMReX.JlGeometry};
        varnames::AbstractVector{<:AbstractString} = String[],
        time::Real = 0.0,
        step::Union{Integer, AbstractVector{<:Integer}} = 0,
        ref_ratios::AbstractVector{<:Integer} = Int[],
        compression::AbstractString = "None@0",
    )
    length(mfs) == length(geoms) || throw(
        ArgumentError("mfs ($(length(mfs))) and geoms ($(length(geoms))) must have the same length"),
    )
    vnames = varnames isa Vector{String} ? varnames : String.(varnames)
    st = step isa Integer ? Int(step) : step
    rr = _resolve_plotfile_ref_ratios(geoms, ref_ratios)
    return AMReX.write_plotfile_hdf5(
        String(outdir),
        mfs,
        geoms;
        varnames = vnames,
        time = Float64(time),
        step = st,
        ref_ratio = rr,
        compression = String(compression),
    )
end

function LingXiaoIO.save_amr_hierarchy(
        dir::AbstractString,
        amr::AMReX.JlAmrCore;
        n_levels::Union{Nothing, Integer} = nothing,
    )::String
    d = String(dir)
    hdr = joinpath(d, "AMRHierarchy")
    nlev = n_levels === nothing ? Int(AMReX.finest_level(amr)) + 1 : Int(n_levels)
    nlev >= 1 || throw(ArgumentError("n_levels must be >= 1 (got $nlev)"))
    if AMReX.parallel_ioprocessor()
        mkpath(d)
        tmp = joinpath(d, ".tmp_AMRHierarchy_$(getpid())_$(time_ns())")
        try
            open(tmp, "w") do io
                println(io, "version = 1")
                println(io, "n_levels = ", nlev)
                for lev in 0:(nlev - 1)
                    ba = AMReX.box_array(amr, Int32(lev))
                    nb = Int(AMReX.size(ba))
                    println(io, "level_", lev, "_nboxes = ", nb)
                    for b in 0:(nb - 1)
                        rx, ry, rz = AMReX.bounds(AMReX.get_box(ba, Int32(b)))
                        println(
                            io,
                            "level_", lev, "_box_", b, " = ",
                            first(rx), " ", first(ry), " ", first(rz), " ",
                            last(rx), " ", last(ry), " ", last(rz),
                        )
                    end
                end
            end
            mv(tmp, hdr; force = true)
        catch
            rm(tmp; force = true)
            rethrow()
        end
    end
    AMReX.parallel_barrier()
    return hdr
end

function LingXiaoIO.restore_amr_hierarchy!(amr::AMReX.JlAmrCore, dir::AbstractString)::Int
    hdr = joinpath(String(dir), "AMRHierarchy")
    isfile(hdr) || throw(ArgumentError("AMRHierarchy file not found: $hdr"))
    meta = Dict{String, String}()
    for line in eachline(hdr)
        s = strip(line)
        isempty(s) && continue
        parts = split(s, '='; limit = 2)
        length(parts) == 2 && (meta[strip(parts[1])] = strip(parts[2]))
    end
    nlev = parse(Int, meta["n_levels"])
    nlev >= 1 || throw(ArgumentError("Invalid AMRHierarchy n_levels=$nlev"))
    maxlev = Int(AMReX.max_level(amr))
    nlev - 1 <= maxlev || throw(
        ArgumentError("Checkpoint n_levels=$nlev exceeds target AmrCore max_level+1=$(maxlev + 1)"),
    )
    for lev in 0:(nlev - 1)
        nb = parse(Int, meta["level_$(lev)_nboxes"])
        boxes = AMReX.JlBox[]
        sizehint!(boxes, nb)
        for b in 0:(nb - 1)
            toks = split(meta["level_$(lev)_box_$(b)"])
            length(toks) == 6 || throw(ArgumentError("Malformed box entry level_$(lev)_box_$(b)"))
            push!(
                boxes,
                AMReX.Box(
                    parse(Int, toks[1]), parse(Int, toks[2]), parse(Int, toks[3]),
                    parse(Int, toks[4]), parse(Int, toks[5]), parse(Int, toks[6]),
                ),
            )
        end
        ba = AMReX.BoxArray(boxes)
        dm = AMReX.DistributionMapping(ba)
        AMReX.set_box_array!(amr, Int32(lev), ba)
        AMReX.set_dmap!(amr, Int32(lev), dm)
    end
    AMReX.set_finest_level!(amr, Int32(nlev - 1))
    return nlev
end

function LingXiaoIO.write_level_mfs!(
        dir::AbstractString,
        mfs::AbstractVector{<:AMReX.JlMultiFab},
        name::AbstractString,
    )::String
    d = String(dir)
    nm = String(name)
    for lev in 0:(length(mfs) - 1)
        AMReX.vismf_write(mfs[lev + 1], joinpath(d, "Level_$(lev)", nm))
    end
    return d
end

function LingXiaoIO.write_level_mfs!(
        dir::AbstractString,
        mf::AMReX.JlMultiFab,
        name::AbstractString;
        lev::Integer = 0,
    )::String
    d = String(dir)
    AMReX.vismf_write(mf, joinpath(d, "Level_$(Int(lev))", String(name)))
    return d
end

function LingXiaoIO.read_level_mfs!(
        mfs::AbstractVector{<:AMReX.JlMultiFab},
        dir::AbstractString,
        name::AbstractString,
    )
    d = String(dir)
    nm = String(name)
    for lev in 0:(length(mfs) - 1)
        AMReX.vismf_read!(mfs[lev + 1], joinpath(d, "Level_$(lev)", nm))
    end
    return mfs
end

function LingXiaoIO.read_level_mfs!(
        mf::AMReX.JlMultiFab,
        dir::AbstractString,
        name::AbstractString;
        lev::Integer = 0,
    )
    AMReX.vismf_read!(mf, joinpath(String(dir), "Level_$(Int(lev))", String(name)))
    return mf
end

function _swmf_axis_range(coords::Vector{Float64}, lo::Union{Nothing, Real}, hi::Union{Nothing, Real})::UnitRange{Int}
    (lo === nothing || hi === nothing) && return 1:length(coords)
    lo_f = Float64(lo)
    hi_f = Float64(hi)
    i1 = findfirst(c -> lo_f <= c <= hi_f, coords)
    i1 === nothing && return 1:length(coords)
    i2 = findlast(c -> lo_f <= c <= hi_f, coords)
    return i1:i2
end

function _accumulate_amrex_swmf_out!(
        data::Array{Float64, 4},
        counts::Array{Float64, 3},
        mf::AMReX.JlMultiFab,
        active_dims::Int,
        nv::Int,
        ox::Int,
        oy::Int,
        oz::Int,
        j0_dom::Int,
        k0_dom::Int,
    )
    AMReX.each_fab(mf; tiling = false) do _mfi, bx, arr
        rx, ry, rz = AMReX.bounds(bx)
        krange = active_dims == 3 ? rz : (k0_dom in rz ? (k0_dom:k0_dom) : (1:0))
        jrange = active_dims >= 2 ? ry : (j0_dom in ry ? (j0_dom:j0_dom) : (1:0))
        @inbounds for k in krange
            kk = active_dims == 3 ? (k + oz) : 1
            for j in jrange
                jj = active_dims >= 2 ? (j + oy) : 1
                for i in rx
                    ii = i + ox
                    counts[ii, jj, kk] += 1.0
                    for n in 1:nv
                        data[ii, jj, kk, n] += Float64(arr[i, j, k, n])
                    end
                end
            end
        end
    end
    return nothing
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
        params::AbstractVector{<:Pair{<:AbstractString, <:Real}} = Pair{String, Float64}[],
        plot_min::Union{Nothing, NTuple{3, Real}} = nothing,
        plot_max::Union{Nothing, NTuple{3, Real}} = nothing,
        header_width::Integer = 79,
    )::String
    1 <= active_dims <= 3 || throw(ArgumentError("active_dims must be 1, 2, or 3 (got $active_dims)"))
    nv = length(varnames)
    nc = Int(AMReX.n_comp(mf))
    1 <= nv <= nc || throw(ArgumentError("varnames length ($nv) must be in 1:$nc"))

    nodal_x = false
    nodal_y = false
    nodal_z = false
    ba_mf = AMReX.box_array(mf)
    if Int(AMReX.size(ba_mf)) > 0
        b0 = AMReX.get_box(ba_mf, Int32(0))
        nodal_x = AMReX.is_nodal(b0, Int32(0))
        nodal_y = AMReX.is_nodal(b0, Int32(1))
        nodal_z = AMReX.is_nodal(b0, Int32(2))
    end

    fp = String(filepath)
    dom = AMReX.domain(geom)
    rx_d, ry_d, rz_d = AMReX.bounds(dom)
    nx = length(rx_d) + (nodal_x ? 1 : 0)
    ny = length(ry_d) + (nodal_y ? 1 : 0)
    nz = length(rz_d) + (nodal_z ? 1 : 0)
    ox = 1 - first(rx_d)
    oy = 1 - first(ry_d)
    oz = 1 - first(rz_d)
    dx = AMReX.cell_sizes(geom)
    plo = AMReX.prob_lo_tuple(geom)

    ny_out = active_dims >= 2 ? ny : 1
    nz_out = active_dims == 3 ? nz : 1
    data = zeros(Float64, nx, ny_out, nz_out, nv)
    counts = zeros(Float64, nx, ny_out, nz_out)
    k0_dom = first(rz_d)
    j0_dom = first(ry_d)
    if AMReX.is_device_accessible(mf)
        host_mf = AMReX.pinned_multifab(mf; nghost = 0)
        AMReX.copy_mf_to_host!(host_mf, mf; nghost = 0)
        _accumulate_amrex_swmf_out!(data, counts, host_mf, active_dims, nv, ox, oy, oz, j0_dom, k0_dom)
    else
        _accumulate_amrex_swmf_out!(data, counts, mf, active_dims, nv, ox, oy, oz, j0_dom, k0_dom)
    end
    if AMReX.parallel_nprocs() > 1
        AMReX.parallel_reduce_sum_real_vec!(vec(data))
        AMReX.parallel_reduce_sum_real_vec!(vec(counts))
    end
    AMReX.parallel_ioprocessor() || return fp

    @inbounds for kk in 1:nz_out, jj in 1:ny_out, ii in 1:nx
        c = counts[ii, jj, kk]
        if c > 1.0
            inv_c = inv(c)
            for n in 1:nv
                data[ii, jj, kk, n] *= inv_c
            end
        end
    end

    off_x = nodal_x ? 0.0 : 0.5
    off_y = nodal_y ? 0.0 : 0.5
    off_z = nodal_z ? 0.0 : 0.5
    xs_all = [Float64(plo[1]) + (first(rx_d) + idx - 1 + off_x) * Float64(dx[1]) for idx in 1:nx]
    ys_all = [Float64(plo[2]) + (first(ry_d) + idx - 1 + off_y) * Float64(dx[2]) for idx in 1:ny]
    zs_all = [Float64(plo[3]) + (first(rz_d) + idx - 1 + off_z) * Float64(dx[3]) for idx in 1:nz]

    ix = _swmf_axis_range(xs_all, plot_min === nothing ? nothing : plot_min[1], plot_max === nothing ? nothing : plot_max[1])
    iy = _swmf_axis_range(ys_all, plot_min === nothing ? nothing : plot_min[2], plot_max === nothing ? nothing : plot_max[2])
    iz = _swmf_axis_range(zs_all, plot_min === nothing ? nothing : plot_min[3], plot_max === nothing ? nothing : plot_max[3])

    if active_dims == 1
        vars = [String(varnames[n]) => @view(data[ix, 1, 1, n]) for n in 1:nv]
        return write_swmf_out(
            fp, (@view(xs_all[ix]),), vars;
            step = step, time = time, headline = headline, params = params,
            format = format, header_width = header_width,
        )
    elseif active_dims == 2
        vars = [String(varnames[n]) => @view(data[ix, iy, 1, n]) for n in 1:nv]
        return write_swmf_out(
            fp, (@view(xs_all[ix]), @view(ys_all[iy])), vars;
            step = step, time = time, headline = headline, params = params,
            format = format, header_width = header_width,
        )
    else
        vars = [String(varnames[n]) => @view(data[ix, iy, iz, n]) for n in 1:nv]
        return write_swmf_out(
            fp, (@view(xs_all[ix]), @view(ys_all[iy]), @view(zs_all[iz])), vars;
            step = step, time = time, headline = headline, params = params,
            format = format, header_width = header_width,
        )
    end
end

end # module LingXiaoIOAMReXExt
