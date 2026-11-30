module LingXiaoIOVTKExt

using LingXiaoIO: LingXiaoIO
using WriteVTK: WriteVTK

function _populate_vtk!(vtk, fields, time::Union{Nothing, Real})
    for (name, arr) in fields
        vtk[String(name)] = arr
    end
    if time !== nothing
        vtk["time"] = Float64(time)
    end
    return nothing
end

function LingXiaoIO.write_vtk_rectilinear(
        prefix::AbstractString,
        coords::Tuple{Vararg{AbstractVector}},
        fields::AbstractVector{<:Pair{<:AbstractString, <:AbstractArray}};
        time::Union{Nothing, Real} = nothing,
    )
    p = String(prefix)
    mkpath(dirname(abspath(p)))
    outfiles = WriteVTK.vtk_grid(p, coords...) do vtk
        _populate_vtk!(vtk, fields, time)
    end
    return outfiles
end

function LingXiaoIO.write_pvtr_rectilinear(
        prefix::AbstractString,
        coords::Tuple{Vararg{AbstractVector}},
        fields::AbstractVector{<:Pair{<:AbstractString, <:AbstractArray}};
        part::Integer,
        extents,
        ismain::Bool = (part == 1),
        time::Union{Nothing, Real} = nothing,
    )
    p = String(prefix)
    mkpath(dirname(abspath(p)))
    outfiles = WriteVTK.pvtk_grid(p, coords...; part = Int(part), extents = extents, ismain = ismain) do vtk
        _populate_vtk!(vtk, fields, time)
    end
    return outfiles
end

function LingXiaoIO.paraview_collection(f::Function, pvd_path::AbstractString; append::Bool = false)
    p = String(pvd_path)
    mkpath(dirname(abspath(p)))
    return WriteVTK.paraview_collection(f, p; append = append)
end

function LingXiaoIO.paraview_collection(pvd_path::AbstractString; append::Bool = false)
    p = String(pvd_path)
    mkpath(dirname(abspath(p)))
    return WriteVTK.paraview_collection(p; append = append)
end

end # module LingXiaoIOVTKExt
