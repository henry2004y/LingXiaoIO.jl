module LingXiaoIOVTKExt

using LingXiaoIO: LingXiaoIO
using WriteVTK: WriteVTK

function LingXiaoIO.write_vtk_rectilinear(
        prefix::AbstractString,
        coords::Tuple{Vararg{AbstractVector}},
        fields::AbstractVector{<:Pair{<:AbstractString, <:AbstractArray}};
        time::Union{Nothing, Real} = nothing,
    )
    p = String(prefix)
    mkpath(dirname(abspath(p)))
    outfiles = WriteVTK.vtk_grid(p, coords...) do vtk
        for (name, arr) in fields
            vtk[String(name)] = arr
        end
        if time !== nothing
            vtk["time"] = Float64(time)
        end
    end
    return outfiles
end

end # module LingXiaoIOVTKExt
