module LingXiaoIOReadVTKExt

using LingXiaoIO: LingXiaoIO
using ReadVTK: ReadVTK

function _read_vtk_rectilinear(filepath::AbstractString)
    return ReadVTK.VTKFile(String(filepath))
end

end # module LingXiaoIOReadVTKExt
