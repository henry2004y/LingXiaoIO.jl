module LingXiaoIOMPIExt

using LingXiaoIO: LingXiaoIO
using MPI: MPI

function _mpi_reduce_swmf_arrays!(
        data_arrays::AbstractVector{<:AbstractArray{T}};
        root::Integer = 0,
        comm::MPI.Comm = MPI.COMM_WORLD,
    ) where {T}
    for arr in data_arrays
        MPI.Reduce!(arr, +, comm; root = Int(root))
    end
    return data_arrays
end

end # module LingXiaoIOMPIExt
