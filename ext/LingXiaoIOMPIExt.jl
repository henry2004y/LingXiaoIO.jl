module LingXiaoIOMPIExt

using LingXiaoIO: LingXiaoIO
using MPI: MPI

function LingXiaoIO.mpi_reduce_swmf_arrays!(
        data_arrays::AbstractVector{<:AbstractArray};
        root::Integer = 0,
        comm::Union{Nothing, MPI.Comm} = nothing,
    )
    c = comm === nothing ? MPI.COMM_WORLD : comm
    r = Int(root)
    for arr in data_arrays
        MPI.Reduce!(arr, +, c; root = r)
    end
    return data_arrays
end

end # module LingXiaoIOMPIExt
