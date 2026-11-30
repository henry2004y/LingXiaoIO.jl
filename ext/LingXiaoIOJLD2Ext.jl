module LingXiaoIOJLD2Ext

using JLD2: JLD2
using LingXiaoIO: LingXiaoIO

function _save_checkpoint_atomic(write_fn, filepath::AbstractString)
    fp = String(filepath)
    dir = dirname(abspath(fp))
    mkpath(dir)
    tag = string(getpid(), "_", time_ns())
    tmp = joinpath(dir, ".tmp_" * basename(fp) * "_" * tag * ".jld2")
    try
        JLD2.jldopen(tmp, "w") do file
            write_fn(file)
        end
        mv(tmp, fp; force = true)
    catch
        rm(tmp; force = true)
        rethrow()
    end
    return fp
end

function LingXiaoIO.save_checkpoint(filepath::AbstractString, data::AbstractDict{<:AbstractString})
    return _save_checkpoint_atomic(filepath) do file
        for (k, v) in data
            file[String(k)] = v
        end
    end
end

function LingXiaoIO.save_checkpoint(filepath::AbstractString, pairs::Pair...)
    return _save_checkpoint_atomic(filepath) do file
        for p in pairs
            file[String(first(p))] = last(p)
        end
    end
end

function LingXiaoIO.load_checkpoint(filepath::AbstractString)
    return JLD2.load(String(filepath))::Dict{String, Any}
end

end # module LingXiaoIOJLD2Ext
