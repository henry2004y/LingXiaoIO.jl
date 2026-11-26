module LingXiaoIOJLD2Ext

using JLD2: JLD2
using LingXiaoIO: LingXiaoIO

function _save_checkpoint(filepath::AbstractString, data::AbstractDict{<:AbstractString})
    mkpath(dirname(abspath(String(filepath))))
    JLD2.jldopen(String(filepath), "w") do file
        for (k, v) in data
            file[String(k)] = v
        end
    end
    return String(filepath)
end

function _save_checkpoint(filepath::AbstractString, pairs::Pair...)
    return _save_checkpoint(filepath, Dict(String(first(p)) => last(p) for p in pairs))
end

function _load_checkpoint(filepath::AbstractString)
    return JLD2.load(String(filepath))
end

end # module LingXiaoIOJLD2Ext
