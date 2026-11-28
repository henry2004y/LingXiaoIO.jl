module LingXiaoIOJLD2Ext

using JLD2: JLD2
using LingXiaoIO: LingXiaoIO

function LingXiaoIO.save_checkpoint(filepath::AbstractString, data::AbstractDict{<:AbstractString})
    fp = String(filepath)
    mkpath(dirname(abspath(fp)))
    JLD2.jldopen(fp, "w") do file
        for (k, v) in data
            file[String(k)] = v
        end
    end
    return fp
end

function LingXiaoIO.save_checkpoint(filepath::AbstractString, pairs::Pair...)
    fp = String(filepath)
    mkpath(dirname(abspath(fp)))
    JLD2.jldopen(fp, "w") do file
        for p in pairs
            file[String(first(p))] = last(p)
        end
    end
    return fp
end

function LingXiaoIO.load_checkpoint(filepath::AbstractString)
    return JLD2.load(String(filepath))::Dict{String, Any}
end

end # module LingXiaoIOJLD2Ext
