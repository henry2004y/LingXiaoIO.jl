using Documenter
using DocumenterVitepress
using LingXiaoIO

DocMeta.setdocmeta!(
    LingXiaoIO,
    :DocTestSetup,
    :(using LingXiaoBase, LingXiaoIO);
    recursive = true,
)

makedocs(;
    modules = [LingXiaoIO],
    authors = "Hongyang Zhou <hyzhou@umich.edu> and contributors",
    repo = Remotes.GitHub("henry2004y", "LingXiaoIO.jl"),
    sitename = "LingXiaoIO.jl",
    format = DocumenterVitepress.MarkdownVitepress(;
        repo = "github.com/henry2004y/LingXiaoIO.jl",
        devbranch = "main",
        devurl = "dev",
        build_vitepress = get(ENV, "BUILD_VITEPRESS", "true") == "true",
    ),
    pages = [
        "Home" => "index.md",
        "Manual" => [
            "Getting Started" => "getting_started.md",
            "Scheduling & Callbacks" => "scheduling_callbacks.md",
            "SWMF .out Format" => "swmf_out.md",
            "Crustal Coefficients" => "crustal.md",
            "Optional Extensions" => "extensions.md",
        ],
        "API Reference" => "api.md",
    ],
    checkdocs = :exports,
    warnonly = false,
)

DocumenterVitepress.deploydocs(;
    repo = "github.com/henry2004y/LingXiaoIO.jl",
    target = joinpath(@__DIR__, "build"),
    branch = "gh-pages",
    devbranch = "main",
    push_preview = true,
)
