using Documenter
using GRN

makedocs(
    sitename = "GRN",
    modules = [GRN],
    format = Documenter.HTML(),
    pages = ["Home" => "index.md", "API" => "api.md"],
    checkdocs = :exports,
    repo = Remotes.GitHub("BgroveP", "GRN.jl"),
)

deploydocs(repo = "github.com/BgroveP/GRN.jl.git", push_preview = true)
