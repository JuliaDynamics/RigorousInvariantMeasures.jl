using RigorousInvariantMeasures
using Documenter
using DocumenterCitations

# The bibliography: cite as [Key](@cite) or [Key; Theorem 7.2](@cite) in a page or a docstring.
const BIB = CitationBibliography(joinpath(@__DIR__, "src", "refs.bib"); style = :authoryear)

DocMeta.setdocmeta!(
    RigorousInvariantMeasures,
    :DocTestSetup,
    :(using RigorousInvariantMeasures);
    recursive = true,
)

makedocs(;
    plugins = [BIB],
    modules = [RigorousInvariantMeasures],
    authors = "Isaia Nisoli <nisoli@im.ufrj.br> and contributors",
    sitename = "RigorousInvariantMeasures.jl",
    format = Documenter.HTML(;
        canonical = "https://juliadynamics.github.io/RigorousInvariantMeasures.jl",
        edit_link = "main",
        assets = String[],
        prettyurls = true,
    ),
    pages = [
        "Home" => "index.md",
        "Background" => "background.md",
        "User guide" => [
            "General usage" => "userguide.md",
            "Implementing a new basis" => "implementingnewbasis.md",
            "IntervalArithmetic 1.0 idioms" => "intervalarithmetic.md",
        ],
        "Interface" => [
            "Basis" => "Basis.md",
            "Dynamic" => "Dynamic.md",
            "Generic assembler interface" => "GenericAssembler.md",
            "Generic estimate interface" => "GenericEstimate.md",
            "Norms and norm bounds" => "Norms.md",
            "Norms of powers" => "NormsOfPowers.md",
            "Noise Kernel" => "NoiseKernel.md",
            "Plotting" => "plotting.md",
            "Observables" => "Observables.md",
            "Analytic geometry and the Legendre basis" => "Analytic.md",
            "The transfer operator at a point" => "TransferJets.md",
            "Matrix-free transfer and Koopman operators" => "MatrixFree.md",
            "The Fourier scheme in W^{k,1}" => "SobolevFourier.md",
            "The spectral gap of the discretized operator" => "SpectralGap.md",
            "Accessories" => "api.md",
        ],
        "Theory" => [
            "A Bestiary of Banach Spaces" => "bestiary.md",
            "Lasota-Yorke inequalities: the proofs" => "dfly_proofs.md",
        ],
        "Examples" => "examples.md",
        "References" => "references.md",
    ],
)

deploydocs(;
    repo = "github.com/JuliaDynamics/RigorousInvariantMeasures.jl",
    #versions = ["stable" => "v^", "v#.#", devurl => devurl],
    devbranch = "main",
)
