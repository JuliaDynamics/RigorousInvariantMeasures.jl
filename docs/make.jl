using RigorousInvariantMeasures
using Documenter
using DocumenterCitations
using Literate

# The examples, written for Literate, become pages in docs/src/generated. With
# RIM_DOCS_RUN_EXAMPLES=true in the environment, EXAMPLES are run by Documenter while it builds
# the page (their @example blocks), with their output and figures; SHOWN are only shown, being
# too slow for a documentation build. Without it (the default, and on CI, where the runners
# have too little memory for them) every example is shown as code and none is run:
#
#     RIM_DOCS_RUN_EXAMPLES=true julia --project=docs docs/make.jl
ENV["GKSwstype"] = "100"   # plots are written to files, no window
const RUN_EXAMPLES = get(ENV, "RIM_DOCS_RUN_EXAMPLES", "false") == "true"
const EXAMPLES_DIR = joinpath(@__DIR__, "..", "examples")
const GENERATED = joinpath(@__DIR__, "src", "generated")
const EXAMPLES = ["two_grid", "Pw_NonMarkov_Ulam", "Induced_LSV", "lyapunov_lanford",
                  "noisy_system_finer_estimate", "noisy_visualization", "BZMap",
                  "2DContractingLorenz"]
const SHOWN = ["4x_perturbed_Fourier_coarse_fine_resolvent"]
for name in EXAMPLES
    Literate.markdown(joinpath(EXAMPLES_DIR, name * ".jl"), GENERATED; name,
                      documenter = RUN_EXAMPLES, execute = false, credit = false)
end
for name in SHOWN
    Literate.markdown(joinpath(EXAMPLES_DIR, name * ".jl"), GENERATED; name, documenter = false,
                      execute = false, credit = false)
end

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
            "Accessories" => "api.md",
        ],
        "Examples" => ["Overview" => "examples.md",
                       ["generated/$(n).md" for n in [EXAMPLES; SHOWN]]...],
        "References" => "references.md",
    ],
)

deploydocs(;
    repo = "github.com/JuliaDynamics/RigorousInvariantMeasures.jl",
    #versions = ["stable" => "v^", "v#.#", devurl => devurl],
    devbranch = "main",
)
