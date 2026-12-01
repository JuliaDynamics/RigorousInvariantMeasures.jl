using RigorousInvariantMeasures
using Documenter
using DocumenterCitations

# The example pages are rendered ahead of time by docs/render_examples.jl, which runs each
# script in examples/ and commits its output to docs/src/examples/; this build runs nothing.
# docs/check_examples.jl, run on CI before the build, fails if a page is older than its source.
ENV["GKSwstype"] = "100"   # plots are written to files, no window
const EXAMPLE_PAGES = let dir = joinpath(@__DIR__, "src", "examples")
    order = ["two_grid", "W_map", "Pw_NonMarkov_Ulam", "Induced_LSV", "lyapunov_lanford",
             "noisy_system_finer_estimate", "noisy_visualization", "dfly_comparison",
             "drill_map", "BZMap",
             "2DContractingLorenz", "4x_perturbed_Fourier_coarse_fine_resolvent"]
    ["examples/$(n).md" for n in order if isfile(joinpath(dir, n * ".md"))]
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
    repo = Remotes.GitHub("JuliaDynamics", "RigorousInvariantMeasures.jl"),
    checkdocs = :exports,
    format = Documenter.HTML(;
        canonical = "https://juliadynamics.github.io/RigorousInvariantMeasures.jl",
        edit_link = "main",
        assets = String[],
        prettyurls = true,
    ),
    pages = [
        "Home" => "index.md",
        "Getting started" => "getting_started.md",
        "Tutorials" => [
            "The Ulam basis" => "tutorial_ulam.md",
            "The hat basis and the coarse-fine scheme" => "userguide.md",
            "The Fourier basis" => "tutorial_fourier.md",
        ],
        "How-to" => [
            "Choosing a basis" => "choosing_basis.md",
            "Maps with noise" => "noise.md",
            "Define a dynamic" => "dynamics.md",
            "Observables and Lyapunov exponents" => "Observables.md",
            "Interval results" => "intervalarithmetic.md",
            "Examples" => ["Overview" => "examples/index.md", EXAMPLE_PAGES...],
            "Plotting and appearance" => "appearance.md",
            "Optional packages" => "extensions.md",
            "Implement a new basis" => "implementingnewbasis.md",
        ],
        "Theory" => [
            "Background" => "background.md",
            "The abstract setting" => "theory_setting.md",
            "The error of the fixed point" => "theory_fixed_point.md",
            "Norms of powers and the coarse-fine scheme" => "theory_norms_of_powers.md",
            "The Ulam and the hat discretizations" => "theory_ulam_hat.md",
            "A Bestiary of Banach Spaces" => "lasota_yorke.md",
            "Spectral certification" => "spectral.md",
            "Analytic geometry and the Legendre basis" => "Analytic.md",
            "The Fourier scheme in W^{k,1}" => "SobolevFourier.md",
            "Rigorous rounding" => "rounding.md",
        ],
        "Proofs" => [
            "Index" => "proofs/index.md",
            "The strong norm of the fixed point" => "proofs/gmnp_cor2_6.md",
            "The Lasota-Yorke inequality of the discretized operator" => "proofs/gmnp_cor2_18.md",
            "The a posteriori bound on the fixed point" => "proofs/gmnp_thm3_4.md",
            "A computed vector that is not normalised" => "proofs/normalisation.md",
            "The exchanged estimate" => "proofs/exchanged.md",
            "The iterated Lasota-Yorke inequality" => "proofs/gmnp_thm4_1.md",
            "The coarse-fine estimate" => "proofs/gmnp_thm4_5.md",
            "Computing the norms of powers" => "proofs/gmnp_sec8.md",
            "The constants of the Ulam and the hat projections" => "proofs/gmnp_ulam_hat.md",
            "The strong resolvent of L" => "proofs/nisoli_a7.md",
            "The weak resolvent of a finer discretization" => "proofs/nisoli_a14.md",
            "Lasota-Yorke inequalities" => "proofs/dfly.md",
        ],
        "API reference" => [
            "Dynamics" => "Dynamic.md",
            "Bases" => "Basis.md",
            "Assembly" => "GenericAssembler.md",
            "Estimates and DFLY" => "GenericEstimate.md",
            "Norms" => "Norms.md",
            "Norms of powers" => "NormsOfPowers.md",
            "Noise" => "NoiseKernel.md",
            "Transfer operators at a point and matrix-free" => "jets_matrixfree.md",
            "Utilities" => "api.md",
        ],
        "References" => "references.md",
        "Developer notes" => "developer.md",
    ],
)

deploydocs(;
    repo = "github.com/JuliaDynamics/RigorousInvariantMeasures.jl",
    #versions = ["stable" => "v^", "v#.#", devurl => devurl],
    devbranch = "main",
)
