# Render the examples into committed documentation pages.
#
# Each script in examples/ is run by Literate (execute = true, CommonMark flavour) and written to
# docs/src/examples/<name>.md with its output and figures beside the page: SVG, unless one of the
# example's SVG figures exceeds 500 KB (a plot of tens of thousands of points), in which case the
# example is rendered again with PNG figures (Plots' `dpi = 150`). Each page
# starts with a header that records the SHA-256 of its source, the commit of the repository, the
# Julia version, the machine, the threads, the date and the run time; docs/check_examples.jl
# compares the recorded SHA-256 with the source and fails when a page is stale. The index
# page docs/src/examples/index.md is written from EXAMPLES below and the run times.
#
#     GKSwstype=100 julia --project=examples docs/render_examples.jl            # all
#     GKSwstype=100 julia --project=examples docs/render_examples.jl W_map    # some
#
# The documentation build (docs/make.jl) uses the committed pages and runs nothing.

using Literate, SHA, Dates, LinearAlgebra
import Plots
Plots.default(dpi = 150)

ENV["GKSwstype"] = "100"     # plots are written to files, no window

const ROOT = normpath(joinpath(@__DIR__, ".."))
const SRC = joinpath(ROOT, "examples")
const OUT = joinpath(ROOT, "docs", "src", "examples")

# name => (what the example shows, what it certifies); the order is the order of the index
const EXAMPLES = [
    "two_grid" => ("The two-grid estimate on four maps, Ulam and hat bases",
                   "the L¹ (Ulam) or L∞ (hat) distance between the computed and the invariant density, on the coarse and on the fine partition"),
    "W_map" => ("A piecewise linear W-shaped map with non-full branches",
                "the L¹ distance between the computed and the invariant density"),
    "Pw_NonMarkov_Ulam" => ("The sources of the bounds on the norms of the powers, on a nonlinear non-Markov map",
                            "the norms of the powers, and the L¹ distance from the invariant density"),
    "Induced_LSV" => ("The induced Liverani-Saussol-Vaienti map (its approximation by finitely many branches)",
                      "the L¹ distance from the invariant density of the approximating map"),
    "lyapunov_lanford" => ("The Lyapunov exponent of the Lanford map",
                           "an enclosure of the Lyapunov exponent"),
    "noisy_system_finer_estimate" => ("A map with additive uniform noise: the generic and the a posteriori bound",
                                      "two bounds on the L¹ distance from the stationary density"),
    "noisy_visualization" => ("Three maps with uniform noise: point cloud, density, spectrum",
                              "nothing: the density and the spectrum are floating-point"),
    "dfly_comparison" => ("The Lasota-Yorke inequalities for the variation, side by side, on six maps",
                          "the pairs (A, B) of each inequality, or the reason it does not apply"),
    "drill_map" => ("The drill map at Λ = 3: its invariant interval, the Rychlik inequality for T⁴, the density on J",
                    "a Lasota-Yorke pair for T⁴, and the L¹ distance between the computed and the invariant density"),
    "BZMap" => ("The Belousov-Zhabotinsky map: its Ulam matrix, and its constants A, C and b",
                "enclosures of A and C, and by a Krawczyk test the unique b in a box"),
    "2DContractingLorenz" => ("The one-dimensional map of the contracting Lorenz flow",
                              "nothing: the map is not expanding"),
    "4x_perturbed_Fourier_coarse_fine_resolvent" => ("Coarse-fine certification on the circle: power norms and resolvents",
                                                      "bounds on the fine weak resolvent and on the distance between Riesz projectors"),
    "resolvent_lift" => ("The resolvent at 1, Fourier and Legendre: the L² Galerkin matrix lifted to the transfer operator",
                         "the L² resolvent of the Galerkin matrix at 1 on mean zero, the strong resolvent of the transfer operator at 1 on mean zero, and the L² resolvent of the matrix on a grid of the plane"),
]

sha256hex(path) = bytes2hex(open(sha256, path))
git(args...) = try readchomp(`git -C $ROOT $args`) catch; "unknown" end

function render(name)
    src = joinpath(SRC, name * ".jl")
    isfile(src) || error("no example $src")
    t0 = now(UTC)
    images() = filter(f -> startswith(f, name * "-") && (endswith(f, ".svg") || endswith(f, ".png")), readdir(OUT))
    foreach(f -> rm(joinpath(OUT, f)), images())          # the figures of an earlier render
    run_once(formats) = @elapsed Literate.markdown(src, OUT; name, execute = true, credit = false,
        flavor = Literate.CommonMarkFlavor(), config = Dict("image_formats" => formats))
    svg = [(MIME("image/svg+xml"), ".svg"), (MIME("image/png"), ".png")]
    png = [(MIME("image/png"), ".png"), (MIME("image/svg+xml"), ".svg")]
    t = run_once(svg)
    if any(f -> endswith(f, ".svg") && filesize(joinpath(OUT, f)) > 500_000, images())
        foreach(f -> rm(joinpath(OUT, f)), images())
        t = run_once(png)
    end
    dirty = isempty(git("status", "--porcelain", "--", "examples", "src", "ext", "Project.toml")) ? "" :
            " (with uncommitted changes in examples/, src/, ext/ or Project.toml)"
    # the source line is for docs/check_examples.jl; Documenter prints a bare HTML comment as
    # text, so it goes in a raw HTML block, which reaches the page as a comment
    # the source link opens the file at the commit the page was rendered from; when the
    # source itself was not committed, at main
    srcref = isempty(git("status", "--porcelain", "--", "examples/$name.jl")) ?
             git("rev-parse", "HEAD") : "main"
    header = """
    ```@raw html
    <!-- source: examples/$name.jl sha256: $(sha256hex(src)) -->
    ```
    !!! info "Rendered output"
        Run on $(gethostname()) on $(Dates.format(t0, "yyyy-mm-dd HH:MM")) UTC, in $(round(t; digits = 1)) s, with Julia $VERSION, $(Threads.nthreads()) Julia threads and $(BLAS.get_num_threads()) BLAS threads, at commit $(git("rev-parse", "--short", "HEAD"))$dirty of the repository. Source: [`examples/$name.jl`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/blob/$srcref/examples/$name.jl), SHA-256 `$(sha256hex(src))`.

    """
    md = joinpath(OUT, name * ".md")
    body = read(md, String)
    # the header goes after the title, the first line of the page
    i = findfirst('\n', body)
    write(md, body[1:i] * "\n" * header * body[nextind(body, i):end])
    println("# rendered $name in $(round(t; digits = 1)) s")
    return t
end

# run times are kept in docs/src/examples/runtimes.toml-like lines, so that rendering one
# example keeps the others' times in the index
const TIMES = joinpath(OUT, "runtimes.txt")
function read_times()
    d = Dict{String,String}()
    isfile(TIMES) || return d
    for l in eachline(TIMES)
        k, v = split(l, '\t'; limit = 2)
        d[k] = v
    end
    d
end

function write_index(times)
    rows = String[]
    for (name, (shows, certifies)) in EXAMPLES
        t = get(times, name, "not rendered")
        push!(rows, "| [$name]($name.md) | $shows | $certifies | $t |")
    end
    write(joinpath(OUT, "index.md"), """
    # Examples

    Each example is a script in
    [`examples/`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/tree/main/examples),
    written for [Literate.jl](https://github.com/fredrikekre/Literate.jl). The pages below were
    produced by running it with `docs/render_examples.jl`; each records the SHA-256 of its source,
    the commit, the Julia version, the machine and the run time, and the documentation build checks
    that the source has not changed since. To run one yourself, from the repository root:

    ```
    julia --project=examples -e 'using Pkg; Pkg.instantiate()'
    GKSwstype=100 julia --project=examples examples/<file>.jl
    ```

    | example | what it shows | what it certifies | run time |
    |---|---|---|---|
    $(join(rows, "\n"))

    The scripts of the numerical experiments of [GalatoloEtAl2023](@cite) are in
    [`examples/GMNP/`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/tree/main/examples/GMNP),
    at the paper's sizes; their
    [README](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/blob/main/examples/GMNP/README.md)
    maps each script to its figure. They are not rendered here.
    """)
end

mkpath(OUT)
names = isempty(ARGS) ? first.(EXAMPLES) : ARGS
times = read_times()
for name in names
    times[name] = string(round(render(name); digits = 1), " s on ", gethostname())
end
open(TIMES, "w") do io
    for (k, v) in sort(collect(times))
        println(io, k, '\t', v)
    end
end
write_index(times)
