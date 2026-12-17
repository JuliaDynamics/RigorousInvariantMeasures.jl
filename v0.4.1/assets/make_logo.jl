# The logo of the documentation: the certified enclosures of the annealed Lyapunov exponent
# of Example 3 of SelfConsistentExperiments.jl (the map with a flat critical point under
# additive Gaussian noise), plotted against the coupling, with the three dots of the Julia
# logo.  Each rectangle is a tile [δ_lo, δ_hi] of couplings and the enclosure
# [λ_lo, λ_hi] of the exponent over that tile, as written by `example3.jl` at commit 6e5f60f
# of SelfConsistentExperiments.jl; nothing is computed here, the rectangles are read from the
# record.  The exponent changes sign at the coupling δ* ∈ [0.41576, 0.41584].
#
#     ROOTS=<path to example3.roots_d0.0_1.0_200.*.tsv> julia --project=test docs/src/assets/make_logo.jl
#
# The default ROOTS is the run on nighthawk in ~/ResearchData/SelfConsistent_Data.  The test
# environment is used because it carries CairoMakie.  Writes logo.svg, logo-dark.svg and their
# 512 px previews logo.png, logo-dark.png beside this file, and a variant for small sizes,
# logo-small.svg, logo-small-dark.svg with 64 px previews: there the tiles are merged in groups
# of 10, each merged rectangle the union of the couplings and the hull of the enclosures of its
# group, which still encloses the exponent over those couplings, and the band and the zero line
# are drawn thicker.

using CairoMakie

const ROOTS = get(ENV, "ROOTS",
    joinpath(homedir(), "ResearchData", "SelfConsistent_Data", "bulk", "plateau_lyapunov",
             "at_6e5f60f", "example3.roots_d0.0_1.0_200.nighthawk.tsv"))
const OUT = @__DIR__

# Julia logo colours
const BLUE, GREEN, RED, PURPLE = colorant"#4063D8", colorant"#389826", colorant"#CB3C33", colorant"#9558B2"

function read_tiles(path)
    lines = filter(l -> !startswith(l, "#"), readlines(path))
    header = split(lines[1], '\t')
    col(name) = findfirst(==(name), header)
    tiles = NamedTuple[]
    for l in lines[2:end]
        f = split(l, '\t')
        parse(Int, f[col("certified")]) == 1 || error("uncertified tile in $path: $l")
        push!(tiles, (d_lo = parse(Float64, f[col("delta_lo")]), d_hi = parse(Float64, f[col("delta_hi")]),
                      l_lo = parse(Float64, f[col("lambda_lo")]), l_hi = parse(Float64, f[col("lambda_hi")])))
    end
    return tiles
end

# groups of `g` consecutive tiles, each the union of the couplings and the hull of the enclosures
merge_tiles(tiles, g) = [(d_lo = minimum(t.d_lo for t in tiles[i:min(i + g - 1, end)]),
                          d_hi = maximum(t.d_hi for t in tiles[i:min(i + g - 1, end)]),
                          l_lo = minimum(t.l_lo for t in tiles[i:min(i + g - 1, end)]),
                          l_hi = maximum(t.l_hi for t in tiles[i:min(i + g - 1, end)]))
                         for i in 1:g:length(tiles)]

function logo(tiles; axis_colour, size = 512, band = 5, zero = 6)
    fig = Figure(size = (size, size), backgroundcolor = :transparent, figure_padding = 0)
    ax = Axis(fig[1, 1]; backgroundcolor = :transparent, aspect = 1,
              limits = ((-0.06, 1.06), (-0.29, 0.29)))
    hidedecorations!(ax); hidespines!(ax)
    hlines!(ax, [0.0]; color = axis_colour, linewidth = zero)
    # the certified enclosures, drawn as they are, with an outline so that the band reads at 64 px
    rects = [Rect2f(t.d_lo, t.l_lo, t.d_hi - t.d_lo, t.l_hi - t.l_lo) for t in tiles]
    poly!(ax, rects; color = BLUE, strokecolor = BLUE, strokewidth = band)
    # the three dots of the Julia logo, a scaled copy of images/julia-dots.svg of
    # JuliaLang/julia-logo-graphics: on a 350 × 350 viewBox, radius 75 and centres red
    # (88.3984, 250), green (175, 100), purple (261.6016, 250), y pointing down; an equilateral
    # triangle of side 100√3 = (4/√3)·75, green at the top.  The dots are placed in the
    # relative space of the axis, which is square, so the triangle is not distorted by the
    # data aspect of the axis; `r` and `(x0, y0)` are the radius and the centre of the red dot
    # as fractions of the axis side.
    r, x0, y0 = 0.075, 0.12, 0.14
    side = 4 / sqrt(3) * r
    centres = Point2f[(x0 + side / 2, y0 + side * sqrt(3) / 2), (x0, y0), (x0 + side, y0)]
    scatter!(ax, centres; space = :relative, marker = Circle, color = [GREEN, RED, PURPLE],
             markersize = 2r * size, strokewidth = 0)
    return fig
end

tiles = read_tiles(ROOTS)
println("# ", length(tiles), " certified tiles from ", ROOTS)
for (name, axis_colour) in (("logo", colorant"#3a3a3a"), ("logo-dark", colorant"#d0d0d0"))
    fig = logo(tiles; axis_colour)
    save(joinpath(OUT, name * ".svg"), fig)
    save(joinpath(OUT, name * ".png"), fig; px_per_unit = 1)
    println("# wrote ", joinpath(OUT, name * ".svg"), " and .png")
end

# the variant for 64 px: a band of 4 px and a zero line of 2 px at that size
small = merge_tiles(tiles, 10)
for (name, axis_colour) in (("logo-small", colorant"#3a3a3a"), ("logo-small-dark", colorant"#d0d0d0"))
    fig = logo(small; axis_colour, size = 64, band = 4, zero = 2)
    save(joinpath(OUT, name * ".svg"), fig)
    save(joinpath(OUT, name * ".png"), fig; px_per_unit = 1)
    println("# wrote ", joinpath(OUT, name * ".svg"), " and .png")
end
