ENV["GKSwstype"] = "100"   # headless: GR writes no window

using RigorousInvariantMeasures, IntervalArithmetic, Test
import Plots, LaTeXStrings, RecipesBase
import CairoMakie

const RIM_plot = RigorousInvariantMeasures

# The plot data of the main package (`basis_curve`, `error_display`), then the two extensions that
# draw it, checked on the data they produce and not on pixels. The error follows `weak_norm(B)`:
# L¹ a filled square of area err at the origin, L² an entry in the legend only, L∞ and C¹ a band
# of half-width err.

const plot_err = 0.01

# One function per basis, with a value that can be checked by hand.
# T_0 + 0.2 T_2 at t = 2x - 1, and 1 + 0.2 cos(2πx): 1.2 at x = 0 and 1, 0.8 at x = 1/2.
cheb_coeffs(B) = (v = zeros(Interval{Float64}, length(B)); v[1] = interval(1); v[3] = interval(0.2); v)
function fourier_coeffs(B)
    w = zeros(ComplexF64, length(B))
    w[1], w[2], w[end] = 1, 0.1, 0.1
    return w
end
const plot_cases = [
    ("Ulam", Ulam(16), fill(1.0, 16), L1),
    ("Hat", Hat(16), [1.0 + 0.3Base.cospi(2(i - 1) / 16) for i = 1:16], Linf),
    ("HatNP", HatNP(9), [1.0 + 0.3(i - 1) / 9 for i = 1:10], Linf),
    ("Chebyshev L2", RIM_plot.Chebyshev(8, 2), cheb_coeffs(RIM_plot.Chebyshev(8, 2)), L2),
    ("Chebyshev C1", RIM_plot.Chebyshev(8, 2, C1), cheb_coeffs(RIM_plot.Chebyshev(8, 2, C1)), C1),
    ("Legendre", RIM_plot.Legendre(4), [1.0, 0, 0, 0, 0], L2),
    ("FourierAnalytic", FourierAnalytic(4, 64), fourier_coeffs(FourierAnalytic(4, 64)), L2),
]

@testset "plot data" begin
    @testset "basis_curve: $name" for (name, B, w, N) in plot_cases
        @test weak_norm(B) == N
        c = RIM_plot.basis_curve(B, w)
        @test length(c.x) == length(c.y)
        @test c.step == (B isa Ulam)
        if B isa Ulam
            @test c.x == collect(B.p) && c.y == fill(1.0, 17)
        elseif B isa Hat
            # periodic: closed at x = 1 with the value at x = 0
            @test c.x == collect(B.p) && c.y == vcat(w, w[1])
        elseif B isa HatNP
            @test c.x == collect(B.p) && c.y == w
        elseif B isa RIM_plot.Legendre
            @test all(isapprox.(c.y, 1.0; atol = 1e-12))       # e_0 = 1
        else
            @test c.y[1] ≈ 1.2 && c.y[end] ≈ 1.2
            @test minimum(c.y) ≈ 0.8 atol = 1e-4
        end
    end

    @testset "C2Basis: basis_curve" begin
        # value coefficients 1 at every node and derivative ones 0: the constant 1
        B = C2Basis(6)
        m = length(B) ÷ 2
        c = RIM_plot.basis_curve(B, [fill(1.0, m); zeros(m)])
        @test all(isapprox.(c.y, 1.0; atol = 1e-12))
    end

    @testset "error_display: $name" for (name, B, w, N) in plot_cases
        e = RIM_plot.error_display(B, plot_err, w)
        @test occursin(string(plot_err), e.label)
        if N == L1
            @test e.kind === :square
            @test e.x[1] == 0 && e.lower == [0.0, 0.0] && e.upper[1] == e.upper[2]
            @test (e.x[2] - e.x[1]) * e.upper[1] >= plot_err          # area err, rounded up
            @test (e.x[2] - e.x[1]) * e.upper[1] ≈ plot_err
            @test startswith(e.label, "L¹")
        elseif N == L2
            @test e.kind === :label && isempty(e.x)
            @test startswith(e.label, "L²")
        else
            @test e.kind === :band
            c = RIM_plot.basis_curve(B, w)
            @test e.x == c.x
            @test all(isapprox.(e.upper .- e.lower, 2plot_err; atol = 1e-12))
            @test all(isapprox.((e.upper .+ e.lower) ./ 2, c.y; atol = 1e-12))
            @test startswith(e.label, N == C1 ? "C¹" : "L∞")
        end
        @test RIM_plot.error_display(B, Inf, w).kind === :none
    end

    @test_throws ArgumentError RIM_plot.error_display(Hat(8), plot_err)   # a band needs w
    # the bound in the label is rounded up, never down
    @test RIM_plot.error_display(Ulam(8), 0.0123456).label == "L¹ error ≤ 0.0124"
end

@testset "PlotsExt" begin
    @test Base.get_extension(RigorousInvariantMeasures, :PlotsExt) !== nothing
    @testset "$name" for (name, B, w, N) in plot_cases
        p = Plots.plot(B, w)
        Plots.plot!(p, B, plot_err, w)
        @test length(p.series_list) == 2
        f, s = p.series_list
        c = RIM_plot.basis_curve(B, w)
        if c.step
            # Plots expands a steppost series into the corners of the steps
            @test collect(f[:x]) == [c.x[1]; repeat(c.x[2:end]; inner = 2)]
            @test collect(f[:y]) == [repeat(c.y[1:end-1]; inner = 2); c.y[end]]
        else
            @test collect(f[:x]) == c.x && collect(f[:y]) == c.y
        end
        e = RIM_plot.error_display(B, plot_err, w)
        @test s[:label] == e.label
        if e.kind === :label
            @test all(isnan, collect(s[:y]))
        else
            @test collect(s[:x]) == e.x && collect(s[:y]) == e.upper
            @test collect(s[:fillrange]) == e.lower
        end
    end
    # an infinite error draws nothing
    p = Plots.plot(Ulam(8), fill(1.0, 8))
    Plots.plot!(p, Ulam(8), Inf, fill(1.0, 8))
    @test length(p.series_list) == 1

    @testset "plot_noisy_system" begin
        # the three panels: noisy point cloud with the map, stationary density, spectrum
        D = mod1_dynamic(x -> 2x)
        B = Ulam(32)
        K = UniformKernelUlamPeriodic(B, 2)
        L = mid(DiscretizedOperator(B, D)).L
        w = fill(1.0, 32)
        p = plot_noisy_system(D, K, w, L; n_samples = 5, n_points = 20)
        @test p isa Plots.Plot
        @test length(p.subplots) == 3
        # the recipe for a PwMap goes through plottable
        @test Plots.plot(D) isa Plots.Plot
    end
end

@testset "MakieExt" begin
    @test Base.get_extension(RigorousInvariantMeasures, :MakieExt) !== nothing
    @testset "$name" for (name, B, w, N) in plot_cases
        fig = plotbasis(B, w; err = plot_err)
        img = CairoMakie.colorbuffer(fig)          # rendered headless by Cairo
        @test size(img, 1) > 0 && size(img, 2) > 0
        ax = CairoMakie.Axis(CairoMakie.Figure()[1, 1])
        plots = plotbasis!(ax, B, w; err = plot_err)
        @test length(plots) == 2                    # the curve, and the error or its label
    end
    ax = CairoMakie.Axis(CairoMakie.Figure()[1, 1])
    @test length(plotbasis!(ax, Ulam(8), fill(1.0, 8))) == 1          # no err given
    @test length(plotbasis!(ax, Ulam(8), fill(1.0, 8); err = Inf)) == 1
end
