module PlotsExt

using RigorousInvariantMeasures, Plots
using RecipesBase
using LaTeXStrings
using IntervalArithmetic: mid, Interval, interval
#COV_EXCL_START
@recipe f(::Type{ApproxInducedLSV}, D::ApproxInducedLSV) = x -> plottable(D, x)
#COV_EXCL_STOP

using RigorousInvariantMeasures: Basis, basis_curve, error_display

#COV_EXCL_START
"""
Plots the function with coefficients `w` in the basis `B`, from
`RigorousInvariantMeasures.basis_curve(B, w)`: a step function for `Ulam`, the polygon through
the nodes for `Hat` and `HatNP`, an equispaced grid of `[0, 1]` for the other bases.
"""
@recipe function f(B::Basis, w::AbstractVector)
    legend --> :bottomright
    c = basis_curve(B, w)
    @series begin
        seriestype --> (c.step ? :steppost : :path)
        label --> L"f_{\delta}"
        c.x, c.y
    end
end

"""
Displays an error bound `err` on the function with coefficients `w` in the basis `B`, as
`RigorousInvariantMeasures.error_display(B, err, w)` gives it from `weak_norm(B)`: for ``L^1`` a
filled square of area `err` at the origin, for ``L^2`` an entry in the legend only, for
``L^\\infty`` and ``C^1`` the band ``f_δ ± err``. Nothing is drawn for an `err` that is not
finite.
"""
@recipe function f(B::Basis, err::Number, w = nothing)
    e = error_display(B, err, w)
    if e.kind === :square || e.kind === :band
        @series begin
            seriestype --> :path
            seriesalpha --> 0.5
            fillrange --> e.lower
            label --> e.label
            e.x, e.upper
        end
    elseif e.kind === :label
        @series begin
            seriestype --> :path
            linealpha --> 0
            label --> e.label
            [NaN], [NaN]
        end
    end
    nothing
end
#COV_EXCL_STOP

#COV_EXCL_START
@recipe f(::Type{PM}, D::PM) where {PM<:PwMap} = x -> plottable(D, x)
#COV_EXCL_STOP

using LinearAlgebra: eigen

import RigorousInvariantMeasures: plot_noisy_system

#COV_EXCL_START
"""
    plot_noisy_system(D::PwMap, K::UniformKernelUlam, w, L; n_samples=1000, n_points=500)

Plot a 3-panel visualization of a dynamical system with uniform noise:

1. **Dynamic with noise**: Point cloud showing x → T(x) + ξₙ where ξₙ is sampled
   uniformly from [-ξ/2, ξ/2] with amplitude ξ = (2l+1)/k extracted from the kernel.

2. **Stationary measure**: The approximated invariant density using the Ulam basis.

3. **Spectrum**: Non-rigorous eigenvalues of the discretized operator with unit circle.

# Arguments
- `D::PwMap`: The piecewise monotonic map
- `K::UniformKernelUlam`: Uniform noise kernel (provides noise amplitude)
- `w`: Coefficients of the stationary measure in the Ulam basis
- `L`: Discretized operator matrix (used for spectrum computation)

# Keyword Arguments
- `n_samples::Int=1000`: Number of noise samples per x-point in the point cloud
- `n_points::Int=500`: Number of x-points to sample for the point cloud
"""
function plot_noisy_system(
    D::PwMap,
    K::UniformKernelUlam{BC},
    w,
    L;
    n_samples::Int = 1000,
    n_points::Int = 500
) where {BC}
    B = K.B
    k = length(B)
    l = K.l
    ξ = (2l + 1) / k  # noise amplitude

    # Extract domain bounds from PwMap
    dom = RigorousInvariantMeasures.domain(D)
    x_min = Float64(mid(interval(dom[1])))
    x_max = Float64(mid(interval(dom[2])))

    # Panel 1: Dynamic with noise point cloud
    xs = range(x_min, x_max, length = n_points)
    x_cloud = Float64[]
    y_cloud = Float64[]

    for x in xs
        Tx = plottable(D, x)
        if Tx !== nothing
            for _ in 1:n_samples
                ξₙ = ξ * (rand() - 0.5)  # Uniform in [-ξ/2, ξ/2]
                push!(x_cloud, x)
                push!(y_cloud, Tx + ξₙ)
            end
        end
    end

    p1 = scatter(
        x_cloud, y_cloud,
        markersize = 0.5,
        markeralpha = 0.1,
        markerstrokewidth = 0,
        color = :blue,
        label = nothing,
        xlabel = "x",
        ylabel = "T(x) + ξ",
        title = "Dynamic with noise (ξ = $(round(ξ, digits=4)))"
    )
    # Add the deterministic map
    x_det = range(x_min, x_max, length = 1000)
    y_det = [plottable(D, x) for x in x_det]
    valid_idx = findall(y -> y !== nothing, y_det)
    plot!(p1, x_det[valid_idx], Float64.(y_det[valid_idx]),
          color = :red, linewidth = 1.5, label = "T(x)")

    # Panel 2: Stationary measure
    w_plot = eltype(w) <: Interval ? mid.(w) : w
    p2 = plot(
        B.p, vcat(w_plot, w_plot[end]),
        seriestype = :steppost,
        fillrange = 0,
        fillalpha = 0.3,
        color = :green,
        linewidth = 1.5,
        label = nothing,
        xlabel = "x",
        ylabel = "density",
        title = "Stationary measure",
        ylims = (0, maximum(w_plot) * 1.1)
    )

    # Panel 3: Spectrum with unit circle
    eigenvalues = eigen(Matrix(L)).values

    # Unit circle
    θ = range(0, 2π, length = 200)
    circle_x = cos.(θ)
    circle_y = sin.(θ)

    p3 = plot(
        circle_x, circle_y,
        color = :gray,
        linestyle = :dash,
        linewidth = 1,
        label = "Unit circle",
        aspect_ratio = :equal,
        xlabel = "Re(λ)",
        ylabel = "Im(λ)",
        title = "Spectrum"
    )
    scatter!(p3, real.(eigenvalues), imag.(eigenvalues),
             color = :purple,
             markersize = 3,
             label = "Eigenvalues")

    # Combine into 2x2 layout with empty bottom-right
    l = @layout [a b; c _]
    return plot(p1, p2, p3, layout = l, size = (900, 800))
end
#COV_EXCL_STOP

end
