# Backend-independent data for plotting a function written in a basis, with its error bound.
# PlotsExt and MakieExt only turn what these functions return into draw calls.

using IntervalArithmetic: interval, mid, Interval

_mid_values(w) = [x isa Interval ? mid(x) : x for x in w]

"""
    basis_curve(B::Basis, w; npoints = 512) -> (x, y, step)

The curve of the function ``f_δ = \\sum_i w_i φ_i`` written in the basis `B`, from the
midpoints of the coefficients `w`: abscissae `x`, values `y`, and `step = true` when the curve
is a step function to be drawn constant on ``[x_i, x_{i+1})``.

- `Ulam`: the cells, with the last value repeated at ``x = 1`` (`step = true`).
- `Hat`: the nodes, closed periodically at ``x = 1`` with the value at ``x = 0``.
- `HatNP`: the nodes.
- Any other basis (Chebyshev, Legendre, Fourier, C2Basis): `npoints` equispaced points of
  ``[0, 1]``, where ``\\sum_i w_i B[i](x)`` is evaluated with an interval argument (Legendre
  through [`evaluate`](@ref)) and its midpoint taken; for a complex basis the real part.

The values are for drawing, not certified: the certified quantity is the error bound passed to
[`error_display`](@ref).
"""
function basis_curve end

basis_curve(B::Ulam, w; npoints = 512) =
    (x = collect(B.p), y = (v = _mid_values(w); vcat(v, v[end])), step = true)
basis_curve(B::Hat, w; npoints = 512) =
    (x = collect(B.p), y = (v = _mid_values(w); vcat(v, v[1])), step = false)
basis_curve(B::HatNP, w; npoints = 512) = (x = collect(B.p), y = _mid_values(w), step = false)
function basis_curve(B::Basis, w; npoints = 512)
    x = collect(range(0.0, 1.0; length = npoints))
    y = [real(mid(sum(w[i] * B[i](interval(t)) for i in eachindex(w)))) for t in x]
    return (x = x, y = y, step = false)
end
function basis_curve(B::Legendre, w; npoints = 512)
    x = collect(range(0.0, 1.0; length = npoints))
    y = [mid(sum(w[i] * evaluate(B, i, interval(t)) for i in eachindex(w))) for t in x]
    return (x = x, y = y, step = false)
end

"""
    error_display(B::Basis, err, w = nothing; npoints = 512)

How an error bound `err ≥ ‖f - f_δ‖` in the weak norm of `B` ([`weak_norm`](@ref), the norm of
[`distance_from_invariant`](@ref)) is drawn. Returns a named tuple `(kind, x, lower, upper,
label)`:

- `weak_norm(B) == L1`: `kind = :square`, the square ``[0, \\sqrt{err}]^2``, whose area is
  `err`; `x = [0, √err]`, `lower = [0, 0]`, `upper = [√err, √err]`.
- `L2`: `kind = :label`, nothing is drawn; only `label` carries the bound.
- `Linf`, and `C1` since ``\\|f\\|_∞ \\le \\|f\\|_{C^1}``: `kind = :band`, the band
  ``f_δ ± err`` on the abscissae of [`basis_curve`](@ref)`(B, w)`; needs `w`.
- `err` not finite: `kind = :none`.

Any other weak norm throws an `ArgumentError`. `label` is `"L¹ error ≤ …"` (`L²`, `L∞`, `C¹`),
with `err` rounded up to three significant digits.
"""
function error_display(B::Basis, err, w = nothing; npoints = 512)
    N = weak_norm(B)
    e = Float64(err, RoundUp)
    isfinite(e) || return (kind = :none, x = Float64[], lower = Float64[], upper = Float64[],
                           label = "")
    name = N === L1 ? "L¹" : N === L2 ? "L²" : N === Linf ? "L∞" : N === C1 ? "C¹" :
           throw(ArgumentError("no error display for the weak norm $N of $(typeof(B))"))
    label = name * " error ≤ " * string(round(e, RoundUp; sigdigits = 3))
    if N === L1
        s = sqrt_round(e, RoundUp)
        return (kind = :square, x = [0.0, s], lower = [0.0, 0.0], upper = [s, s], label = label)
    elseif N === L2
        return (kind = :label, x = Float64[], lower = Float64[], upper = Float64[], label = label)
    else
        w === nothing && throw(ArgumentError("a band for the $name error needs the coefficients w"))
        c = basis_curve(B, w; npoints)
        return (kind = :band, x = c.x, lower = c.y .- e, upper = c.y .+ e, label = label)
    end
end

"""
    plotbasis(B::Basis, w; err = nothing, npoints = 512)
    plotbasis!(ax, B::Basis, w; err = nothing, npoints = 512)

Draw the function with coefficients `w` in the basis `B` and, when `err` is given, its error
bound in the weak norm of `B`, as [`error_display`](@ref) describes. Implemented by the Makie
extension: load `CairoMakie` (or another Makie backend). `plotbasis` returns a `Figure`,
`plotbasis!` draws into the axis `ax`. With Plots, the same is `plot(B, w)` and
`plot!(B, err, w)`.
"""
function plotbasis end
@doc (@doc plotbasis) function plotbasis! end
