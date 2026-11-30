# Plotting

A function written in a basis, `f_δ = Σᵢ wᵢ φᵢ`, can be plotted together with a bound
`ε ≥ ‖f - f_δ‖` in the weak norm of the basis (`weak_norm(B)`, the norm of
`distance_from_invariant`). The data to draw are computed in the package, by
[`RigorousInvariantMeasures.basis_curve`](@ref) and
[`RigorousInvariantMeasures.error_display`](@ref); the two plotting extensions only turn them
into draw calls.

With Plots (load `Plots` and `LaTeXStrings`):

```julia
plot(B, w)          # the function
plot!(B, ε, w)      # its error
```

With Makie (load `CairoMakie` or another Makie backend):

```julia
fig = plotbasis(B, w; err = ε)     # a Figure
plotbasis!(ax, B, w; err = ε)      # into an existing Axis
```

The error is drawn according to the weak norm of `B`:

| weak norm | bases | error drawn as |
|---|---|---|
| ``L^1`` | `Ulam` | a filled square ``[0, \sqrt{ε}]^2`` at the origin, whose area is ``ε`` |
| ``L^2`` | `Chebyshev` (default), `Legendre`, `FourierAnalytic`, `FourierAdjoint` | an entry in the legend only |
| ``L^∞`` | `Hat`, `HatNP` | the band ``f_δ ± ε`` |
| ``C^1`` | `Chebyshev(n, k, C1)` | the band ``f_δ ± ε``, since ``\|f\|_∞ \le \|f\|_{C^1}`` |

Any other weak norm throws an `ArgumentError`. The bound in the label is rounded up to three
significant digits. The curve itself is drawn from the midpoints of the coefficients and is
not certified; the certified quantity is `ε`.

```@docs
RigorousInvariantMeasures.basis_curve
RigorousInvariantMeasures.error_display
plotbasis
plotbasis!
```
