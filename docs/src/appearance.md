# Plotting and appearance

## Plotting densities

A function written in a basis, `f_δ = Σᵢ wᵢ φᵢ`, can be plotted together with a bound
`ε ≥ ‖f - f_δ‖` in the weak norm of the basis (`weak_norm(B)`, the norm of
`distance_from_invariant`). The data to draw are computed in the package, by
[`RigorousInvariantMeasures.basis_curve`](@ref) and
[`RigorousInvariantMeasures.error_display`](@ref); the two plotting extensions only turn them
into draw calls.

With Plots (load `Plots`):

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
| ``C^1`` | `Chebyshev(n, k, C1)` | the band ``f_δ ± ε``, since ``\Vert f\Vert _∞ \le \Vert f\Vert _{C^1}`` |

Any other weak norm throws an `ArgumentError`. The bound in the label is rounded up to three
significant digits. The curve itself is drawn from the midpoints of the coefficients and is
not certified; the certified quantity is `ε`.

```@docs
RigorousInvariantMeasures.basis_curve
RigorousInvariantMeasures.error_display
plotbasis
plotbasis!
```

## Plotting dynamics and noisy systems

With Plots loaded, a `PwMap` or an `ApproxInducedLSV` can be passed to `plot` directly: the
recipe draws the function ``x \mapsto`` `plottable(D, x)`, which for a `PwMap` is the midpoint of
the enclosure of the branch whose domain contains ``x``, a number to draw and not a certified
value.

```julia
D = mod1_dynamic(x -> 4x + RigorousInvariantMeasures.sinpi(8x) / 100)
plot(D)
```

[`plot_noisy_system`](@ref)`(D, K, w, L)`, documented on the page [Noise](NoiseKernel.md), draws
three panels for a map with a `UniformKernelUlam`: a point cloud of ``x \mapsto T(x) + \xi_n``
with ``\xi_n`` drawn uniformly from ``[-\xi/2, \xi/2]``, ``\xi = (2l+1)/k``, together with the map
itself; the density with coefficients `w`, as a step function; and the eigenvalues of the matrix
`L`, computed in floating point with `LinearAlgebra.eigen`, with the unit circle.

## How intervals and objects print

When the package is loaded, its `__init__` calls

```julia
IntervalArithmetic.setdisplay(:infsup; decorations = false, ng_flag = false)
```

so that intervals print as `[a, b]`, without the decoration and the NG flag. The call is in
`__init__` and not at the top level of the module because `setdisplay` changes global state of
IntervalArithmetic: run at the top level it would take effect during precompilation only, and a
session that loads the cached module would print decorated intervals. Since the setting is
global, it also applies to the intervals of other packages in the same session. How to read the
intervals the package returns is on [Interval results](intervalarithmetic.md).

Some types define a short `show`: a `PwMap` prints as `Piecewise-defined dynamic with n
branches`; `DFLYCoefficients` print their norms and the constants ``A`` and ``B``; `Chebyshev`
prints its number of points and its highest degree; `Legendre` its degree, its element type and
its geometry; `FourierAnalytic` and `FourierAdjoint` their number of points, their frequency and
their strong and weak norms.

## Progress bars

The computation of preimages, which the assembly of a discretized operator uses, and of the norms of powers show a progress bar. When the
package is loaded the bars are on if `ENV["PROGRESS_BARS"]` is set to a true value, off if it is
set to a false one, and otherwise on exactly when the session is interactive
(`isinteractive()`); `show_progress_bars!` changes the setting for the rest of the session.

```@docs
show_progress_bars!
```
