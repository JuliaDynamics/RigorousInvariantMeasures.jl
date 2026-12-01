# Optional packages

Part of the package is loaded only together with another package, as a Julia package
extension: `using` the trigger packages loads it.

| extension | load with | what it adds |
|---|---|---|
| `FFTWExt` | `using FFTW` | `assemble` for the Fourier bases (`FourierAnalytic`, `FourierAdjoint`) and `Chebyshev` |
| `SymbolicsExt` | `using Symbolics, SymbolicUtils` | the Lasota-Yorke constants of the higher-order inequalities, `dfly(W{k,1}, L1, D)` for ``k \ge 2`` and `dfly(::WeightedSobolev, L1, D)` |
| `TaylorModelsExt` | `using TaylorModels` | `discretizationlogder` (the observable ``\log|T'|`` on the Ulam basis) and the Taylor-model transfer operators of [Transfer operators at a point and matrix-free](jets_matrixfree.md) |
| `ArbNumericsExt` | `using ArbNumerics` | `doubling_bessel_matrix` in Arb |
| `PlotsExt` | `using Plots` | plot recipes for dynamics and for functions in a basis with their error, and `plot_noisy_system` (see [Plotting and appearance](appearance.md)) |
| `MakieExt` | `using CairoMakie` (or another Makie backend) | `plotbasis` and `plotbasis!` (see [Plotting and appearance](appearance.md)) |

A function defined in an extension is reached through the extension module, as for
`discretizationlogder`:

```julia
using RigorousInvariantMeasures, TaylorModels
const TMExt = Base.get_extension(RigorousInvariantMeasures, :TaylorModelsExt)
ϕ = TMExt.discretizationlogder(B, D; degree = 3)
```
