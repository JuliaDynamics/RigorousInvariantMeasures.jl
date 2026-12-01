# Choosing a basis

A basis fixes the space the transfer operator is discretized on and the three norms the
estimates use: the strong norm of the Lasota-Yorke inequality, the weak norm in which the
distance from the invariant density is bounded ([`distance_from_invariant`](@ref)), and the
auxiliary norm of the inequality's second term. They are returned by
[`strong_norm`](@ref), [`weak_norm`](@ref) and [`aux_norm`](@ref).

| basis | domain | strong norm (default) | weak norm (default) | aux norm | Lasota-Yorke constants | assembly needs |
|---|---|---|---|---|---|---|
| [`Ulam`](@ref)`(n)` | interval | `VarInterval` | `L1` | `L1` | `dfly(VarInterval, L1, D)` | — |
| [`Hat`](@ref)`(n)` | circle | `Lipschitz` | `Linf` | `L1` | `dfly(Lipschitz, L1, D)` | — |
| [`HatNP`](@ref)`(n)` | interval | `Lipschitz` | `Linf` | `L1` | `dfly(Lipschitz, L1, D)` | — |
| [`FourierAnalytic`](@ref)`(k, n)` | circle | `Aη(0.1)`; also `W{j,l}`, `WeightedSobolev` | `L2` | `L1` | `dfly(Aη(η), L1, D)`; `WeightedSobolev` with Symbolics | `using FFTW` |
| [`FourierAdjoint`](@ref)`(k, n)` | circle | `Cω`; also `WeightedSobolev` | `L2` | `L1` | `WeightedSobolev` with Symbolics | `using FFTW` |
| [`Chebyshev`](@ref)`(n, k)` | interval | `W{k,1}`; also `Eρ`, `WeightedSobolev` | `L2`; also `C1`, `L2μ` | `L1` (`L1μ` with `L2μ`) | `dfly(W{1,1}, L1, D)`; `W{k,1}`, ``k \ge 2``, with Symbolics; `dfly(Eρ(ρ), L1, D)` | `using FFTW` |
| [`Legendre`](@ref)`(N)` | interval | — | `L2` | — | [`legendre_dfly`](@ref), on an [`EllipseGeometry`](@ref) | [`galerkin_matrix`](@ref) |

Notes on the table:

- The norms of `Ulam`, `Hat` and `HatNP` are type parameters and can be changed with the
  keywords `strong` and `weak` of the constructor.
- `FourierAdjoint(k, n)` warns that it takes the dynamic as a function rather than a
  `PwMap`.
- `Chebyshev(n, k)` builds the weak norm ``L^2(dx)``; `Chebyshev(n, k, C1)` and
  `Chebyshev(n, k, L2μ)` select the others (see [`Chebyshev`](@ref)).
- "with Symbolics" means `using Symbolics, SymbolicUtils`, which loads the extension that
  computes the constants of the higher-order inequalities; see [Optional packages](extensions.md).
- `Legendre` has no strong norm in the generic interface: its constants come from
  [`legendre_dfly`](@ref) and the ellipse geometry, see
  [Analytic geometry and the Legendre basis](Analytic.md).
