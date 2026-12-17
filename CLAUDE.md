# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

`RigorousInvariantMeasures.jl` is a Julia package (module name `RigorousInvariantMeasures`, not `InvariantMeasures` as some older README snippets suggest) that computes **rigorously certified** approximations of absolutely continuous invariant measures for 1D dynamical systems. "Rigorous" here means every bound is a validated interval-arithmetic enclosure: the output is a numerical answer paired with a proven upper bound on its error. Any change that loses that guarantee (e.g. replacing `Interval`/`BallMatrix` math with `Float64` on a load-bearing path) is a correctness bug, not a performance choice.

Julia compat is `julia = "1.12"` (the floor of BallArithmetic 0.4); CI runs on 1.12, `1` (current stable) and `pre` (allowed to fail), Ubuntu x64. BallArithmetic (`[compat] "0.4"`) and CertifiedPseudospectra (`[compat] "0.1"`) both come from the General registry; no project in the repository pins either through `[sources]`. The IntervalArithmetic 1.0 stack landed in commit `ad03dcd` — see "Interval API conventions" below.

## Commands

All commands run from the repo root unless noted.

```bash
# Run the full test suite (what CI runs)
julia --project=. -e 'using Pkg; Pkg.test()'

# REPL with the package active (preferred dev loop — avoids recompilation)
julia --project=.

# Inside the REPL:
#   ] test                            # full test suite
#   include("test/TestUlam.jl")       # run a single test file (after `using RigorousInvariantMeasures, Test`)
#   include("examples/two_grid.jl")   # run an example (in the examples env: julia --project=examples)

# Format (CI enforces SciML style via .JuliaFormatter.Toml)
julia -e 'using JuliaFormatter; format(".")'

# Build docs locally
julia --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'
julia --project=docs docs/make.jl
```

To run a subset of tests, edit `test/runtests.jl` to comment out the `include(...)` lines you don't need — several tests are slow (minutes) because they run full rigorous pipelines.

Progress bars (ProgressMeter) are on by default exactly in interactive sessions; `ENV["PROGRESS_BARS"]` (`1/true/yes/on` or `0/false/no/off`) overrides that when the package is loaded (`__init__` sets `SHOW_PROGRESS_BARS[]`), and `show_progress_bars!(flag)` changes it for the rest of the session. New progress bars use `@showprogress enabled = SHOW_PROGRESS_BARS[]`.

## `sinpi` and `cospi`

`src/pitrig.jl` defines the package's own `sinpi`/`cospi` on intervals, with `IntervalArithmetic.@round` (no CRlibm dependency). Don't rewrite these to use `Base.sinpi`: they return exactly `0` at the integers, which guarantees `f(1) == 4` exactly in the canonical `4x + 0.01 sinpi(8x)` example and is required for the Markov property of the discretized operator. The names must be qualified (`RigorousInvariantMeasures.sinpi`), since `Base` exports `sinpi` too.

## Architecture

The whole package is one computational pipeline. A typical run composes these pieces in order:

```
Dynamic  ──►  Basis  ──►  DiscretizedOperator (Q)  ──►  powernormbounds  ──►  invariant_vector + distance_from_invariant
```

### Core abstractions (all defined as `abstract type` + multiple dispatch)

- **`Dynamic`** (`src/AbstractDynamicDefinition.jl`) — a 1D map `T: [0,1] → [0,1]`. Concrete subtypes live in `src/PwDynamic.jl` (`PwMap`, `MonotonicBranch`, `mod1_dynamic`); `src/PwMapInducedLSV.jl` builds the induced LSV map as a `PwMap`. Each subtype must implement `branches`, `nbranches`, `preim`, `endpoints`, `max_inverse_derivative`, `max_distortion`, etc.
- **`Basis`** (`src/Basis/BasisDefinition.jl`) — a finite-dimensional approximation space for densities. Concrete bases live in `src/Basis/`: `Ulam` (piecewise constant, `UlamBasis.jl`), `Hat`/`HatNP` (piecewise linear, `CircleHatBasis.jl`/`IntervalHatBasis.jl`), `Fourier`/`FourierAnalytic`/`FourierAdjoint` (`Basis/Fourier/`), `Chebyshev` (`Basis/Chebyshev.jl`). Each basis declares its `weak_norm`, `strong_norm`, `aux_norm` (subtypes of `NormKind` from `src/Norms.jl` — `L1`, `L2`, `Linf`, `TotalVariation`, `Lipschitz`, `C1`, `W{k,l}`, `Aη`, `Cω`).
- **`DiscretizedOperator`** (`src/GenericAssembler.jl`) — the finite-rank projection of the transfer operator. Comes in `IntegralPreservingDiscretizedOperator` (a matrix) and `NonIntegralPreservingDiscretizedOperator` (sparse + rank-1 correction `L + e*w`). Assembled via `DiscretizedOperator(B, D)`.
- **`DFLY`** (`src/DFLY.jl`) — Doeblin-Fortet / Lasota-Yorke inequality. `dfly(strong_norm, aux_norm, D)` returns `(A, B)` with `‖Lf‖_s ≤ A‖f‖_s + B‖f‖_aux`. The method table is the main per-basis × per-dynamic dispatch surface; missing methods return `@error "Not implemented"` (note: this logs but doesn't throw — callers without coverage silently get `nothing`. Prefer the `function projection end` extension-hook pattern for new methods, see `src/Basis/BasisDefinition.jl`).

### Estimation pipeline (`src/GenericEstimate.jl`, `src/NormsOfPowers.jl`)

- `powernormbounds(B, D; Q)` computes `‖Q^k|_U‖` for `k = 1..k_max` (a posteriori mixing-time estimate; **this is the novel contribution of the underlying papers — don't bypass it with a priori bounds**).
- `finepowernormbounds(B_coarse, B_fine, D, coarse_norms; normQ_fine)` implements the coarse-fine scheme from ref [1] in the README.
- `invariant_vector(B, Q)` returns a non-rigorous eigenvector via Arpack's `eigs`.
- `distance_from_invariant(B, D, Q, w, norms)` is the rigorous L¹ error bound that closes the loop.

### Noise variant (separate pipeline)

`src/NoiseKernel.jl`, `src/UniformNoiseUlam.jl`, `src/NormsOfPowersNoise.jl`, `src/NoiseSpecializedEstimate.jl` implement the same flow for systems with additive uniform noise (refs [2], Nonlinearity 2020). Kernels: `UniformKernelUlam{Periodic,Reflecting}` (flat window, block partial sums; the `:sliding` running sum is removed) and `UlamProjectedUniformKernel{Periodic,Reflecting}` (`π N_ξ π`); `NoisyOperator(Q, K)` is what `powernormbounds`, `finepowernormbounds`, `invariant_vector`, `residualbound` and `distance_from_invariant` dispatch on. The `*_noise` names of those are deprecated wrappers.

### Weak-dependency extensions (`ext/`)

Five extensions loaded via `Project.toml` `[weakdeps]` + `[extensions]`:
- `ArbNumericsExt` — `doubling_bessel_matrix` and `assemble_bernoulli` (documented in `src/FourierGalerkin.jl`), in Arb; `assemble_bernoulli` also needs `using FFTW`.
- `FFTWExt` (triggered by `using FFTW`) — FFT-based assembly for `Fourier`, `FourierAdjoint`, `FourierAnalytic`, and `Chebyshev` bases. Without it the basis types still construct and most introspection methods (`length`, `getindex`, `weak_norm`, …) work, but `assemble(B, D)` raises a `MethodError`. Split into one file per topic: `Fourier.jl`, `FourierObservables.jl`, `Chebyshev.jl`; the enclosing transform `interval_fft` is in `src/IntervalFFTCommon.jl`. No code in it calls FFTW.
- `PlotsExt` — plot recipes for bases, dynamics, noisy systems (`plot_noisy_system` stub declared in main module).
- `SymbolicsExt` — higher-order DFLY via `Symbolics`/`SymbolicUtils` (`dfly(W{k,1}, L1, D)` for `k ≥ 2`).
- `TaylorModelsExt` — Taylor-model-based norm bounds.

Do **not** add a weakdep to `[deps]` just to make it load unconditionally — Julia's extension system requires trigger packages to be in `[weakdeps]` only. If an extension isn't loading, check that its triggers are all in `[weakdeps]` (see `BugReport.md` for an incident where `Symbolics` in `[deps]` silently broke `SymbolicsExt`).

## Tests

Tests are organized by feature area, not mirroring `src/` one-to-one:
- `test/TestBasis/` — per-basis unit tests (assembly, projection, norm bounds).
- `test/TestInterface/` — interface-level tests (assemble, estimate, preimages, observables).
- `test/TestRun/` — end-to-end rigorous pipeline runs (slow).
- Top-level `test/Test*.jl` — noise, induced-LSV, Chebyshev, differentiation, trig, higher DFLY.

The 2D skew-product code was removed; two-dimensional Ulam computations live in RigorousUlam2D.jl.

## Interval API conventions (IA 1.0)

The codebase is on `IntervalArithmetic = "1"`. Several IA 0.20 idioms were intentionally removed upstream and **don't work anymore**. Don't reintroduce them, and don't try to restore them by defining `Base.<op>(::Interval, ::Interval)` shims — that pattern was explicitly rejected during migration (see commit `b295852` and `feedback_no_compat_overrides` memory).

| Don't use | Use instead | Notes |
|---|---|---|
| `Interval(a, b)` | `interval(a, b)` | 2-arg capital constructor was removed. `Interval{T}` as a *type annotation* is unchanged. |
| `Interval{T}(a, b)` | `interval(T, a, b)` | Single-arg `Interval{T}(x::Real)` still works for typed conversions. |
| `a..b` | `interval(a, b)` | The `..` operator is gone. Module-path `..` (e.g. `using ..ParentModule`) is unrelated and unaffected. |
| `x.lo` / `x.hi` | `inf(x)` / `sup(x)` | Field access is gone — `Interval` now stores `bareinterval`/`decoration`/`isguaranteed`. Watch for collisions with structs that legitimately have `lo`/`hi` fields (`HatFunction`, `HatFunctionOnTorus`). |
| `midpoint_radius(x)` | `midradius(x)` | Returns the same `(mid, rad)` tuple. |
| `a == b`, `a != b` (intervals) | `isequal_interval(a, b)`, `!isequal_interval(a, b)` | Direct `==` raises `InconclusiveBooleanOperation`. |
| `x ∈ I`, `x ∉ I` | `in_interval(x, I)`, `!in_interval(x, I)` | Same — `Base.in` falls back to `==`. |
| `a ∩ b`, `intersect(a, b)` | `intersect_interval(a, b)` | `Base.intersect` is "purposely not supported for intervals". |
| `a ∪ b`, `union(a, b)` | `hull(a, b)` | Convex hull is the rigorous union analogue. |
| `isempty(I)` | `isempty_interval(I)` | |
| `a ⊂ b`, `issubset(a, b)` | `issubset_interval(a, b)` | |
| `∅` | `emptyinterval()` (typed: `emptyinterval(typeof(x))`) | The bare symbol moved to `IntervalArithmetic.Symbols` and isn't auto-exported. |
| `isfinite(I)` | `isbounded(I)` | `isfinite` raises `InconclusiveBooleanOperation` for unbounded intervals. |
| `IntervalArithmetic.atomic(Interval{T}, x)` | `interval(T, x)` | `atomic` was removed. |
| `interval_from_midpoint_radius(m, r)` | `interval(m - r, m + r)` | The named helper is gone. |
| `IntervalArithmetic.SVector` | `using StaticArrays: SVector` | IA stopped re-exporting it. |
| `<= / ==` between `Interval` and `Real` | extract the bound: `sup(x) <= 0.5` etc. | Mixed comparisons fall back to `==` and throw. `ShootingLSV` in `src/PwMapInducedLSV.jl` shows the `_ub(::Real)/_ub(::Interval)` helper pattern. |

Also note: **`@round(T, ex1, ex2)`** (used in `src/pitrig.jl`) returns a `BareInterval{T}`, not a decorated `Interval{T}`. Wrap each call in `interval(...)` to upgrade.

**Sentinel zero gotcha:** `inf(interval(0, 1))` returns `-0.0` (negative zero) under IA 1.0. `searchsortedlast([0.0, ...], -0.0)` returns 0 instead of 1, breaking `nonzero_on` and `first_overlapping`/`last_overlapping`. Every site that calls `searchsortedlast(B.p, inf(y))` or `searchsortedlast(B.p, sup(y))` needs an `nz(x) = iszero(x) ? zero(x) : x` guard — see `src/Basis/UlamBasis.jl`, `CircleHatBasis.jl`, `IntervalHatBasis.jl`, and the original `iszero(a) && (a = zero(a))` shim in `src/Preimages.jl:21`.

## Other conventions that matter

- **Interval arithmetic is mandatory on rigorous paths.** `Float64` arithmetic is fine for the non-rigorous eigenvector step (`invariant_vector` calls `eigs` on `mid(Q)`) but the residual bound and norm bounds must stay in interval/ball arithmetic.
- **Directed rounding helpers**: `⊕₊`, `⊗₊`, `square_round(..., RoundUp)`, `Float64(x, RoundUp)` from `FastRounding` appear throughout — these preserve upper-bound validity when converting intervals back to floats. Don't replace them with `+`/`*`. Note: `sqrt(x, RoundUp)` was dropped in IA 1.0; use `FastRounding.sqrt_round(x, RoundUp)`.
- **SciML formatter style** (`.JuliaFormatter.Toml`). A `Format.yml` workflow checks this on PRs.
- Long computations use `ProgressMeter`; gate new progress bars on `SHOW_PROGRESS_BARS`.

## Test environment

`test/` has its own `Project.toml` with the test-only deps (Documenter, Symbolics, SymbolicUtils, TaylorModels, plus the stdlib pieces that individual test files explicitly `using`: LinearAlgebra, SparseArrays, Random, StaticArrays, TaylorSeries, IntervalArithmetic). `Pkg.test` uses this automatically; the legacy `[extras]` / `[targets]` block has been removed from the root `Project.toml`. `test/Manifest.toml` is gitignored.
