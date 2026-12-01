# The Fourier basis

This tutorial follows the example
[Coarse-fine certification on the circle](generated/4x_perturbed_Fourier_coarse_fine_resolvent.md),
for the map ``T(x) = 2x + \sin(2\pi x)/(4\pi) \bmod 1``, which is real-analytic on the circle,
with ``T'(x) = 2 + \cos(2\pi x)/2 \in [3/2, 5/2]``. The code is shown and not run when the
documentation is built.

## Packages

```julia
using RigorousInvariantMeasures
using FFTW              # FFTWExt: assembly of the Fourier bases
using Symbolics         # SymbolicsExt: the weighted strong norm and its Lasota-Yorke constants
using BallArithmetic
using CertifiedPseudospectra
const CS = CertifiedPseudospectra.CertifScripts
```

See [Optional packages](extensions.md) for what each extension adds.

## The dynamic and the bases

```julia
D = mod1_dynamic(x -> 2 * x + RigorousInvariantMeasures.sinpi(2 * x) / (4π);
                 circle_smoothness = :ω)
B_coarse = FourierAdjoint(128, 16384, D, 2)
B_fine = FourierAdjoint(512, 16384, D, 2)
```

`circle_smoothness = :ω` asserts that the map is real-analytic on the circle; the hypothesis is
the caller's. `FourierAdjoint(k, n, D, s)` is the Fourier basis of ``2k + 1`` frequencies on
`n` points, with strong norm the weighted seminorm ``a_1\|f'\|_1 + \|f''\|_1`` of order
``s = 2`` (a [`WeightedSobolev`](@ref)), whose weights are chosen for `D` by the Symbolics
extension, weak norm `L2` and auxiliary norm `L1`. The coarse and the fine basis share the
strong norm, since the weights depend only on `D`.

```julia
a, b = basis_dfly(B_coarse, D)
```

`basis_dfly` returns the constants of the Lasota-Yorke inequality
``\|Lf\|_s \le a\|f\|_s + b\|f\|_{\mathrm{aux}}``.

## The discretized operators

```julia
Q_coarse = DiscretizedOperator(B_coarse, D)
Q_fine = DiscretizedOperator(B_fine, D)
```

## The power-norm route

As in [The Ulam basis](tutorial_ulam.md), the norms of the powers are computed on the coarse
basis and carried to the fine one:

```julia
norms_coarse = powernormbounds(B_coarse, D; Q = Q_coarse)
normQ_fine = opnormbound(B_fine, weak_norm(B_fine), Q_fine)
norms_fine = finepowernormbounds(B_coarse, B_fine, D, norms_coarse; normQ_fine = normQ_fine)
```

`finepowernormbounds` raises an error where the two-grid bound does not contract on the pair
of grids; the example catches it and records that this route did not close.

## The resolvent route

The steps of [Spectral certification](spectral.md), on a circle ``|z| = \rho`` centred at
``0``:

```julia
BM_coarse = BallMatrix(Q_coarse.L)
schur_data = CS.compute_schur_and_error(BM_coarse)
ρ = 0.9
circle = CS.CertificationCircle(0.0 + 0.0im, ρ; samples = 256)
cert = CS.run_certification(BM_coarse, circle; schur_data = schur_data)
R_w_coarse = cert.resolvent_original

K_z = strong_resolvent_lift(B_coarse, D, ρ, R_w_coarse)

M_L2_fine = upper_bound_L2_opnorm(BallMatrix(Q_fine.L))
R_w_fine = coarse_fine_weak_resolvent(B_fine, D, ρ, K_z; N = 15, M_k_weak = M_L2_fine)
```

`run_certification` bounds the ``L^2`` resolvent of the coarse matrix on the circle;
[`strong_resolvent_lift`](@ref) turns it into a bound `K_z` on the strong resolvent of the
transfer operator; `upper_bound_L2_opnorm` of BallArithmetic bounds the ``L^2`` norm of the
fine matrix; and [`coarse_fine_weak_resolvent`](@ref) returns a bound on the ``L^2`` resolvent
of the fine discretization on the same circle, `Inf` where its hypothesis fails at that `N`.
The example sweeps ``\rho`` over `[0.85, 0.9, 0.95]` and `N` over a list of values.

On a small circle ``|z - 1| = r``, [`projector_distance_bound`](@ref) runs the three steps and
bounds the distance between the Riesz projectors of the transfer operator and of the fine
discretization:

```julia
pres = projector_distance_bound(B_coarse, B_fine, D, Q_coarse, Q_fine, 0.1;
                                samples = 256, N = 15)
pres.projector_distance
```

## Further

- [The Fourier scheme in W^{k,1}](SobolevFourier.md): the weighted operators and their
  constants.
- [Choosing a basis](choosing_basis.md): `FourierAnalytic` and the other strong norms of the
  Fourier bases.
