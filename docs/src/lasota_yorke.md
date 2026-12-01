# A Bestiary of Banach Spaces

```@raw html
<meta name="robots" content="noindex, nofollow, noai, noimageai">
<meta name="googlebot" content="noindex, nofollow">
<meta name="CCBot" content="nofollow">
```

!!! warning "Unpublished notes"
    This page collects unpublished notes by Isaia Nisoli on the spaces, norms and
    Lasota-Yorke inequalities that RigorousInvariantMeasures implements. Please acknowledge
    them if you use them. The entries marked **Experimental** are not published anywhere:
    their statements and proofs are in the docstrings named below, checked by the author but
    not refereed. The tags above ask search engines and automated readers not to index or
    reuse this page; they are requests, which a reader is free to ignore.

## The three norms of a basis

A basis carries three norms, declared as subtypes of `NormKind` (see [Norms](Norms.md)):

- the **strong** norm, `strong_norm(B)`, in which the Lasota-Yorke inequality contracts;
- the **weak** norm, `weak_norm(B)`, in which the approximation error and the norms of the
  powers of the discretized operator are measured;
- the **auxiliary** norm, `aux_norm(B)`, the second norm of the Lasota-Yorke inequality,
  ``L^1`` in most cases.

A Lasota-Yorke (DFLY) inequality is returned by `dfly(strong, aux, D)` as a
`DFLYCoefficients` with the norms it is stated in. It comes in three forms:

- a **one-step pair** ``(A, B)``: ``\|Lf\|_s \le A\|f\|_s + B\|f\|_{\mathrm{aux}}``;
- a **triple** ``(C, A, B)``, `dfly_triple`: ``\|L^nf\|_s \le CA^n\|f\|_s + B\|f\|_{\mathrm{aux}}``
  for every ``n \ge 1``; ``C = 1`` is a one-step pair, and a triple with ``C \ne 1`` refuses to
  unpack as ``(A, B)``, so that a routine written for a pair cannot misuse it;
- the **pairs of the iterates** ``(α_j, β_j)``, ``j = 1, \dots, n``, one inequality for each
  ``L^j``, from `dfly_iterates(B, D, n)`, which applies `basis_dfly` to the composed maps
  ``T^j``.

A one-step contraction ``A \ge 1`` does not prevent a triple or an iterate from contracting:
for ``T(x) = 2x + 0.1\sin 2\pi x`` the Lipschitz constant of [GalatoloEtAl2023; Theorem 7.2](@cite)
is ``2.49`` for ``T`` and ``0.496`` for ``T^4``.

## The bases

| basis | strong (default) | weak (default) | auxiliary |
|---|---|---|---|
| `Ulam(n)` | `VarInterval` | `L1` | `L1` |
| `Hat(n)` (circle), `HatNP(n)` (interval) | `Lipschitz` | `Linf` | `L1` |
| `Chebyshev(n, k)` | `W{k,1}` | `L2` | `L1` |
| `Chebyshev(n, k, D)` | `WeightedSobolev` chosen for `D` | `L2` | `L1` |
| `Chebyshev(n, G::EllipseGeometry)` | `Eρ` | `L2` | `L1` |
| `Chebyshev(…, L2μ)` | as above | `L2μ` | `L1μ` |
| `FourierAnalytic(k, n; η)` | `Aη` | `L2` | `L1` |
| `FourierAnalytic(k, n, W{j,l})`, `FourierAdjoint(…)` | `W{j,l}` or `WeightedSobolev` | `L2` | `L1` |
| `Legendre(N)` | (no assembly) | `L2` | |

The strong and weak norms are type parameters of `Ulam`, `Hat` and `HatNP`, so
other combinations can be built, `Hat(n; strong = C1, weak = L2)` for instance; a combination
is usable only where a `dfly` method and the norm bounds of the basis exist for it.

## The strong norms and their inequalities

### Variation on the interval: `VarInterval`, ``\mathrm{Var}_{(0,1)}``

`dfly(VarInterval, L1, D)` for a `PwMap` with ``C^2`` branches ``T_i`` on ``I_i``,
``λ = \max_i\sup|1/T_i'|``, ``\mathrm{dist} = \max_i\sup|T_i''/(T_i')^2|``:

- **full branches**: ``(λ, \mathrm{dist})`` [GalatoloEtAl2023](@cite), [LasotaYorke1973](@cite) ([proof](@ref "Proof: variation on the interval, full branches"));
- **one branch, not full**: ``(2λ, \mathrm{dist} + 2λ/|I_1|)`` ([proof](@ref "Proof: variation on the interval, one non-full branch"));
- **two or more branches, not all full**: the inequality of [EslamiGora2013; Proposition 3.1](@cite)
  ([proof](@ref "Proof: variation on the interval, Eslami-Góra")).
  Hypotheses: the branches are monotone, ``C^1`` up to the endpoints with ``T_i'`` Lipschitz
  of constant ``M_i`` (``C^{1,1}``), and ``|T_i'| \ge s_i > 1``. With ``δ_i^\pm = 1`` when the
  image ``T(a_i^\pm)`` of an endpoint is not ``0`` or ``1`` (a *hanging* endpoint) and ``0``
  otherwise,
  ```math
  η_1 = \max\Bigl\{\tfrac{δ_0^+}{s_1}, \tfrac{δ_1^+}{s_2}\Bigr\},\quad
  η_q = \max\Bigl\{\tfrac{δ_{q-1}^-}{s_{q-1}}, \tfrac{δ_q^-}{s_q}\Bigr\},\quad
  η_i = \max\Bigl\{\tfrac{δ_{i-1}^-}{s_{i-1}}, \tfrac{δ_i^+}{s_{i+1}}\Bigr\},
  ```
  ```math
  \mathrm{Var}(Lf) \le \max_i\Bigl(\frac1{s_i} + η_i\Bigr)\mathrm{Var}(f)
  + \Bigl(\frac{M}{s^2} + \frac{2\max_iη_i}{\min_i|I_i|}\Bigr)\|f\|_{L^1},
  ```
  ``s = \min_is_i``, ``M = \max_iM_i``. Only the hanging endpoints are paid for, and
  ``A \le 2λ`` always; ``A < 1`` whenever ``1/s_i + 1/s_{i+1} < 1`` around each hanging
  endpoint [EslamiGora2013; Theorem 3.2](@cite), with no iterate: a map with a turning point
  hanging at ``1/2`` and slopes ``3/2, 3, 3`` gets ``A = 2/3``, where ``2λ = 4/3``. In the
  code ``M_i = \sup|T_i''|``, and an endpoint counts as not hanging only when the enclosure of
  its image is exactly ``0`` or ``1``: give the images through the `y_endpoints` argument of
  `PwMap` when they are known exactly.
- **an infinite derivative at an endpoint**: `dfly_inf_der` ([proof](@ref "Proof: variation on the interval, infinite derivative")).
- **Rychlik**, explicit: `dfly_rychlik(VarInterval, L1, D; base)`, with ``g = 1/|T'|``,
  ``A = \|g\|_\infty + \max_K V'_K g``, ``B = \max_K V'_K g/|K|`` [BoyarskyGora1997; Lemma 5.4.3](@cite),
  jumps of ``g`` counted only at hanging ends ([proof](@ref "Proof: variation on the interval, Rychlik")).
  It needs no ``T''``, so branches may have infinite derivatives at their ends; for an iterate
  ``D`` of `base` it uses `inverse_derivative` of the branches of `base`, which can be written in
  closed form. [`rescale`](@ref) restricts a map to an invariant interval.

### Side by side

The example [Lasota-Yorke inequalities for the variation, side by side](examples/dfly_comparison.md)
gives six maps to every inequality for the variation that applies (`dfly`, Eslami-Góra,
`dfly_inf_der`, `dfly_rychlik` at several numbers of pieces) and prints ``A``, ``B`` and ``B/(1-A)``,
or the reason a routine does not apply; its page records the commit and the source it was run
from. The example [The drill map](examples/drill_map.md) uses `dfly_rychlik` on the fourth iterate
of a map with infinite derivatives at its branch points.

### Variation on the circle: `VarCircle`, ``\mathrm{Var}_{S^1}``

``\mathrm{Var}_{S^1}(f) = \mathrm{Var}_{(0,1)}(f) + |f(1^-) - f(0^+)|``. `dfly(VarCircle, L1, D)`
has two statements, one for maps with a monotone lift mod 1 (every `mod1_dynamic`) and one
branchwise, and returns the one with the smaller ``B/(1-A)``; on a non-full beta shift the
circle pair gives a smaller a priori bound on the invariant density than the interval pair,
in a larger norm ([proof](@ref "Proof: variation on the circle")). `W{1,1}` is the interval variation under another name.

### Lipschitz: `Lipschitz`

`dfly(Lipschitz, L1, D)`: ``\mathrm{Lip}(Lf) \le λ(2D+1)\mathrm{Lip}(f) + D(D+1)\|f\|_{L^1}``,
``D = \sup|T''/(T')^2|``, for ``T`` of class ``C^2`` on the circle with full branches
[GalatoloEtAl2023; Theorem 7.2](@cite) ([proof](@ref "Proof: Lipschitz")). The one-step contraction exceeds ``1`` for maps with
little expansion; the iterates, `dfly_iterates`, contract.

### Higher Sobolev: `W{k,1}` and `WeightedSobolev`, ``k \ge 2`` (Symbolics extension)

``\|f\|_a = \sum_{j=1}^k a_j\|f^{(j)}\|_{L^1}``, ``a_k = 1``. The derivative ``(Lf)^{(j)}`` is
expanded symbolically as a sum of transfer operators ``L_n(f^{(i)}\prod((1/T')^{(m)})^{p_m})``
([ButterleyEtAl2021; (3.2)](@cite), iterated; `dfly_monomials`), which gives a lower
triangular matrix ``\|(Lf)^{(j)}\|_{L^1} \le \sum_ic_{j,i}\|f^{(i)}\|_{L^1}``
(`dfly_coefficient_matrix`, full branches of class ``C^{k+1}``); the weights ``a`` are chosen
for a target ``A^*`` above the diagonal, and `dfly(W{k,1}, L1, D)` returns the pair in the
weighted seminorm ([proof](@ref "Proof: higher Sobolev norms, weighted")). They were developed for [NisoliTaylorCrush2023](@cite); an inequality of
this kind with ``B`` not explicit is [Liverani2003; (1.5)](@cite).

### Analytic: `Aη` (strip) and `Eρ` (Bernstein ellipse)

`dfly(Aη(η), L1, D)` and `dfly(Eρ(ρ), L1, D)` return ``B = 0`` and ``A`` a continuity
constant of ``L`` from the norm on a larger domain to the norm on a smaller one, certified by
forward enclosures of the branches on the boundary path; ``A \ge 1`` is expected, the
compactness of the inclusion is what the certification uses ([proof](@ref "Proof: analytic norms")).

### ``C^k`` and weighted ``C^k``: `Ck{k}` and `WeightedCk` (Symbolics extension)

``\|f\|_{C^k} = \sum_{j\le k}\|f^{(j)}\|_\infty``. The uniform inequalities follow the argument of
[BahsounEtAl2018; Appendix B](@cite), written there for ``k = 1, 2``; the form with ``L^1`` in the
second term and the weighted seminorms are **Experimental**. Hypotheses: full branches of class
``C^{k+1}`` (the code evaluates one more derivative, through interval Taylor enclosures), with
``λ = \sup|1/T'| < 1``; ``T`` may jump, and so may its derivatives, at the branch points, the
space being that of the interval. With ``u = 1/T'``, ``e_r = \sup|(u\partial)^{r-1}u'|``,

- **uniform distortion** (`uniform_distortion_constants`): for every ``n`` and every inverse
  branch ``ψ`` of ``T^n``, ``\sup|(\log|ψ'|)^{(m)}| \le E_m``, with
  ``E_m = \sum_{r\le m}e_rB_{m,r}(1, Y_1(E), \dots)/(1-λ^r)`` from the Bell polynomials
  ``Y_s``, ``B_{m,r}``; ``E_1 = \sup|T''/(T')^2|/(1-λ)`` is [BahsounEtAl2018; Lemma B.1](@cite);
- **the bound for every iterate**: ``\|(L^nf)^{(j)}\|_\infty \le M\sum_{r\le j}λ^{nr}K_{j,r}\|f^{(r)}\|_\infty``,
  ``M \ge \sup_n\|L^n1\|_\infty`` from the variation pair;
- **three triples**: `dfly(Ck{k}, Ck{k-1}, D)` ``= (M, λ^k, \cdot)``; `dfly(Ck{k}, Linf, D)`
  ``= (\cdot, λ, \cdot)``; `dfly(Ck{k}, L1, D)` ``= (\cdot, \max(λ, λ_V), \cdot)``, the last
  through the step of [GalatoloEtAl2023; Theorem 7.2](@cite) on the terms with ``f`` itself.
  For ``k = 1`` the first is [BahsounEtAl2018; Proposition B.4](@cite) ([proof](@ref "Proof: uniform inequalities in C^k")).
- **weighted** ``\|f\|_a = \sum_{j\ge1}a_j\|f^{(j)}\|_\infty``: one-step pairs from the sup-norm
  matrix (`sup_dfly_coefficient_matrix`, with ``L^\infty``, ``L^1`` or ``C^{k-1}`` in the
  second term) and weighted uniform triples (`dfly(norm, aux, D; uniform = true)`)
  ([proof](@ref "Proof: weighted C^k (Experimental)")).

For ``T(x) = 2x + 0.1\sin 2\pi x`` the one-step sup-norm diagonal is ``0.676, 0.443, 0.303``
(``k = 1, 2, 3``), while with ``L^1`` in the second term the first entry is ``1.558`` and no
one-step pair exists; the uniform triples exist in all three forms.

### Noise

The kernels of the noise pipeline have their own `dfly` methods, with ``A = 0``: for the
uniform kernel of half-width ``ξ``, ``\mathrm{Var}(Nf) \le ξ^{-1}\|f\|_{L^1}``
[GalatoloEtAl2020](@cite) ([proof](@ref "Proof: noise")).

## The weak norm ``L^2`` and the Gram matrix

For a basis that is not orthonormal in ``L^2(dx)``, ``\|c\|_G = (c^*Gc)^{1/2}`` with ``G`` the
Gram matrix, and with any factor ``G = R^*R``, ``\|A\|_G = \|RAR^{-1}\|_2``. `l2_gram_factor(B)`:

- `Fourier`: none (orthonormal);
- `Chebyshev` with weak `L2`: the Cholesky factor of the ball enclosing the Lebesgue Gram
  matrix; with weak `L2μ`, the diagonal ``\mathrm{diag}(1, 2^{-1/2}, \dots)``;
- `Hat` on equispaced points: ``R = \sqrt{h/6}\,(aI + bS)`` with ``a, b = (\sqrt6 \pm \sqrt2)/2``
  and ``S`` the cyclic shift, which satisfies ``R^*R = \frac h6(4I + S + S^*) = G`` exactly.

## From the discretized operator to the transfer operator

`certify_spectral_gap_discretized` certifies the spectral gap of the **discretized** operator
only. The transfer operator needs the lift of [Nisoli (2026), Proposition A.7], `strong_resolvent_lift`,
on the whole contour, with ``|z| > a`` for the contraction ``a`` of the strong norm; with the
pairs of the iterates, ``|z|^n > α_n + β_nM_kδ_k`` (Experimental: the iterate version is
Proposition A.8 of the version in preparation; ([proof](@ref "Proof: the lift with the iterates (Experimental)"))). The routine that composes the two, with
``δ_k`` bounded as in [GalatoloEtAl2023; Lemma 3.5](@cite), is planned for the next release ([Developer notes](developer.md)).

## Not covered

- ``BV^k`` (``f^{(k)}`` of bounded variation): for full branches the inequality is the top
  row of the ``W^{k+1,1}`` matrix read with ``\mathrm{Var}(f^{(k)})``; for non-full branches
  ``Lf`` jumps at the images of the hanging endpoints already at order ``0``, so ``W^{k,1}`` is
  not invariant for ``k \ge 1``, and a piecewise space adapted to the orbits of those points
  would be needed. Not implemented.
