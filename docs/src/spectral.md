# Spectral certification

Appendix A of [Nisoli2026](@cite) (arXiv:2602.19435v2), in the paper's notation:
``(\mathcal B_s, \|\cdot\|_s) \hookrightarrow (\mathcal B_w, \|\cdot\|_w)`` is a compact embedding
with constant ``E_{s\to w}``, ``\mathcal R_s(z, A) := \|R_A(z)\|_{s\to s}`` and
``\mathcal R_w(z, A) := \|R_A(z)\|_{w\to w}``.

## Setting

[Nisoli2026; Assumption A.2](@cite): ``L`` and the finite-rank operators ``L_k`` satisfy, for
constants ``a, b, M \in (0, \infty)`` and all ``u \in \mathcal B_s``,

```math
\|Lu\|_s \le a\|u\|_s + b\|u\|_w, \qquad \|Lu\|_w \le M\|u\|_w, \tag{21}
```

and the same for ``L_k`` (22); ``\delta_k := \|L - L_k\|_{s\to w}``.
[Nisoli2026; Assumption A.3](@cite) asks that ``L_k = \pi_kL\pi_k`` for a nested family of
projections, and [Nisoli2026; Assumption A.12](@cite) that
``E_{k,w\to s} := \sup_{u\in E_k\setminus\{0\}}\|u\|_s/\|u\|_w`` be bounded, with
``E_k = \operatorname{Ran}(\pi_k)``.

[Nisoli2026; Lemma A.4](@cite): for ``n \ge 1``,

```math
\|L^nu\|_s \le a^n\|u\|_s + b_n\|u\|_w, \qquad \|L^nu\|_w \le M^n\|u\|_w, \qquad
b_n := b\sum_{j=0}^{n-1}a^{n-1-j}M^j , \tag{24}
```

and the same with ``L_k``. Implemented by `bN_constant(a, b, M, n)`.

## The strong resolvent of ``L``

[Nisoli2026; Proposition A.7](@cite): assume A.1 and A.2; fix ``k \ge 1`` and
``z \notin \sigma(L_k)``, and set ``M_k(z) := \mathcal R_w(z, L_k)``. If

```math
|z| > a + b\,M_k(z)\,\delta_k , \tag{26}
```

then ``z \notin \sigma(L)`` and

```math
\mathcal R_s(z, L) \le \frac{b\,M_k(z)\,E_{s\to w} + 1}{|z| - a - b\,M_k(z)\,\delta_k} . \tag{27}
```

Implemented by `strong_resolvent_lift(B, D, abs(z), R_w_coarse)`, with ``M_k(z)`` bounded by
`R_w_coarse` (from `run_certification` of CertifiedPseudospectra on the matrix of ``L_k``).
[Proof](proofs/nisoli_a7.md).

!!! warning "Experimental"
    On the branch `spectral-gap-routes`, `strong_resolvent_lift` also accepts the Lasota-Yorke
    pairs of the iterates ``L, L^2, \dots, L^n``. That bound is Prop. A.8 in the version of
    [Nisoli2026](@cite) in preparation, not the Remark A.8 of arXiv v2; it will be stated here
    when that branch merges, and its proof is the section "Proof: the lift with the iterates
    (Experimental)" of `dfly_proofs.md` on that branch.

## The weak resolvent of a finer discretization

[Nisoli2026; Proposition A.14](@cite): assume A.1 to A.3 and A.12; fix ``k \ge 1`` and ``z`` with
``|z| > a`` and ``z \in \rho(L)``; write ``K(z) := \mathcal R_s(z, L)`` and
``\Delta_k := \|L - L_k\|_{s\to w}``. For ``N \ge 1`` let

```math
S_N^{(k)}(z) := \frac1{|z|}\sum_{\ell=0}^{N-1}\frac{\|L_k^\ell\|_{w\to w}}{|z|^\ell}, \qquad
\widetilde\beta_N(z) := \frac1{|z|^N}\,\Delta_k\,K(z)\,\big(a^NE_{k,w\to s} + b_N\big). \tag{32--33}
```

If ``\widetilde\beta_N(z) < 1``, then ``z \in \rho(L_k)`` and

```math
\mathcal R_w(z, L_k) \le
\frac{S_N^{(k)}(z) + |z|^{-N}E_{s\to w}K(z)\big(a^NE_{k,w\to s} + b_N\big)}{1 - \widetilde\beta_N(z)} . \tag{34}
```

Implemented by `coarse_fine_weak_resolvent(B, D, abs(z), K_z; N)`, which returns `Inf` when
``\widetilde\beta_N(z) \ge 1``, and by `coarse_fine_weak_resolvent_auto_N`, which chooses ``N``.
[Proof](proofs/nisoli_a14.md).

## The Riesz projectors

[Nisoli2026; Lemma A.11](@cite): if ``z \in \rho(L) \cap \rho(L_k)``, then

```math
\|R_{L_k}(z) - R_L(z)\|_{s\to w} \le \mathcal R_w(z, L_k)\,\delta_k\,\mathcal R_s(z, L) . \tag{30}
```

Its proof is the identity ``R_{L_k}(z) - R_L(z) = R_{L_k}(z)(L - L_k)R_L(z)`` and the bound
``\|(L - L_k)v\|_w \le \delta_k\|v\|_s``. `projector_distance_bound` integrates (30) over a circle
``|z - \lambda| = r``, with Proposition A.7 for ``\mathcal R_s(z, L)`` and Proposition A.14 for
``\mathcal R_w(z, L_k)``, and bounds the distance between the Riesz projectors of ``L`` and of the
fine discretization.

## The spectral gap of the discretized operator

[`certify_spectral_gap`](@ref) certifies the resolvent of the discretized operator on a circle
centred at ``0`` that separates the eigenvalue ``1`` from the rest of the spectrum; the count of
eigenvalues inside and outside the circle is that of the enclosure theorems
[Nisoli2026; Propositions 2.4 and 2.6](@cite) and [BlumenthalEtAl2025; Theorem 2.8](@cite).

The functions are documented in [Norms of powers](NormsOfPowers.md).
