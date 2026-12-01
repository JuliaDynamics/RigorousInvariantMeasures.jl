# Proof: the weak resolvent of a finer discretization

The statements of Appendix A.3 of [Nisoli2026](@cite) (arXiv:2602.19435v2) used by Proposition
A.14, and their proofs, as in the paper.

## Lemma A.4

[Nisoli2026; Lemma A.4](@cite). Under Assumption A.2, for every ``n \ge 1`` and
``u \in \mathcal B_s``,

```math
\|L^nu\|_s \le a^n\|u\|_s + b_n\|u\|_w, \qquad \|L^nu\|_w \le M^n\|u\|_w,
\qquad b_n := b\sum_{j=0}^{n-1}a^{n-1-j}M^j . \tag{24}
```

The same bounds hold with ``L`` replaced by ``L_k``.

*Proof.* Iterate the weak bound and insert ``\|L^ju\|_w \le M^j\|u\|_w`` into the strong
inequality. ``\square``

## Lemma A.13

[Nisoli2026; Lemma A.13](@cite). Under Assumptions A.2 and A.12, for every ``k, N \ge 1`` and
``f \in E_k``,

```math
\|L_k^Nf\|_s \le \big(a^NE_{k,w\to s} + b_N\big)\|f\|_w . \tag{31}
```

*Proof.* Apply Lemma A.4 to ``f \in E_k \subset \mathcal B_s`` and use
``\|f\|_s \le E_{k,w\to s}\|f\|_w``. ``\square``

## Proposition A.14

[Nisoli2026; Proposition A.14](@cite). Assume A.1 to A.3 and A.12. Fix ``k \ge 1`` and
``z \in \mathbb C`` with ``|z| > a`` and ``z \in \rho(L)``. Write ``K(z) := \mathcal R_s(z, L)`` and
``\Delta_k := \|L - L_k\|_{s\to w}``. Let ``N \ge 1`` and define

```math
S_N^{(k)}(z) := \frac1{|z|}\sum_{\ell=0}^{N-1}\frac{\|L_k^\ell\|_{w\to w}}{|z|^\ell}
\le \frac1{|z|}\sum_{\ell=0}^{N-1}\Big(\frac M{|z|}\Big)^\ell, \qquad
\widetilde\beta_N(z) := \frac1{|z|^N}\,\Delta_k\,K(z)\,\big(a^NE_{k,w\to s} + b_N\big) . \tag{32--33}
```

If ``\widetilde\beta_N(z) < 1``, then ``z \in \rho(L_k)`` and

```math
\mathcal R_w(z, L_k) \le
\frac{S_N^{(k)}(z) + |z|^{-N}E_{s\to w}K(z)\big(a^NE_{k,w\to s} + b_N\big)}{1 - \widetilde\beta_N(z)} . \tag{34}
```

*Proof* (as in the paper). Fix ``f \in \mathcal B_w`` and consider ``u \in \mathcal B_s`` solving
``(zI - L_k)u = f`` (existence follows from the a priori bound below). Rewrite the equation as
``(zI - L)u = f + (L - L_k)u``. Applying ``R_L(z)`` yields
``u = R_L(z)f + R_L(z)(L - L_k)u``. Taking weak norms and using
``\|(L - L_k)u\|_w \le \Delta_k\|u\|_s`` gives

```math
\|u\|_w \le E_{s\to w}K(z)\|f\|_s + E_{s\to w}K(z)\Delta_k\|u\|_s . \tag{35}
```

Next, from ``(zI - L_k)u = f``, the truncated Laurent identity

```math
u = \frac1z\sum_{\ell=0}^{N-1}\frac{L_k^\ell f}{z^\ell} + \frac1{z^N}L_k^Nu
```

gives, taking weak norms, ``\|u\|_w \le S_N^{(k)}(z)\|f\|_w + |z|^{-N}\|L_k^Nu\|_w``. Using
``\|L_k^Nu\|_w \le E_{s\to w}\|L_k^Nu\|_s`` and Lemma A.13 (with ``L_k^N`` landing in the
finite-dimensional range),

```math
\|L_k^Nu\|_w \le E_{s\to w}\big(a^N\|u\|_s + b_N\|u\|_w\big) .
```

Inserting this into the previous inequality and rearranging,

```math
\big(1 - |z|^{-N}E_{s\to w}b_N\big)\|u\|_w \le S_N^{(k)}(z)\|f\|_w + |z|^{-N}E_{s\to w}a^N\|u\|_s .
```

Now substitute the bound (35) into the right-hand side through ``\|u\|_s`` and collect terms so
that the coefficient of ``\|u\|_w`` becomes ``1 - \widetilde\beta_N(z)``; one obtains

```math
\|u\|_w \le \frac{S_N^{(k)}(z)\|f\|_w + |z|^{-N}E_{s\to w}K(z)\big(a^NE_{k,w\to s} + b_N\big)\|f\|_w}{1 - \widetilde\beta_N(z)},
```

where ``\|f\|_s \le E_{k,w\to s}\|f\|_w`` was also used for ``f \in E_k``. This proves that
``zI - L_k`` is injective with bounded inverse on the finite-dimensional range, hence
``z \in \rho(L_k)`` and (34) holds. ``\square``

!!! note "To check"
    - The bound ``\|L_k^Nu\|_w \le E_{s\to w}(a^N\|u\|_s + b_N\|u\|_w)`` is Lemma A.4 for ``L_k``;
      the paper cites Lemma A.13, which bounds ``\|L_k^Nf\|_s`` by ``\|f\|_w`` alone.
    - The step "substitute the bound (35) into the right-hand side through ``\|u\|_s``" is
      reproduced as printed: (35) bounds ``\|u\|_w`` in terms of ``\|u\|_s``, and the displayed
      inequalities do not show how the coefficient ``1 - \widetilde\beta_N(z)``, which contains
      ``\Delta_kK(z)``, arises from them.
    - The proof starts from ``f \in \mathcal B_w`` and ends with ``f \in E_k``.

## `coarse_fine_weak_resolvent`

`coarse_fine_weak_resolvent(B, D, abs_z, K_z; N, M_k_weak)` returns the right side of (34),
evaluated with directed rounding, and `Inf` when ``\widetilde\beta_N(z) \ge 1``, with ``(a, b)``
from `basis_dfly(B, D)` and ``b`` multiplied by `aux_weak_bound(B)`, ``M`` = `M_aux` (default
``1``) in ``b_N`` (`bN_constant`), ``\Delta_k`` = `Δ_k` (default `weak_projection_error(B)`),
``E_{s\to w}`` = `E_sw` (default ``1``), ``E_{k,w\to s}`` = `strong_weak_bound(B)`, and
``S_N^{(k)}(z)`` from `M_k_weak`, either one bound for every ``\|L_k^\ell\|_{w\to w}`` or a vector
of them. The defaults are the subject of the note on
[The strong resolvent of ``L``](nisoli_a7.md).

Back to [Spectral certification](../spectral.md).
