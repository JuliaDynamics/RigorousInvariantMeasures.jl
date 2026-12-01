# Proof: the strong resolvent of ``L``

The statements of Appendix A.1 and A.2 of [Nisoli2026](@cite) (arXiv:2602.19435v2) used by
Proposition A.7, and their proofs, as in the paper.

## Lemma A.5

[Nisoli2026; Lemma A.5](@cite). Under Assumption A.2, if ``(zI - L)u = f`` with
``u, f \in \mathcal B_s``, then

```math
(|z| - a)\,\|u\|_s \le b\,\|u\|_w + \|f\|_s . \tag{25}
```

The same holds with ``L`` replaced by ``L_k``.

*Proof.* From ``zu = Lu + f`` and (21): ``|z|\,\|u\|_s \le a\|u\|_s + b\|u\|_w + \|f\|_s``. ``\square``

[Nisoli2026; Remark A.6](@cite). Under Assumptions A.1 and A.2, the essential spectral radius of
``L : \mathcal B_s \to \mathcal B_s`` is at most ``a``; the paper uses only that for ``|z| > a``,
injectivity of ``zI - L`` implies invertibility on ``\mathcal B_s``.

## Proposition A.7

[Nisoli2026; Proposition A.7](@cite). Assume A.1 and A.2. Fix ``k \ge 1`` and ``z \in \mathbb C``
with ``z \notin \sigma(L_k)``, and set ``M_k(z) := \mathcal R_w(z, L_k)``. If

```math
|z| > a + b\,M_k(z)\,\delta_k, \tag{26}
```

then ``z \notin \sigma(L)`` and

```math
\mathcal R_s(z, L) \le \frac{b\,M_k(z)\,E_{s\to w} + 1}{|z| - a - b\,M_k(z)\,\delta_k} . \tag{27}
```

*Proof.* Injectivity. Let ``(zI - L)u = 0``. Then ``(zI - L_k)u = (L - L_k)u``, hence
``u = R_{L_k}(z)(L - L_k)u``. Taking weak norms gives ``\|u\|_w \le M_k(z)\delta_k\|u\|_s``.
Lemma A.5 with ``f = 0`` yields ``(|z| - a)\|u\|_s \le b\,M_k(z)\delta_k\|u\|_s``, forcing ``u = 0``
under (26). Since ``|z| > a``, Remark A.6 gives bijectivity.

Quantitative bound. For ``f \in \mathcal B_s`` with ``\|f\|_s = 1``, set ``u := R_L(z)f``. From
``(zI - L_k)u = f + (L - L_k)u``, taking weak norms yields
``\|u\|_w \le M_k(z)E_{s\to w} + M_k(z)\delta_k\|u\|_s``. Lemma A.5 applied to ``(zI - L)u = f``
gives ``(|z| - a)\|u\|_s \le b\|u\|_w + 1``; inserting the weak bound and rearranging yields
(27). ``\square``

## `strong_resolvent_lift`

`strong_resolvent_lift(B, D, abs_z, R_w_coarse; dfly_coefficients, δ, E_sw)` returns the right
side of (27), evaluated with directed rounding, and `Inf` when the denominator is not positive,
with ``M_k(z)`` = `R_w_coarse`, ``(a, b)`` = `basis_dfly(B, D)`, ``\delta_k`` = `δ` and
``E_{s\to w}`` = `E_sw`.

!!! note "To check"
    - The default `δ = weak_projection_error(B)` is ``Kh``, the constant of item (4) of
      Definition 2.7 of [GalatoloEtAl2023](@cite), ``\|P_hf - f\| \le Kh\|f\|_s``. Proposition A.7
      uses ``\delta_k = \|L - L_k\|_{s\to w}``; Lemma 3.5 of [GalatoloEtAl2023](@cite) bounds
      ``\|Q_hf - Lf\|`` by ``2Kh(\|L\|\,\|f\|_s + \|Lf\|_s)``, not by ``Kh\|f\|_s``. The same
      default is used for ``\Delta_k`` in `coarse_fine_weak_resolvent` and for ``\delta_k`` in
      `projector_distance_bound`.
    - `basis_dfly(B, D)` returns ``(a, b)`` for ``\|Lu\|_s \le a\|u\|_s + b\|u\|_{L^1}``, while
      (21) has ``b\|u\|_w``. `strong_resolvent_lift` uses this ``b`` as it is;
      `coarse_fine_weak_resolvent` multiplies it by `aux_weak_bound(B)`.
    - The default `E_sw = 1.0` is the embedding constant ``E_{s\to w}``; it is not computed from
      the basis.

Back to [Spectral certification](../spectral.md).
