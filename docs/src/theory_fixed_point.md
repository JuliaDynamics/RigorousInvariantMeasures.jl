# The error of the fixed point

Section 3 and Corollary 8.3 of [GalatoloEtAl2023](@cite), in the paper's notation: ``u`` is the
fixed point of ``L`` with ``i(u) = 1``, ``u_h`` a vector of ``\mathcal U_h``, and

```math
\mathcal U_h^0 := \{v \in \mathcal U_s : i(v) = 0\} \cap \mathcal U_h
```

([GalatoloEtAl2023; Definition 3.1](@cite)).

## The a posteriori bound

[GalatoloEtAl2023; Theorem 3.4](@cite): let ``Q_h`` be an ``i``-preserving discretized operator and
``u_h \in \mathcal U_h`` with ``\|Q_h u_h - u_h\| \le \varepsilon`` and ``i(u_h) = 1``; let
``C_k`` be such that

```math
\big\|Q_h^k|_{\mathcal U_h^0}\big\| \le C_k, \quad k \in \mathbb N, \tag{12}
```

and suppose that ``\sum_{k\ge0} C_k < \infty``. Then

```math
\|u - u_h\| \le \Big(\sum_{k=0}^\infty C_k\Big)\big(2Kh(1 + \|L\|)\|u\|_s + \varepsilon\big). \tag{13}
```

[Proof](proofs/gmnp_thm3_4.md), together with the two statements it uses:

[GalatoloEtAl2023; Lemma 3.5](@cite): for ``L`` ``i``-preserving and a compatible discretization,

```math
\|Q_h f - Lf\| \le 2Kh\big(\|L\|\,\|f\|_s + \|Lf\|_s\big) .
```

Implemented, with the Lasota-Yorke inequality (2) inserted for ``\|Lf\|_s``, by
`projection_defect_coefficients(B, D)`, which returns ``(c_s, c_w) = (2(\|L\| + A), 2B)``; the
method for `Ulam` returns its own constants.

[GalatoloEtAl2023; Corollary 3.6](@cite): if ``u \in \mathcal U_s`` is a fixed point of ``L``,
``\|Q_h u - u\| \le 2Kh(\|L\| + 1)\|u\|_s``.

## Summing the norms of powers

[GalatoloEtAl2023; Lemma 3.7](@cite): if ``\|Q_h^k|_{\mathcal U_h^0}\| \le C_k`` for
``k = 0, 1, \dots`` and ``C_m < 1`` for some positive integer ``m``, then

```math
\sum_{k=0}^\infty C_k \le \frac{1}{1 - C_m}\,(C_0 + C_1 + \dots + C_{m-1}) < \infty,
```

and there are ``C > 0``, ``\lambda_2 \in (0,1)`` with ``\|Q_h^k|_{\mathcal U_h^0}\| \le C\lambda_2^k``.
The first estimate is `infinite_sum_norms(norms)` with ``C_0 = 1``, ``C_k`` = `norms[k]` and ``m``
= `length(norms)`. [Proof](proofs/gmnp_thm3_4.md).

## A computed vector that is not normalised

[GalatoloEtAl2023; Corollary 8.3](@cite): under the hypotheses of Theorem 3.4 and Lemma 3.7, let
``\tilde u_h`` be such that ``\|Q_h\tilde u_h - \tilde u_h\| \le \varepsilon_1`` and
``|i^*\tilde u_h - 1| \le \varepsilon_2 < 1``. Then

```math
\|u - \tilde u_h\| \le \frac{C_0 + \dots + C_{m-1}}{1 - C_m}
\Big(2Kh(1 + \|L\|)\|u\|_s + \frac{\varepsilon_1}{1 - \varepsilon_2}\Big)
+ \frac{\varepsilon_2}{1 - \varepsilon_2}\,\|\tilde u_h\| .
```

This is the bound returned by `distance_from_invariant(B, D, Q, w, norms)`, with ``\tilde u_h`` =
`w`, ``\varepsilon_1`` = `residualbound(B, weak_norm(B), Q, w)`, ``\varepsilon_2`` the distance of
`integral_covector(B) * w` from ``1``, ``\|u\|_s \le B/(1-A)`` from (6) with ``\|u\|_{L^1} = 1``,
and ``\|L\|`` = `bound_weak_norm_abstract(B, D)`. [Proof](proofs/normalisation.md).

## The exchanged estimate

[GalatoloEtAl2023; Remark 3.9](@cite) observes that the roles of ``L`` and ``Q_h`` could be
exchanged in Theorem 3.4. `distance_from_invariant_residual` implements such an exchanged bound,
expanding the error in powers of ``L`` and driving it by the computed residual of the candidate:
with ``\Sigma_C \ge \sum_k C_k``, ``W_0, S_0`` bounds for the weak and strong norms of the residual
``L\bar w - \bar w`` and ``(c_s, c_w)`` as above,

```math
\|h - \bar w\| \le
\frac{\Sigma_C W_0 + Kh\,\Sigma_C\,c_s\,S_0/(1-A)}{1 - Kh\,\Sigma_C\,\big(c_s B/(1-A) + c_w\big)} .
```

The statement and its proof are the package's, written in the docstring of
`distance_from_invariant_residual`; Remark 3.9 does not state them.
[Proof](proofs/exchanged.md).
