# Proof: a computed vector that is not normalised

[GalatoloEtAl2023; Corollary 8.3](@cite). Under the hypotheses of Theorem 3.4 and Lemma 3.7, let
``\tilde u_h`` be a vector such that ``\|Q_h\tilde u_h - \tilde u_h\| \le \varepsilon_1`` and
``|i^*\tilde u_h - 1| \le \varepsilon_2 < 1``. Then

```math
\|u - \tilde u_h\| \le \frac{C_0 + C_1 + \dots + C_{m-1}}{1 - C_m}
\Big(2Kh(1 + \|L\|)\|u\|_s + \frac{\varepsilon_1}{1 - \varepsilon_2}\Big)
+ \frac{\varepsilon_2}{1 - \varepsilon_2}\,\|\tilde u_h\| .
```

*Proof* (as in the paper). Set ``u_h = \tilde u_h/i^*\tilde u_h``. Then

```math
\|Q_hu_h - u_h\| = \frac{\|Q_h\tilde u_h - \tilde u_h\|}{i^*\tilde u_h} \le \frac{\varepsilon_1}{1 - \varepsilon_2},
\qquad
\|u_h - \tilde u_h\| \le \Big\|\frac{1 - i^*\tilde u_h}{i^*\tilde u_h}\,\tilde u_h\Big\|
\le \frac{\varepsilon_2}{1 - \varepsilon_2}\,\|\tilde u_h\| .
```

Combining these two bounds with (13) and the first point of Lemma 3.7 gives the result. ``\square``

The first bound is (13) applied to the normalised vector ``u_h``, with
``\varepsilon = \varepsilon_1/(1 - \varepsilon_2)``; the second is the distance between
``u_h`` and ``\tilde u_h``, and the triangle inequality adds them.

## The bound computed by `distance_from_invariant`

`distance_from_invariant(B, D, Q, w, norms)` returns (`src/GenericEstimate.jl`, lines 70 and 71)

```math
C_s\Big(2K_h(1 + \|L\|)\,u_s + \frac{\varepsilon_1}{1 - \varepsilon_2}\Big)
+ \frac{\varepsilon_2}{1 - \varepsilon_2}\,\|w\|,
```

evaluated with upward rounding, where

| symbol | value in the code | in Corollary 8.3 |
|---|---|---|
| ``C_s`` | `infinite_sum_norms(norms)` ``= (1 + \sum_{k<m}\text{norms}[k])/(1 - \text{norms}[m])`` | ``(C_0 + \dots + C_{m-1})/(1 - C_m)`` with ``C_0 = 1`` |
| ``K_h`` | `weak_projection_error(B)` | ``Kh`` |
| ``\Vert L\Vert `` | `bound_weak_norm_abstract(B, D)` | ``\Vert L\Vert `` |
| ``u_s`` | `invariant_measure_strong_norm_bound(B, D)` | ``\Vert u\Vert _s \le B/(1-A)`` by (6), with ``\Vert u\Vert _{L^1} = 1`` |
| ``\varepsilon_1`` | `residualbound(B, weak_norm(B), Q, w)` | ``\varepsilon_1`` |
| ``\varepsilon_2`` | `mag(integral_covector(B) * w - 1)` | ``\varepsilon_2`` |
| ``\Vert w\Vert `` | `normbound(B, weak_norm(B), w)` | ``\Vert \tilde u_h\Vert `` |

This is the bound of Corollary 8.3 term by term.

Back to [The error of the fixed point](../theory_fixed_point.md).
