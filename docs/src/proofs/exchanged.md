# Proof: the exchanged estimate

The statement and the derivation below are the package's and are not in
[GalatoloEtAl2023](@cite): [GalatoloEtAl2023; Remark 3.9](@cite) only observes that in Theorem 3.4
the roles of ``L`` and ``Q_h`` could be exchanged. They are reproduced from the docstring of
`distance_from_invariant_residual`, in the notation of the paper (``\|\cdot\|`` the weak norm).

## Hypotheses

- ``L`` preserves the integral, ``\|L\|_{L^1} \le 1``, and satisfies (2),
  ``\|Lf\|_s \le A\|f\|_s + B\|f\|_{L^1}``, with ``A < 1``; ``\|\cdot\|_{L^1} \le \|\cdot\|``.
- ``Q_h`` is the ``i``-preserving discretized operator of a compatible discretization, and
  ``C_k \ge \|Q_h^k|_{\mathcal U_h^0}\|``.
- ``(c_s, c_w)`` satisfy ``\|(L - Q_h)v\| \le Kh(c_s\|v\|_s + c_w\|v\|_{L^1})``; by Lemma 3.5 and
  (2), ``(c_s, c_w) = (2(\|L\| + A), 2B)`` (`projection_defect_coefficients`).
- ``L`` has a unique invariant probability density ``h``.

## Derivation

Let ``\bar w = w/\int w`` and ``r = L\bar w - \bar w``, so that ``i(r) = 0``. Then

```math
\bar w - h = -\sum_{k\ge0}L^kr, \qquad \|h - \bar w\| \le \sum_{k\ge0}W_k,
\qquad W_k := \|L^kr\|,\ S_k := \|L^kr\|_s .
```

**The norms of the residual.** Writing ``r = (L - Q_h)\bar w + (Q_h\bar w - \bar w)``,

```math
W_0 \le \frac{\varepsilon_1 + Kh(c_s\|w\|_s + c_w\|w\|_{L^1})}{1 - \varepsilon_2}, \qquad
S_0 \le \frac{(1 + A)\|w\|_s + B\|w\|_{L^1}}{1 - \varepsilon_2},
```

the second from one step of (2) applied to ``w`` and the triangle inequality.

**Two recursions.** From ``L^k = Q_h^k + \sum_{j<k}Q_h^j(L - Q_h)L^{k-1-j}`` and the iterated
inequality (2),

```math
S_k \le A^kS_0 + B\sum_{i<k}A^iW_{k-1-i}, \qquad
W_k \le C_kW_0 + Kh\sum_{j<k}C_j\big(c_sS_{k-1-j} + c_wW_{k-1-j}\big) .
```

**Summation.** With ``\Sigma_C \ge \sum_{k\ge0}C_k`` (`infinite_sum_norms`), summing over
``k \ge 0``,

```math
\Sigma_S \le \frac{S_0}{1-A} + \frac{B}{1-A}\Sigma_W, \qquad
\Sigma_W \le \Sigma_CW_0 + Kh\,\Sigma_C\big(c_s\Sigma_S + c_w\Sigma_W\big),
```

whence, if the denominator is positive (the code throws an error otherwise),

```math
\|h - \bar w\| \le \Sigma_W \le
\frac{\Sigma_CW_0 + Kh\,\Sigma_C\,c_s\,S_0/(1-A)}{1 - Kh\,\Sigma_C\big(c_sB/(1-A) + c_w\big)} .
```

The same bound holds for every partial sum, so the series converges absolutely. Finally
``\|h - w\| \le \Sigma_W + \frac{\varepsilon_2}{1-\varepsilon_2}\|w\|``.

!!! note "To check"
    - The bound on ``W_k`` applies ``C_k`` to ``r`` and ``C_j`` to ``(L - Q_h)L^{k-1-j}r``; these
      have zero integral but do not lie in ``\mathcal U_h`` in general, while ``C_j`` bounds
      ``Q_h^j`` on ``\mathcal U_h^0``. The docstring says "all vectors have zero integral, so the
      restricted norms apply". The same point arises in the proof of Theorem 3.4.
    - The identity ``\bar w - h = -\sum_kL^kr`` is justified in the docstring by the uniqueness of
      ``h`` and the absolute convergence of the series.

Back to [The error of the fixed point](../theory_fixed_point.md).
