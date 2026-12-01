# Proof: the coarse-fine estimate

[GalatoloEtAl2023; Theorem 4.5](@cite). Let ``Q_h, Q_{h_F}`` be two ``i``-preserving
discretizations of the same Perron operator ``L``, obtained with projections such that
``P_hP_{h_F} = P_{h_F}P_h = P_h``. Then, for each ``f \in \mathcal U_{h_F}^0``,

```math
\|(Q_h^m - Q_{h_F}^m)f\| \le 2Kh\sum_{k=0}^{m-1}C_{m-1-k}
\big(\|Q_{h_F}\|\,\|Q_{h_F}^kf\|_s + \|Q_{h_F}^{k+1}f\|_s\big),
```

where ``\|Q_h^k|_{\mathcal U_h^0}\| \le C_k``.

*Proof* (as in the paper). The key observation is that ``L_{h_F} = P_{h_F}Q_hP_{h_F}``, so
``Q_h`` can be regarded as a further discretization of the operator ``Q_{h_F}``, rather than a
discretization of ``L``. In particular, Lemma 3.5 applies with ``Q_{h_F}`` in place of ``L``.
The rest follows from a telescopic sum:

```math
\|(Q_h^m - Q_{h_F}^m)f\| \le \sum_{k=0}^{m-1}\|Q_h^{m-1-k}(Q_h - Q_{h_F})Q_{h_F}^kf\|
\le \sum_{k=0}^{m-1}C_{m-1-k}\,2Kh\big(\|Q_{h_F}\|\,\|Q_{h_F}^kf\|_s + \|Q_{h_F}^{k+1}f\|_s\big) . \qquad\square
```

!!! note "To check"
    - The identity ``L_{h_F} = P_{h_F}Q_hP_{h_F}`` is copied as printed. Applying Lemma 3.5 with
      ``Q_{h_F}`` in place of ``L`` needs ``Q_h`` to be the discretized operator of ``Q_{h_F}``
      by ``P_h``; the printed identity has ``h`` and ``h_F`` in the other positions.
    - The second inequality applies ``C_{m-1-k}`` to ``(Q_h - Q_{h_F})Q_{h_F}^kf``, which has zero
      integral and lies in ``\mathcal U_{h_F}``, not in ``\mathcal U_h`` in general; ``C_j`` bounds
      ``Q_h^j`` on ``\mathcal U_h^0``. The same point arises in the proof of Theorem 3.4.

## Corollary 4.6

[GalatoloEtAl2023; Corollary 4.6](@cite).

```math
\big\|Q_{h_F}^m|_{\mathcal U_{h_F}^0}\big\| \le C_m + 2Kh\sum_{k=0}^{m-1}C_{m-1-k}
\big(\|Q_{h_F}\|R_{k,h_F,1} + R_{k+1,h_F,1}\big) . \tag{22}
```

*Proof* (as in the paper). From Theorem 4.5, for all ``f \in \mathcal U_{h_F}^0``,

```math
\|Q_{h_F}^mf\| \le \|Q_h^mf\| + \|(Q_h^m - Q_{h_F}^m)f\|
\le C_m\|f\| + \sum_{k=0}^{m-1}C_{m-1-k}\,2Kh\big(\|Q_{h_F}\|\,\|Q_{h_F}^kf\|_s + \|Q_{h_F}^{k+1}f\|_s\big) .
```

By Corollary 4.2, ``\|Q_{h_F}^kf\|_s \le R_{k,h_F,1}\|f\|``; therefore

```math
\|Q_{h_F}^mf\| \le C_m\|f\| + \sum_{k=0}^{m-1}C_{m-1-k}\,2Kh\big(\|Q_{h_F}\|R_{k,h_F,1} + R_{k+1,h_F,1}\big)\|f\| . \qquad\square
```

!!! note "To check"
    The first step bounds ``\|Q_h^mf\| \le C_m\|f\|`` for ``f \in \mathcal U_{h_F}^0``, which is not
    in ``\mathcal U_h`` in general.

`norms_of_powers_from_coarser_grid` computes the right-hand side of (22) for ``m = 1, \dots``,
`length(coarse_norms)`: `coarse_norms[m]` ``= C_m``, ``C_0 = 1``, ``Kh`` =
`weak_projection_error(coarse_basis)`, ``\|Q_{h_F}\|`` = `normQ`, ``R_{k,h_F,1}`` = `strongs[k]`
from `norms_of_powers_dfly` on the fine basis and ``R_{0,h_F,1}`` = `strong_weak_bound(fine_basis)`.

Back to [Norms of powers and the coarse-fine scheme](../theory_norms_of_powers.md).
