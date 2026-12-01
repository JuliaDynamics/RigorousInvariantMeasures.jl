# The abstract setting

This page states the setting of Section 2 of [GalatoloEtAl2023](@cite) in the paper's
notation; the norms of a basis of the package are those of the setting (see
[Choosing a basis](choosing_basis.md)).

## Spaces

[GalatoloEtAl2023; Assumptions 2.1](@cite): ``(\mathcal U_w, \|\cdot\|)`` is a Banach space of
functions on ``X`` containing the constant ``1``, ``\mathcal U_s \subseteq \mathcal U_w`` carries a
seminorm ``\|\cdot\|_s`` such that ``(\mathcal U_s, \|\cdot\|_s + \|\cdot\|)`` is a Banach space
compactly embedded in ``\mathcal U_w``, and there are ``S_1, S_2 > 0`` and ``i \in \mathcal U_s^*``
with

```math
\|1\| = 1,\quad \|1\|_s = 0,\quad |i(f)| \le \|f\|,\quad \|\cdot\|_{L^1} \le \|\cdot\|,\quad
\|\cdot\| \le S_1\|\cdot\|_s + S_2\|\cdot\|_{L^1},\quad i(1) = 1 .
```

The constants ``S_1, S_2`` are returned by `weak_by_strong_and_aux_bound`.

## The operator

[GalatoloEtAl2023; Assumptions 2.4](@cite): ``L`` acts on ``\mathcal U_s``, ``i(Lf) = i(f)``,
``\|L\| < \infty``, and there are ``A, B, W`` with ``A < 1`` such that for each ``n \ge 0``

```math
\|Lf\|_{L^1} \le \|f\|_{L^1}, \qquad
\|Lf\|_s \le A\|f\|_s + B\|f\|_{L^1}, \qquad
\|L^n f\| \le W\|f\| . \tag{1--3}
```

The second inequality is the one-step Lasota-Yorke inequality; `dfly(strong_norm(B), aux_norm(B), D)`
and `basis_dfly(B, D)` return ``(A, B)``, and `bound_weak_norm_abstract(B, D)` returns a bound for
``\|L\|``.

[GalatoloEtAl2023; Corollary 2.6](@cite): if ``L`` satisfies a one-step Lasota-Yorke inequality and
``u`` is a fixed point of ``L``,

```math
\|u\|_s \le \frac{B}{1-A}\,\|u\|_{L^1} . \tag{6}
```

Implemented by `invariant_measure_strong_norm_bound(B, D)`. [Proof](proofs/gmnp_cor2_6.md).

## Compatible discretizations

[GalatoloEtAl2023; Definition 2.7](@cite): a rank ``n`` linear operator ``P_h`` on
``\mathcal U_s``, ``h = 1/n``, is a compatible discretization if there are ``K, E`` such that

```math
\begin{aligned}
&(1)\ P_h = P_h^2, &&(2)\ \|P_h f\| \le \|f\|, &&(3)\ \|P_h f\|_s \le \|f\|_s,\\
&(4)\ \|P_h f - f\| \le Kh\|f\|_s, &&(5)\ \|P_h f\|_{L^1} \le \|f\|_{L^1} + Eh\|f\|_s, &&
(6)\ \|P_h f + i(f - P_h f)\|_{L^1} \le \|f\|_{L^1} + Eh\|f\|_s .
\end{aligned}
```

The constant ``Kh`` is `weak_projection_error(B)` and ``Eh`` is
`aux_normalized_projection_error(B)`. [GalatoloEtAl2023; Assumptions 2.11](@cite) asks in
addition for ``M, \alpha`` with ``\|f\|_s \le h^{-\alpha}M\|f\|`` on
``\mathcal U_h := P_h(\mathcal U_s)`` (7); the constant ``h^{-\alpha}M`` is
`strong_weak_bound(B)`.

[GalatoloEtAl2023; Definition 2.14](@cite): the discretized operator and the ``i``-preserving
discretized operator are

```math
L_h := P_h L P_h, \qquad Q_h f := L_h f + 1\cdot\big(i(f) - i(L_h f)\big) . \tag{8}
```

`DiscretizedOperator(B, D)` returns ``Q_h``: an `IntegralPreservingDiscretizedOperator` when the
basis preserves ``i`` (`is_integral_preserving(B)`), in which case ``Q_h = L_h``, and otherwise a
`NonIntegralPreservingDiscretizedOperator` holding ``L_h`` and the rank-one correction.

[GalatoloEtAl2023; Corollary 2.18](@cite): if ``P_h`` is a compatible discretization and ``L``
satisfies (2) with ``A, B``, then for ``f \in \mathcal U_s`` and ``f_h \in \mathcal U_h``

```math
\|Q_h f\|_s \le \|L_h f\|_s \le (A + EhB)\|f\|_s + B\|f\|_{L^1}, \qquad
\|Q_h f_h\|_s \le \|L_h f_h\|_s \le A\|f_h\|_s + B\|f_h\|_{L^1} . \tag{10--11}
```

[Proof](proofs/gmnp_cor2_18.md).
