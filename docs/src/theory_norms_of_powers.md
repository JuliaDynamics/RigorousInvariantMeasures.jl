# Norms of powers and the coarse-fine scheme

Section 4 and Sections 8.3 to 8.5 of [GalatoloEtAl2023](@cite), in the paper's notation: ``C_k``
bounds ``\|Q_h^k|_{\mathcal U_h^0}\|`` on a grid of size ``h``, and ``Q_{h_F}`` is the
discretized operator on a finer grid ``h_F < h``.

## The iterated Lasota-Yorke inequality

[GalatoloEtAl2023; Theorem 4.1](@cite): if ``L`` satisfies Assumptions 2.4 and ``P_h`` is a
compatible discretization, then for each ``k \in \mathbb N`` and ``f \in \mathcal U_h``,
componentwise,

```math
\begin{bmatrix}\|Q_h^k f\|_s \\ \|Q_h^k f\|_{L^1}\end{bmatrix}
\le \left(\begin{bmatrix}1 & 0\\ Eh & 1\end{bmatrix}
\begin{bmatrix}A & B\\ 0 & 1\end{bmatrix}\right)^k
\begin{bmatrix}\|f\|_s \\ \|f\|_{L^1}\end{bmatrix} .
```

[GalatoloEtAl2023; Corollary 4.2](@cite): with ``M`` as in (7),
``\|Q_h^k f\|_s \le R_{k,h,1}\|f\|`` and ``\|Q_h^k f\|_{L^1} \le R_{k,h,2}\|f\|`` for
``f \in \mathcal U_h``, where

```math
\begin{bmatrix}R_{k,h,1}\\ R_{k,h,2}\end{bmatrix} :=
\left(\begin{bmatrix}1 & 0\\ Eh & 1\end{bmatrix}
\begin{bmatrix}A & B\\ 0 & 1\end{bmatrix}\right)^k
\begin{bmatrix}h^{-\alpha}M\\ 1\end{bmatrix} . \tag{20}
```

[GalatoloEtAl2023; Corollary 4.3](@cite): if ``\|f\| \le S_1\|f\|_s + S_2\|f\|_{L^1}``, then
``\|Q_h^k\| \le S_1R_{k,h,1} + S_2R_{k,h,2}`` (21).

`norms_of_powers_dfly(B, D, m)` returns ``R_{k,h,1}`` and ``S_1R_{k,h,1} + S_2R_{k,h,2}`` for
``k = 1, \dots, m``, with ``h^{-\alpha}M`` = `strong_weak_bound(B)` and with ``1`` in the second
entry of the vector replaced by `aux_weak_bound(B)`, a bound for ``\|f\|_{L^1}/\|f\|``.
[Proof](proofs/gmnp_thm4_1.md).

## The coarse-fine estimate

[GalatoloEtAl2023; Theorem 4.5](@cite): let ``Q_h, Q_{h_F}`` be ``i``-preserving discretizations of
the same operator ``L``, obtained with projections such that
``P_hP_{h_F} = P_{h_F}P_h = P_h``. Then for each ``f \in \mathcal U_{h_F}^0``

```math
\|(Q_h^m - Q_{h_F}^m)f\| \le 2Kh\sum_{k=0}^{m-1} C_{m-1-k}
\big(\|Q_{h_F}\|\,\|Q_{h_F}^k f\|_s + \|Q_{h_F}^{k+1}f\|_s\big) .
```

[GalatoloEtAl2023; Corollary 4.6](@cite):

```math
\big\|Q_{h_F}^m|_{\mathcal U_{h_F}^0}\big\| \le C_m + 2Kh\sum_{k=0}^{m-1}C_{m-1-k}
\big(\|Q_{h_F}\|\,R_{k,h_F,1} + R_{k+1,h_F,1}\big) . \tag{22}
```

Implemented by `norms_of_powers_from_coarser_grid`, which `finepowernormbounds` calls; for `Ulam`
it also calls `norms_of_powers_from_coarser_grid_recursive`, which applies Theorem 4.5 with the
bounds on ``\|Q_{h_F}^k f\|_s`` taken as the minimum of ``R_{k,h_F,1}`` and the iterated
Lasota-Yorke inequality fed with the fine bounds already computed. ``Kh`` is
`weak_projection_error` of the coarse basis, ``R_{k,h_F,1}`` comes from `norms_of_powers_dfly` on
the fine basis, ``R_{0,h_F,1} = h_F^{-\alpha}M``, and ``C_0 = 1``.
[Proof](proofs/gmnp_thm4_5.md).

## Computing the norms of powers

[GalatoloEtAl2023; Lemma 8.5](@cite): with
``U = \begin{bmatrix} e^* \\ -I\end{bmatrix} \in \mathbb R^{n\times(n-1)}`` and
``\mathcal U_h^0 = \ker([1, \dots, 1]^*) = \operatorname{Im}U``, for each ``M \in \mathbb R^{n\times n}``
and each ``\ell^p`` norm, ``\|M|_{\mathcal U_h^0}\| \le \|MU\|``. The columns ``e_1 - e_{j+1}`` of
``U`` are the vectors of `AverageZero(B)` for `Ulam` and `Hat`.

[GalatoloEtAl2023; Lemma 8.10](@cite): for ``\tilde w = \mathrm{fl}(Mv)`` computed in floating
point with unit roundoff ``\mathsf u``, in ``\ell^1`` and ``\ell^\infty``,
``\|\tilde w - w\| \le \gamma_z\|M\|\,\|v\|`` with ``\gamma_z = z\mathsf u/(1 - z\mathsf u)`` and
``z`` the largest number of nonzero entries in a row of ``M``. `gamma(T, z)` evaluates
``\gamma_z`` ([Higham1996](@cite)).

[GalatoloEtAl2023; Lemma 8.11](@cite): for ``\|L_h - M\| \le \delta``, ``\tilde v_0 = v_0`` and
``\tilde v_{k+1} = \mathrm{fl}(M\tilde v_k)``, the sequence

```math
\epsilon_0 = 0, \qquad
\epsilon_{k+1} = \gamma_z\|M\|\,\|\tilde v_k\| + \delta\|\tilde v_k\| + \|L_h\|\,\epsilon_k \tag{32}
```

satisfies ``\|\tilde v_k - L_h^k v_0\|_{\ell^1} \le \epsilon_k``.

[GalatoloEtAl2023; Lemma 8.12](@cite): for the non ``i``-preserving case, with
``N = I - ei^*``, ``\tilde w_{k+1} = \mathrm{fl}(M\tilde v_k)``,
``\tilde v_{k+1} = \mathrm{fl}(N\tilde w_{k+1})`` and

```math
\epsilon_{k+1} = \gamma_{n+2}\big\|[I\ \ {-ei^*}]\big\|\big(\|w_{k+1}\| + \|ei^*\|\,\|\tilde w_k\|\big)
+ \|N\|(\gamma_z\|M\| + \delta)\|\tilde v_k\| + \|Q_h\|\,\epsilon_k, \tag{34}
```

``\|\tilde v_k - Q_h^k v_0\|_{\ell^\infty} \le \epsilon_k`` for ``v_0 \in \mathcal U_h^0``.

`norms_of_powers(B, N, m, Q, f)` runs Algorithm 2 of the paper: for each column of ``U`` it
iterates ``M = \operatorname{mid}(Q)`` in floating point, carries ``\epsilon_k`` by (32) or (34),
and accumulates the column norms plus ``\epsilon_k`` (`NormCacher`).
[Proof](proofs/gmnp_sec8.md).

## Aggregating the bounds

[GalatoloEtAl2023; Section 8.5](@cite) takes for each ``k`` the minimum of: ``\|Q_h\|^k``
(`norms_of_powers_trivial`); the bound (21) (`norms_of_powers_dfly`); the submultiplicative
bound ``\min_{0<i<k}C_iC_{k-i}`` (`refine_norms_of_powers`); and the computed bounds of
Algorithm 2 (`norms_of_powers`) or of (22) (`norms_of_powers_from_coarser_grid`).
`powernormbounds(B, D)` takes the minimum of the first and the fourth and then applies
`refine_norms_of_powers`; the bound (21) is computed in a comment only.
