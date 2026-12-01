# Proof: the iterated Lasota-Yorke inequality

[GalatoloEtAl2023; Theorem 4.1](@cite). Let ``L`` be an operator that satisfies Assumptions 2.4
and ``P_h`` a compatible discretization. Then for each ``k \in \mathbb N``, componentwise,

```math
\begin{bmatrix}\|Q_h^kf\|_s \\ \|Q_h^kf\|_{L^1}\end{bmatrix}
\le \left(\begin{bmatrix}1 & 0\\ Eh & 1\end{bmatrix}\begin{bmatrix}A & B\\ 0 & 1\end{bmatrix}\right)^k
\begin{bmatrix}\|f\|_s \\ \|f\|_{L^1}\end{bmatrix}, \qquad f \in \mathcal U_h .
```

*Proof* (as in the paper). Note that ``P_hf = f`` since ``f \in \mathcal U_h``. We have

```math
\|Q_hf\|_{L^1} \le \|Lf\|_{L^1} + Eh\|Lf\|_s \le \|f\|_{L^1} + Eh\|Lf\|_s .
```

Hence

```math
\begin{bmatrix}\|Q_hf\|_s \\ \|Q_hf\|_{L^1}\end{bmatrix}
\le \begin{bmatrix}1 & 0\\ Eh & 1\end{bmatrix}\begin{bmatrix}\|Lf\|_s \\ \|f\|_{L^1}\end{bmatrix}
\le \begin{bmatrix}1 & 0\\ Eh & 1\end{bmatrix}\begin{bmatrix}A & B\\ 0 & 1\end{bmatrix}
\begin{bmatrix}\|f\|_s \\ \|f\|_{L^1}\end{bmatrix} .
```

The rest follows by induction. ``\square``

!!! note "To check"
    The paper does not name the facts used in the first line and in the first row: the first
    line is item (6) of Definition 2.7 applied to ``Lf``, with ``i(Lf) = i(f)`` and (1); the first
    row is ``\|Q_hf\|_s \le \|L_hf\|_s \le \|Lf\|_s``, from (9) and item (3) of Definition 2.7.
    The induction uses that the matrices have nonnegative entries and that
    ``Q_hf \in \mathcal U_h``.

## Corollaries 4.2 and 4.3

[GalatoloEtAl2023; Corollary 4.2](@cite) and [GalatoloEtAl2023; Corollary 4.3](@cite) (stated on
[Norms of powers and the coarse-fine scheme](../theory_norms_of_powers.md)) have no separate proof
in the paper: (20) is Theorem 4.1 with ``\|f\|_s \le h^{-\alpha}M\|f\|`` from (7) and
``\|f\|_{L^1} \le \|f\|`` from Assumptions 2.1, and (21) is (20) with
``\|g\| \le S_1\|g\|_s + S_2\|g\|_{L^1}`` for ``g = Q_h^kf``.

`norms_of_powers_dfly` evaluates the product with upward rounding, applying ``[A\ B; 0\ 1]`` and
then ``[1\ 0; Eh\ 1]`` at each step, starting from the vector
``(\text{strong\_weak\_bound}(B), \text{aux\_weak\_bound}(B))``.

Back to [Norms of powers and the coarse-fine scheme](../theory_norms_of_powers.md).
