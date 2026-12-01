# The Ulam and the hat discretizations

Sections 5 to 7 and 9 of [GalatoloEtAl2023](@cite): the constants of the abstract setting for the
transfer operator ``L`` of a map ``T`` of ``[0,1]`` and the two projections of the paper. The
Lasota-Yorke inequalities of the other norms of the package, and the proofs of all of them, are
on the branch `spectral-gap-routes` and will be added when that branch merges (see
[A Bestiary of Banach Spaces](lasota_yorke.md)).

## Lasota-Yorke inequalities

[GalatoloEtAl2023; Lemma 5.1](@cite): let ``\{P_k\}_{k=1}^b`` be a finite partition of ``[0,1]``
such that ``T_k = T|_{P_k}`` is ``C^2``, ``|T'(x)| > 2`` for all ``x``, and
``|T''(x)/T'(x)^2| \le D``. Then (2) holds with

```math
A = \sup_x\Big|\frac{2}{T'(x)}\Big|, \qquad B = \sup_k\frac{2}{|P_k|} + D . \tag{23}
```

Keeping the first and the third hypothesis, if ``|T'(x)| > 1`` and ``T(P_k) = [0,1]`` for all
``k``, then (2) holds with

```math
A = \sup_x\Big|\frac{1}{T'(x)}\Big|, \qquad B = D . \tag{24}
```

The strong norm is the variation; implemented by `dfly(VarInterval, L1, D)`, whose docstring
records where its constants differ from (23) for non-full branches. The paper gives no proof and
refers to [GalatoloNisoli2014; Theorem 5.2](@cite).

[GalatoloEtAl2023; Theorem 7.2](@cite): let ``T \in C^2(S^1)`` with ``|T'(x)| > 1`` and
``|T''/(T')^2| < D``. Then (2) holds for the Lipschitz seminorm with

```math
A = \sup_x\frac{2D + 1}{|T'(x)|}, \qquad B = D(D + 1) .
```

Implemented by `dfly(Lipschitz, L1, D)`.

[GalatoloEtAl2023; Lemma 9.1](@cite): with the partition and the first two hypotheses of Lemma
5.1, let ``I_l = \{x : |T''/(T')^2| \ge l\}`` and suppose there is ``l`` with

```math
A = \frac12\int_{I_l}\Big|\frac{T''}{(T')^2}\Big|\,dm + \frac{2}{\inf|T'|} < 1;
```

then ``\operatorname{Var}Lf \le A\operatorname{Var}(f) + (\max_k 2/|P_k| + l)\|f\|_{L^1}``.
Implemented by `dfly_inf_der`. The paper states it without proof.

## The Ulam projection

``P_h^U f`` is the average of ``f`` on each interval ``I_j = [(j-1)h, jh)``; the strong seminorm
is the variation, the weak norm is ``L^1`` and ``i(f) = \int f\,dm``
([GalatoloEtAl2023; Section 6](@cite)). The basis is `Ulam(n)`.

[GalatoloEtAl2023; Lemma 6.3](@cite):

```math
\|P_hf - f\| \le \tfrac h2\|f\|_s,\ K = \tfrac12; \qquad
\|P_hf\|_{L^1} = \|f\|_{L^1},\ \textstyle\int(f - P_hf)\,dx = 0,\ E = 0;
```

```math
\|f_h\|_s \le 2\frac{\|f_h\|}{h}\ \text{for}\ f_h \in \mathcal U_h,\ M = 2; \qquad
\|f\| = \|f\|_{L^1},\ S_1 = 0,\ S_2 = 1 .
```

[Proof](proofs/gmnp_ulam_hat.md).

## The piecewise linear projection

``P_h^L f`` interpolates ``f`` at the nodes ``a_i = i/n``; the strong norm is the Lipschitz
seminorm, the weak norm is ``L^\infty`` and ``i(f) = \int f\,dm``
([GalatoloEtAl2023; Section 7](@cite)). The bases are `Hat(n)` and `HatNP(n)`.

[GalatoloEtAl2023; Lemma 7.5](@cite):

```math
\|P_hf - f\| \le \tfrac h2\|f\|_s,\ K = \tfrac12; \qquad
\Big\|P_hf - 1\cdot\textstyle\int_X(f - P_hf)\,dx\Big\|_{L^1} \le \|f\|_{L^1} + \mathrm{Lip}(f)\tfrac h2,\
E = \tfrac12;
```

```math
\|f_h\|_s \le 2\frac{\|f_h\|}{h},\ M = 2; \qquad
\|f\| \le \|f\|_{L^1} + \|f\|_s,\ S_1 = S_2 = 1; \qquad \|L\| \le D + 1 .
```

[Proof](proofs/gmnp_ulam_hat.md).
