# Proof: the a posteriori bound on the fixed point

The statements of Section 3 of [GalatoloEtAl2023](@cite) and their proofs, as in the paper.

## Lemma 3.5

[GalatoloEtAl2023; Lemma 3.5](@cite). Let ``L : \mathcal U_s \to \mathcal U_s`` be an
``i``-preserving operator, ``L_h`` and ``Q_h`` discretized operators as in Definition 2.14
obtained by a compatible discretization as in Definition 2.7. Then

```math
\|Q_hf - Lf\| \le 2Kh\big(\|L\|\,\|f\|_s + \|Lf\|_s\big) .
```

*Proof.* The inequality follows by combining

```math
\|Q_hf - Lf\| \le \|L_hf - Lf\| + \|1\cdot(i(Lf) - i(L_hf))\| \le 2\|L_hf - Lf\|,
```

where items 1 and 3 of Assumptions 2.1 were used, and

```math
\|L_hf - Lf\| \le \|P_hL(P_h - I)f\| + \|(P_h - I)Lf\| \le \|L\|\,Kh\|f\|_s + Kh\|Lf\|_s . \qquad\square
```

!!! note "To check"
    The paper writes the first relation as an equality,
    ``\|Q_hf - Lf\| = \|L_hf - Lf\| + \|1\cdot(i(Lf) - i(L_hf))\|``; it is written above as the
    triangle inequality. The step ``\|P_hL(P_h - I)f\| \le \|L\|Kh\|f\|_s`` uses item (2) of
    Definition 2.7, ``\|P_hg\| \le \|g\|``, which the paper does not name.

## Corollary 3.6

[GalatoloEtAl2023; Corollary 3.6](@cite). If ``u \in \mathcal U_s`` is a fixed point of ``L``,
then ``\|Q_hu - u\| \le 2Kh(\|L\| + 1)\|u\|_s``.

*Proof.* By the previous lemma
``\|Q_hu - u\| = \|Q_hu - Lu\| \le 2Kh(\|L\|\,\|u\|_s + \|Lu\|_s)``; observing that
``\|Lu\|_s = \|u\|_s`` gives the thesis. ``\square``

## Theorem 3.4

[GalatoloEtAl2023; Theorem 3.4](@cite). Let ``L`` be an operator with a fixed point ``u``,
``i(u) = 1``, let ``Q_h`` be an ``i``-preserving discretized operator, and let
``u_h \in \mathcal U_h`` with ``\|Q_hu_h - u_h\| \le \varepsilon`` and ``i(u_h) = 1``. Let
``\|Q_h^k|_{\mathcal U_h^0}\| \le C_k`` for ``k \in \mathbb N`` (12), and suppose that
``\sum_{k\ge0}C_k < \infty``. Then

```math
\|u - u_h\| \le \Big(\sum_{k=0}^\infty C_k\Big)\big(2Kh(1 + \|L\|)\|u\|_s + \varepsilon\big) . \tag{13}
```

*Proof.* Let ``v = u - u_h \in \mathcal U_h^0``. From Corollary 3.6,

```math
\|Q_hv - v\| \le \|Q_hu - u\| + \|Q_hu_h - u_h\| \le 2Kh(1 + \|L\|)\|u\|_s + \varepsilon .
```

By the triangle inequality,

```math
\|v\| \le \|Q_hv - v\| + \|Q_h^2v - Q_hv\| + \|Q_h^3v - Q_h^2v\| + \dots + \|Q_h^mv - Q_h^{m-1}v\| + \|Q_h^mv\|,
```

and since ``\lim_{m\to\infty}\|Q_h^mv\| \le \lim_{m\to\infty}C_m\|v\| = 0``,

```math
\|v\| \le \sum_{k=0}^\infty\|Q_h^k(Q_hv - v)\| \le \Big(\sum_{k=0}^\infty C_k\Big)\|Q_hv - v\| . \tag{14}
```

Combining the two inequalities gives (13). ``\square``

!!! note "To check"
    The paper writes ``v = u - u_h \in \mathcal U_h^0``; ``u`` is not in ``\mathcal U_h`` in
    general, so ``v`` and ``Q_hv - v`` need not lie in ``\mathcal U_h``, while (12) bounds
    ``Q_h^k`` on ``\mathcal U_h^0`` only. Both ``\|Q_h^mv\| \le C_m\|v\|`` and the second
    inequality of (14) apply (12) to such vectors.

## Lemma 3.7

[GalatoloEtAl2023; Lemma 3.7](@cite). Let ``Q_h`` be an ``i``-preserving discretized operator, and
``C_k`` constants such that ``\|Q_h^k|_{\mathcal U_h^0}\| \le C_k`` for each ``k = 0, 1, 2, \dots``.
Suppose that ``C_m < 1`` for some positive integer ``m``. Then

1. ``\sum_{k=0}^\infty C_k \le \frac{1}{1-C_m}(C_0 + C_1 + \dots + C_{m-1}) < \infty``;
2. there are real constants ``C > 0``, ``\lambda_2 \in (0,1)`` such that
   ``\|Q_h^k|_{\mathcal U_h^0}\| \le C\lambda_2^k`` for each ``k``.

*Proof.* Let ``k \in \mathbb N`` and write ``k = qm + r`` with ``r \in \{0, 1, \dots, m-1\}``,
so that ``k < (q+1)m``. Since ``Q_h`` is ``i``-preserving,
``Q_h(\mathcal U_h^0) \subseteq \mathcal U_h^0``, hence

```math
\|Q_h^k|_{\mathcal U_h^0}\| \le \|(Q_h^m|_{\mathcal U_h^0})^q(Q_h^r|_{\mathcal U_h^0})\| \le C_m^qC_r .
```

The first estimate follows by summing over all possible ``k``:

```math
\sum_{k=0}^\infty C_k \le \big(1 + C_m + C_m^2 + \cdots\big)(C_0 + C_1 + \dots + C_{m-1}) .
```

The second follows from ``C_m^qC_r \le (C_m)^{k/m - 1}\max(C_0, C_1, \dots, C_{m-1})``, so that
one can take

```math
C = \frac{\max(C_0, C_1, \dots, C_{m-1})}{C_m}, \qquad \lambda_2 = (C_m)^{1/m} . \qquad\square
```

!!! note "To check"
    In the first estimate the paper bounds ``\sum_kC_k`` by summing ``C_m^qC_r``; what the
    argument bounds is ``\sum_k\|Q_h^k|_{\mathcal U_h^0}\|``, which is the sum used in (13) and
    (14). `infinite_sum_norms(norms)` returns
    ``(1 + \text{norms}[1] + \dots + \text{norms}[m-1])/(1 - \text{norms}[m])``, i.e. the
    right-hand side with ``C_0 = 1``.

Back to [The error of the fixed point](../theory_fixed_point.md).
