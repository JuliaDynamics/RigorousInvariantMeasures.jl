# Proof: the Lasota-Yorke inequality of the discretized operator

[GalatoloEtAl2023; Remark 2.17](@cite). From item (2) of Assumptions 2.1, ``\|1\|_s = 0``,
follows

```math
\|Q_hf\|_s \le \|L_hf\|_s . \tag{9}
```

[GalatoloEtAl2023; Corollary 2.18](@cite). Let ``P_h`` be a compatible discretization, and suppose
that ``L`` satisfies a one-step Lasota-Yorke inequality (2) with coefficients ``A`` and ``B``.
Then, if ``h`` is small enough, a one-step Lasota-Yorke inequality holds for ``L_h`` and ``Q_h``:
for all ``f \in \mathcal U_s``

```math
\|Q_hf\|_s \le \|L_hf\|_s \le (A + EhB)\|f\|_s + B\|f\|_{L^1} . \tag{10}
```

Moreover, for all ``f_h \in \mathcal U_h``, since ``P_hf_h = f_h``,

```math
\|Q_hf_h\|_s \le \|L_hf_h\|_s \le A\|f_h\|_s + B\|f_h\|_{L^1} . \tag{11}
```

*Proof* (as in the paper). For ``f \in \mathcal U_s`` and the properties of a compatible
discretization,

```math
\|L_hf\|_s = \|P_hLP_hf\|_s \le \|LP_hf\|_s \le A\|P_hf\|_s + B\|P_hf\|_{L^1}
\le A\|f\|_s + B\big(Eh\|f\|_s + \|f\|_{L^1}\big);
```

if ``f_h \in \mathcal U_h``, then ``P_hf_h = f_h``, and

```math
\|L_hf_h\|_s = \|P_hLP_hf_h\|_s = \|P_hLf_h\|_s \le A\|f_h\|_s + B\|f_h\|_{L^1} . \qquad\square
```

Back to [The abstract setting](../theory_setting.md).
