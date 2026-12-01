# Proof: the strong norm of the fixed point

[GalatoloEtAl2023; Corollary 2.6](@cite). If ``L`` satisfies a one-step Lasota-Yorke inequality
and ``u`` is a fixed point of ``L``,

```math
\|u\|_s \le \frac{B}{1-A}\,\|u\|_{L^1} . \tag{6}
```

The paper states this as a consequence of (2), ``\|Lf\|_s \le A\|f\|_s + B\|f\|_{L^1}``, and gives
no proof. The line below is ours: with ``f = u`` and ``Lu = u``, (2) reads
``\|u\|_s \le A\|u\|_s + B\|u\|_{L^1}``, and ``A < 1`` gives (6).

Used by `invariant_measure_strong_norm_bound(B, D)`, which returns ``B/(1-A)``, the bound for the
invariant probability density, for which ``\|u\|_{L^1} = 1``.

Back to [The abstract setting](../theory_setting.md).
