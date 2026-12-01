# Proof: the constants of the Ulam and the hat projections

## Lemma 6.3

[GalatoloEtAl2023; Lemma 6.3](@cite). Let ``P_h^U`` be the Ulam discretization on ``n`` elements.
Then:

1. ``\|P_hf - f\| \le \frac h2\|f\|_s``, therefore ``K = 1/2``;
2. ``\|P_hf\|_{L^1} = \|f\|_{L^1}`` and ``\int_X(f - P_hf)\,dx = 0``, therefore ``E = 0``;
3. if ``f_h \in \mathcal U_h``, then ``\|f_h\|_s \le 2\frac{\|f_h\|}{h}``, therefore ``M = 2``;
4. ``\|f\| = \|f\|_{L^1}``, therefore ``S_1 = 0``, ``S_2 = 1``.

*Proof* (as in the paper). For (1) the paper refers to [GalatoloNisoli2014](@cite). Since ``P_h``
is a positive operator, ``\|P_hf\|_{L^1} \le \|P_h1\|_{L^1} = \|1\|_{L^1} = 1``; moreover

```math
\int_0^1 f - P_hf\,dx = \sum_{i=0}^n\int_{I_i}\Big(f(x) - \frac1h\int_{I_i}f(y)\,dy\cdot\chi_{I_i}(x)\Big)dx = 0,
```

therefore ``E = 0``, item (2). If ``f_h \in \mathcal U_h``, then ``f_h = \sum_{i=0}^nf_i\chi_{I_i}`` and

```math
\operatorname{Var}f_h = \sum_{i=0}^{n-1}|f_{i+1} - f_i| \le 2\sum_{i=0}^m|f_i| \le 2h\|f\|_{L^1},
```

therefore ``M = 2``, item (3). Item (4) follows from ``\|f\| = \|f\|_{L^1}``. ``\square``

!!! note "To check"
    - The printed proof of item (2) bounds ``\|P_hf\|_{L^1}`` by ``\|P_h1\|_{L^1} = 1``, which is
      not the statement ``\|P_hf\|_{L^1} = \|f\|_{L^1}``.
    - The last inequality for ``\operatorname{Var}f_h`` reads ``2h\|f\|_{L^1}``; with
      ``\|f_h\|_{L^1} = \frac1n\sum|f_i|`` (25), ``2\sum|f_i| = 2\|f_h\|_{L^1}/h``, which is the
      statement of item (3). The upper index ``m`` of the middle sum is as printed.

## Lemma 7.5

[GalatoloEtAl2023; Lemma 7.5](@cite). Let ``P_h^L`` be the piecewise linear discretization on
``n`` elements. Then:

1. ``\|P_hf - f\| \le \frac h2\|f\|_s``, therefore ``K = 1/2``;
2. ``\|P_hf - 1\cdot\int_X(f - P_hf)\,dx\|_{L^1} \le \|f\|_{L^1} + \mathrm{Lip}(f)h/2``, therefore ``E = 1/2``;
3. if ``f_h \in \mathcal U_h``, then ``\|f_h\|_s \le 2\frac{\|f\|}{h}``, therefore ``M = 2``;
4. ``\|f\| \le \|f\|_{L^1} + \|f\|_s``, therefore ``S_1 = 1``, ``S_2 = 1``;
5. ``\|L\| \le D + 1``.

*Proof* (as in the paper). For item (1), consider ``f|_{[a_i, a_{i+1}]}`` with
``f(a_i) = f(a_{i+1}) = 0``; then ``\|f|_{[a_i,a_{i+1}]}\|_\infty \le \mathrm{Lip}(f)(x - a_i)`` and
``\le \mathrm{Lip}(f)(a_{i+1} - x)``, so the graph of ``|f|`` lies under the two linear functions
``\mathrm{Lip}(f)(a_{i+1} - x)`` and ``\mathrm{Lip}(f)(x - a_i)``, which intersect at
``(a_{i+1} - a_i)/2``; therefore ``\|f|_{[a_i,a_{i+1}]}\|_{L^\infty} \le \mathrm{Lip}(f)h/2``, and since
this holds for all ``i``, ``\|f - P_h^Lf\|_{L^\infty} \le \mathrm{Lip}(f)h/2``. This implies

```math
\Big|\int_0^1 f - P_h^Lf\,dx\Big| \le \int_0^1|f - P_h^Lf|\,dx \le \mathrm{Lip}(f)\frac h2,
```

from which

```math
\Big\|P_hf - 1\cdot\int_X(f - P_hf)\,dx\Big\|_{L^1} \le \|P_hf\|_{L^1} + \Big\|1\cdot\int_X(f - P_hf)\,dx\Big\|_{L^1}
\le \|f\|_{L^1} + \mathrm{Lip}(f)\frac h2,
```

and

```math
\|P_h^Lf\|_{L^1} = \int_0^1\big||P_h^Lf(x)| - |f(x)| + |f(x)|\big|\,dx
\le \|f\|_{L^1} + \int_0^1|P_h^Lf(x) - f(x)|\,dx \le \|f\|_{L^1} + \mathrm{Lip}(f)\frac h2,
```

therefore ``E = 1/2``. For item (3), if ``f_h = \sum_{i=0}^na_i\phi_i``, then

```math
\mathrm{Lip}(f) = \max_i\frac{|a_{i+1} - a_i|}{h} \le 2\frac{\max_i|a_i|}{h} = 2\frac{\|f\|}{h} .
```

Item (4) follows from ``|f(\tilde x)| \le |f(x)| + \mathrm{Lip}(f)|x - \tilde x|`` for
``x \ne \tilde x``: with ``\tilde x`` a point where ``|f|`` attains its maximum, integrating gives
``\|f\|_\infty \le \|f\|_{L^1} + \mathrm{Lip}(f)``. Item (5) follows from
``\|L\|_{L^\infty} = \|L1\|_{L^\infty}``, since ``L`` is a positive operator, and
``\|L1\|_{L^\infty} \le D + 1`` as in the proof of Theorem 7.2. ``\square``

!!! note "To check"
    - Item (2) is stated with ``P_hf - 1\cdot\int(f - P_hf)``, while item (6) of Definition 2.7 has
      ``P_hf + i(f - P_hf)``; the bound proved holds for either sign.
    - The second display in the proof of item (2) bounds ``\|P_h^Lf\|_{L^1}``, i.e. item (5) of
      Definition 2.7.

Back to [The Ulam and the hat discretizations](../theory_ulam_hat.md).
