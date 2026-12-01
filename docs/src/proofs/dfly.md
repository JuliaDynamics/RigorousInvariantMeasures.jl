# Lasota-Yorke inequalities: the proofs

```@raw html
<meta name="robots" content="noindex, nofollow, noai, noimageai">
<meta name="googlebot" content="noindex, nofollow">
<meta name="CCBot" content="nofollow">
```

!!! warning "Unpublished notes"
    The proofs on this page are notes by Isaia Nisoli. Those of published inequalities follow
    the sources cited at each one; those marked **Experimental** are not published anywhere,
    were checked by the author on 2026-11-30 and are not refereed. Please acknowledge these
    notes if you use them. The tags above ask search engines and automated readers not to
    index or reuse this page; they are requests, which a reader is free to ignore.

Throughout, ``T`` is a map of ``[0,1]`` with branches ``T_i`` on ``I_i = (a_{i-1}, a_i)``,
``g_i = T_i^{-1}``, ``Lf = \sum_i(f\circ g_i)|g_i'|\,\mathbb 1_{T(I_i)}``, ``u = 1/T'``,
``λ = \max_i\sup|u|`` and ``\mathrm{dist} = \max_i\sup|T_i''/(T_i')^2|``. Two facts are used
repeatedly: the **product inequality** ``\mathrm{Var}_J(\phi\psi) \le
\sup_J|\psi|\,\mathrm{Var}_J(\phi) + \int_J|\phi||\psi'|``, and the **change of variables**
``y = T(x)`` on a branch, under which ``\int_{T(I_i)}|h\circ g_i|\,|g_i'|\,dy = \int_{I_i}|h|\,dx``
and ``|g_i''/g_i'| = |T_i''/(T_i')^2|\circ g_i``.

## Proof: variation on the interval, full branches

*Statement* (`dfly(VarInterval, L1, D)`, full branches). ``\mathrm{Var}(Lf) \le
λ\,\mathrm{Var}(f) + \mathrm{dist}\,\|f\|_{L^1}``.

*Proof.* Each term ``\psi_i = (f\circ g_i)|g_i'|`` lives on all of ``(0,1)``. The product
inequality with ``\phi = f\circ g_i``, ``\psi = |g_i'|`` and the change of variables give
``\mathrm{Var}(\psi_i) \le λ\,\mathrm{Var}_{I_i}(f) + \int_{I_i}|f|\,|T_i''/(T_i')^2|``; summing
over ``i`` gives the statement. ``\square``

Source: [LasotaYorke1973](@cite); with these constants [GalatoloEtAl2023; (24)](@cite).

## Proof: variation on the interval, one non-full branch

*Statement.* ``\mathrm{Var}(Lf) \le 2λ\,\mathrm{Var}(f) + (\mathrm{dist} + 2λ/|I_1|)\|f\|_{L^1}``.

*Proof.* As above on ``T(I_1)``; extending ``\psi_1`` by ``0`` adds at most the two end values,
``λ(|f(a_0^+)| + |f(a_1^-)|)``. Splitting ``I_1`` at a point ``c`` where ``|f|`` is close to
``\inf|f|``, ``|f(a_0^+)| + |f(a_1^-)| \le 2\inf|f| + \mathrm{Var}(f) \le 2\|f\|_{L^1}/|I_1| +
\mathrm{Var}(f)``. ``\square``

Source: [LasotaYorke1973](@cite), [GalatoloEtAl2023; Lemma 5.1, (23)](@cite), whose constant
``2/\min|I_i|`` this improves by the factor ``λ``.

## Proof: variation on the interval, Eslami-Góra

*Statement* (two or more branches, not all full) [EslamiGora2013; Proposition 3.1](@cite).
Let the branches be monotone, ``C^1`` up to the endpoints, ``|T_i'| \ge s_i > 1``, ``T_i'``
Lipschitz of constant ``M_i``; ``s = \min_is_i``, ``M = \max_iM_i``; ``δ_i^\pm = 1`` if
``T(a_i^\pm) \notin \{0, 1\}`` and ``0`` otherwise; ``η_i`` as in [A Bestiary of Banach Spaces](../lasota_yorke.md). Then
```math
\mathrm{Var}(Lf) \le \max_i\Bigl(\frac1{s_i} + η_i\Bigr)\mathrm{Var}(f)
+ \Bigl(\frac{M}{s^2} + \frac{2\max_iη_i}{\min_i|I_i|}\Bigr)\|f\|_{L^1}.
```

*Proof* (the proof of the source). Take a partition ``0 = x_0 < \dots < x_N = 1`` containing
the images of all branch endpoints, with mesh going to ``0``. Write ``g(y) = 1/|T'(y)|``,
``g_i = g\circ T_i^{-1}`` and ``f_i = f\circ T_i^{-1}`` on ``T(I_i)``. The variation sum of
``Lf`` splits into three parts.

1. ``\sum_j|f_i(x_j)|\,|g_i(x_j) - g_i(x_{j-1})|``: since ``T_i'`` is Lipschitz,
   ``|g_i(x_j) - g_i(x_{j-1})| \le (M/s^2)|T_i^{-1}(x_j) - T_i^{-1}(x_{j-1})|``, and the sum is a
   Riemann sum of ``(M/s^2)\int_{I_i}|f|``.
2. ``\sum_j|g_i(x_{j-1})|\,|f_i(x_j) - f_i(x_{j-1})| \le \frac1{s_i}\mathrm{Var}_{I_i}(f)``.
3. The end values at the hanging endpoints, ``\frac{δ_{i-1}^+}{s_i}|f(a_{i-1})| +
   \frac{δ_i^-}{s_i}|f(a_i)|``. These are regrouped by interval rather than by branch: the two
   values ``|f(a_{i-1})|`` and ``|f(a_i)|`` at the ends of ``I_i`` carry the coefficients
   ``δ_{i-1}^-/s_{i-1}`` and ``δ_i^+/s_{i+1}`` of the neighbouring branches (with the obvious
   changes for ``i = 1, q``), and
   ``\max\{\cdot\}(|f(a_{i-1})| + |f(a_i)|) \le η_i\bigl(\mathrm{Var}_{I_i}(f) +
   \frac{2}{|I_i|}\int_{I_i}|f|\bigr)``.

Summing over ``i`` and letting the mesh go to ``0`` gives the statement. ``\square``

The classical grouping by branch gives ``2/s`` and needs ``s > 2``
[EslamiGora2013; Corollary 3.1](@cite); grouping by interval pays only for the hanging endpoints,
and ``1/s_i + 1/s_{i+1} < 1`` around each of them is enough for a contraction
[EslamiGora2013; Theorem 3.2](@cite). In the code ``M_i = \sup|T_i''|``, a Lipschitz constant
of ``T_i'`` by the mean value theorem.

## Proof: variation on the interval, infinite derivative

*Statement* (`dfly_inf_der`) [GalatoloEtAl2023; Lemma 9.1](@cite), [GalatoloNisoli2016; Appendix A.2](@cite).
For ``|T'| > 2`` and a set ``S`` outside which ``|T''/(T')^2| \le l``,
``\mathrm{Var}(Lf) \le \bigl(\frac12\int_S|T''/(T')^2| + 2/\inf|T'|\bigr)\mathrm{Var}(f) +
(\max_k2/|P_k| + l)\|f\|_{L^1}``. The proof is that of the non-full case with the distortion
integral split over ``S`` and its complement; see the sources, and the docstring of
`dfly_inf_der` for the two hypotheses on ``1/T'`` near the singular endpoints that the code
does not check.

## Proof: variation on the interval, Rychlik

*Statement* (`dfly_rychlik(VarInterval, L1, D)`). Let ``g = 1/|T'|`` on the interiors of the
branches and ``g = 0`` at the branch points, and let ``Q`` be a finite partition of ``[0,1]`` into
intervals, finer than the branches except that a ``K\in Q`` may contain one branch point ``p`` in
its interior. Write ``V'_K g`` for the variation of ``g`` on ``K`` on each side of ``p`` plus
``g(p^\pm)`` for each side of ``p`` whose image ``T(p^\pm)`` is not ``0`` or ``1`` (a *hanging*
end), and the same at ``0`` and ``1``. Then
```math
\mathrm{Var}(Lf) \le \Bigl(\|g\|_\infty + \max_{K\in Q}V'_K g\Bigr)\mathrm{Var}(f)
+ \max_{K\in Q}\frac{V'_K g}{|K|}\,\|f\|_{L^1}.
```
With every branch end counted as hanging this is [BoyarskyGora1997; Lemmas 5.4.2 and 5.4.3](@cite),
after Rychlik; counting only the hanging ends is our refinement, proved below. Only ``g`` and its
variation enter: a branch may have an infinite derivative at an end.

*Proof.* ``Lf = \sum_i\psi_i`` with ``\psi_i = (fg)\circ g_i`` on ``T(I_i)``, extended by ``0``.
Variation is taken in the essential sense, so that values at ``0`` and ``1`` do not count. Since
``g_i`` is monotone, ``\mathrm{Var}_{T(I_i)}\psi_i = \mathrm{Var}_{I_i}(fg)`` on the open interval,
and the extension by ``0`` adds the jumps ``|f(p)|g(p)`` at the ends ``p`` of ``I_i`` whose image is
inside ``(0,1)``; an end with image ``0`` or ``1`` adds nothing. For ``K\in Q``,
``\mathrm{Var}_K(fg) \le \mathrm{Var}_K(f)\sup_K g + \|f\mathbb 1_K\|_\infty\mathrm{Var}_K g`` on each
side of ``p``, and ``\|f\mathbb 1_K\|_\infty \le \mathrm{Var}_K f + |K|^{-1}\int_K|f|``, which also
bounds the jump terms ``|f(p)|g(p)``. Summing over ``K``, with ``\sum_K\mathrm{Var}_Kf \le
\mathrm{Var}f`` and ``\sum_K\int_K|f| = \|f\|_{L^1}``, gives the statement. ``\square``

*Enclosures.* On a branch of an iterate, ``g = \prod_jf_j`` with ``f_j = |1/T'|\circ T^j``; on a piece
``K = [u,v]`` the map ``T^j`` sends ``K`` monotonically onto the interval ``Y_j`` between ``T^j(u)``
and ``T^j(v)``. If the derivative of ``1/T'`` has a certified sign on ``Y_j``, then
``\sup_Kf_j = \max(f_j(u), f_j(v))`` and ``\mathrm{Var}_Kf_j = |f_j(v) - f_j(u)|``; otherwise
``\sup_K f_j`` is the enclosure of ``|1/T'|`` on ``Y_j`` and ``\mathrm{Var}_Kf_j \le
\sup_{Y_j}|(1/T')'|\,|Y_j|``. Then ``\sup_K g \le \prod_j\sup_Kf_j`` and
``\mathrm{Var}_Kg \le \sum_j\mathrm{Var}_Kf_j\prod_{i\ne j}\sup_Kf_i``.

## Proof: variation on the circle

`dfly(VarCircle, L1, D)` returns the better of two statements, for
``\mathrm{Var}_{S^1}(f) = \mathrm{Var}_{(0,1)}(f) + |f(1^-) - f(0^+)|``.

*Monotone lift mod 1.* If ``T`` is the reduction mod ``1`` of a strictly monotone
``\tilde T``, with ``λ_L = 1/|T'(0^+)|``, ``λ_R = 1/|T'(1^-)|``, ``θ`` the sum of the jumps of
``1/|T'|`` at the interior branch points and ``κ = θ + |λ_L - λ_R|`` when ``T(0^+)`` and
``T(1^-)`` are the same point of the circle, ``κ = θ + λ_L + λ_R`` otherwise, then
``\mathrm{Var}_{S^1}(Lf) \le (λ + κ/2)\mathrm{Var}_{S^1}(f) + (\mathrm{dist} + κ)\|f\|_{L^1}``.
*Proof.* ``Lf`` is the periodisation of ``u = (f\circ G)|G'|``, ``G = \tilde T^{-1}``; the
variation of a periodisation is at most the variation on the line of ``u``, which the product
inequality and the change of variables bound by ``λ\mathrm{Var}(f) + \mathrm{dist}\|f\|_{L^1} +
θ\|f\|_\infty`` plus the two end values; the end values give ``λ|f(1^-) - f(0^+)| +
(λ_L + λ_R)\|f\|_\infty`` (or ``|λ_L - λ_R|`` when the ends meet), and
``\|f\|_\infty \le \|f\|_{L^1} + \frac12\mathrm{Var}_{S^1}(f)`` on the circle. ``\square``

*Branchwise.* With ``h_i = |I_i|``, ``A_i = 2λ_i + \mathrm{dist}_ih_i`` and ``B_i = 2\mathrm{dist}_i``
for a branch onto the circle, ``A_i = 2λ_i`` and ``B_i = \mathrm{dist}_i + 2λ_i/h_i`` otherwise,
``\mathrm{Var}_{S^1}(Lf) \le \max_iA_i\,\mathrm{Var}_{S^1}(f) + \max_iB_i\|f\|_{L^1}``.
*Proof.* As in the interval case, branch by branch, adding for a branch onto the circle the jump
of ``\psi_i`` across ``0``, which is at most ``λ_i\mathrm{Var}_{I_i}(f)`` plus the variation of
``|g_i'|`` times a point value of ``f``. ``\square``

The full proofs are in the docstrings of `_dfly_circle_from_lift` and `_dfly_circle_branchwise`;
they adapt [LasotaYorke1973](@cite) to the variation on the circle.

## Proof: Lipschitz

*Statement* (`dfly(Lipschitz, L1, D)`) [GalatoloEtAl2023; Theorem 7.2](@cite). For ``T`` of
class ``C^2`` on the circle with full branches and ``D = \sup|T''/(T')^2|``,
``\mathrm{Lip}(Lf) \le λ(2D + 1)\mathrm{Lip}(f) + D(D + 1)\|f\|_{L^1}``.

*Proof* (of the source). ``\mathrm{Lip}(Lf) \le λ\|L1\|_\infty\mathrm{Lip}(f) + D\|Lf\|_\infty``,
and ``\|Lf\|_\infty \le \mathrm{Var}(Lf) + \|Lf\|_{L^1} \le λ\mathrm{Lip}(f) + (D + 1)\|f\|_{L^1}``
by the variation inequality with ``\mathrm{Var} \le \mathrm{Lip}`` on ``[0,1]``; for ``f = 1``
this gives ``\|L1\|_\infty \le D + 1``. ``\square``

## Proof: higher Sobolev norms, weighted

*Statement* (`dfly(W{k,1}, L1, D)`, ``k \ge 2``, Symbolics extension). Full branches of class
``C^{k+1}``. There is a lower triangular ``c_{j,i}``, computed in interval arithmetic, with
``\|(Lf)^{(j)}\|_{L^1} \le \sum_{i\le j}c_{j,i}\|f^{(i)}\|_{L^1}``, and for weights ``a`` with
``a_k = 1``, ``\|Lf\|_a \le A\|f\|_a + B\|f\|_{L^1}``, ``A = \max_{i\ge1}\sum_{j\ge i}a_jc_{j,i}/a_i``,
``B = \sum_{j\ge1}a_jc_{j,0}``.

*Proof.* The identity ``(L_nf)' = L_{n+1}f' + nL_n(f\,u')``, ``L_nf = \sum_y f(y)|u(y)|^n``
[ButterleyEtAl2021; (3.2)](@cite), iterated, writes ``(Lf)^{(j)}`` as a sum of
``\mathrm{coeff}\cdot L_n(f^{(i)}\prod_m(u^{(m)})^{p_m})``; ``\|L_ng\|_{L^1} \le
\int|g|\,|u|^{n-1}`` by the change of variables, so ``c_{j,i}`` is the supremum of the sum of the
weights of the monomials with ``f^{(i)}``. The weights ``a_i = \sum_{j>i}a_jc_{j,i}/(A^* - c_{i,i})``
make every ratio at most ``A^*``. ``\square``

These inequalities were developed for [NisoliTaylorCrush2023](@cite) (Section 7.2.3, automated
Lasota-Yorke inequalities, and Lemma 3.19); an inequality of this kind with ``B`` not explicit is
[Liverani2003; (1.5)](@cite).

## Proof: analytic norms

*Statement* (`dfly(Aη(η), L1, D)`, `dfly(Eρ(ρ), L1, D)`). ``\|Lf\|_{A_η} \le G(δ)C_2\|f\|_{A_η}``,
with no second term, where ``C_2`` bounds ``\sup_{S_{η'}}|Lf| \le C_2\sup_{S_η}|f|`` on an
enlarged strip ``η' = η + δ`` and ``G(δ) = 1 + 2q/(1-q)``, ``q = e^{-2πδ}`` (for the ellipse,
``q = ρ/ρ'``).

*Proof.* With ``M = \sup_{S_{η'}}|Lf|``, Cauchy's estimate gives
``|\hat c_k(Lf)| \le Me^{-2πη'|k|}``, and ``\sup_{S_η}|f| \le \|f\|_{A_η}``, so
``\|Lf\|_{A_η} = \sum_ke^{2πη|k|}|\hat c_k(Lf)| \le M\sum_kq^{|k|}``. On the ellipse,
``|\hat b_0| \le M`` and ``|\hat b_k| \le 2Mρ'^{-k}``. The bound ``C_2 = \sum_k1/\min|T_k'|``
on the enlarged neighbourhood holds by the minimum modulus principle. ``\square``

This ``A`` is a continuity constant, ``\ge 1`` in general; the compactness of the inclusion is
what the certification uses [Nisoli (2026), arXiv:2602.19435].

## Proof: noise

*Statement.* For the convolution ``N`` with the uniform density ``ρ_ξ`` of half-width ``ξ``,
``\mathrm{Var}(Nf) \le ξ^{-1}\|f\|_{L^1}``, that is ``(A, B) = (0, 1/ξ)``.

*Proof.* ``\mathrm{Var}(ρ_ξ * f) \le \mathrm{Var}(ρ_ξ)\|f\|_{L^1}`` and
``\mathrm{Var}(ρ_ξ) = 1/ξ`` [GalatoloEtAl2020](@cite). ``\square``

## Proof: uniform inequalities in C^k

The argument is that of [BahsounEtAl2018; Appendix B](@cite) (Lemmas B.1 and B.3, Propositions
B.4 and B.6, written there for ``C^1`` and ``C^2``), with the bookkeeping for every ``k`` through
the Bell polynomials. The form with ``\|f\|_{L^1}`` in the second term is **Experimental**:
it adds the step of [GalatoloEtAl2023; Theorem 7.2](@cite), which is not in the paper.

*Statement* (`uniform_distortion_constants`, `dfly(Ck{k}, ·, D)`). Full branches of class
``C^{k+1,1}`` (the code evaluates ``C^{k+2}``), ``λ < 1``, ``e_r = \sup|(u\partial)^{r-1}u'|``.

**Lemma** (uniform distortion). For every ``n`` and every inverse branch ``ψ`` of ``T^n``,
``\sup|(\log|ψ'|)^{(m)}| \le E_m := \sum_{r\le m}e_r\,B_{m,r}(1, Y_1(E), \dots, Y_{m-r}(E))/(1 - λ^r)``.

*Proof.* ``\log|ψ'| = \sum_{j<n}\log|φ_j'|\circ χ_j`` with ``φ_j`` an inverse branch of ``T``,
``χ_j`` one of ``T^j``, ``|χ_j'| \le λ^j``; for ``y = φ(x)``, ``dy/dx = \pm u(y)``, so
``(\log|φ'|)^{(r)} = \pm(u\partial)^{r-1}u'``. By Faà di Bruno and ``χ^{(s)} =
χ'Y_{s-1}((\log|χ'|)', \dots)``, with ``B_{m,r}`` homogeneous of degree ``r``,
``|(\log|φ_j'|\circ χ_j)^{(m)}| \le \sum_re_rλ^{jr}B_{m,r}(1, Y(E))`` by induction on ``m``;
sum the geometric series. ``\square`` For ``m = 1`` this is [BahsounEtAl2018; Lemma B.1](@cite).

**Proposition.** With ``M \ge \sup_n\|L^n1\|_\infty`` (``M = 1 + B_V/(1-λ_V)`` from the variation
pair, since ``\int L^n1 = 1``) and ``K_{j,r} = \sum_{q=r}^j\binom jqY_{j-q}(E)B_{q,r}(1, Y(E))``,
``\|(L^nf)^{(j)}\|_\infty \le M\sum_{r\le j}λ^{nr}K_{j,r}\|f^{(r)}\|_\infty``, hence
``\|L^nf\|_{C^k} \le Mλ^{kn}\|f\|_{C^k} + M\max_{r<k}\sum_{j\ge r}K_{j,r}\|f\|_{C^{k-1}}``, and
the forms with ``\|f\|_\infty`` and with ``\|f\|_{L^1}`` in the second term.

*Proof.* Leibniz and Faà di Bruno on ``L^nf = \sum_ψ f\circ ψ\,|ψ'|``, with
``|ψ'|^{(s)} = |ψ'|Y_s((\log|ψ'|)', \dots)``, ``|ψ'| \le λ^n`` and ``\sum_ψ|ψ'| = L^n1``; for the
``L^1`` form, the terms with ``f`` itself are ``K_{j,0}L^n|f|`` and
``\|L^ng\|_\infty \le λ_V^n\mathrm{Var}(g) + M\|g\|_{L^1}``, the step of
[GalatoloEtAl2023; Theorem 7.2](@cite) for the iterates. ``\square`` For ``k = 1`` the first form
is [BahsounEtAl2018; Proposition B.4](@cite).

## Proof: weighted C^k (Experimental)

*One step* (`sup_dfly_coefficient_matrix`, `dfly(norm::WeightedCk, ·, D)`). With full branches,
each ``x`` has one preimage ``y_b`` in each branch, so from the same expansion
``|(Lf)^{(j)}(x)| \le \sum_i\|f^{(i)}\|_\infty\sum_b\sum_t|\mathrm{coeff}_t||M_t(y_b)||u(y_b)|^{n_t}``
(the power ``n_t``: there is no change of variables). The supremum over ``x`` is taken on
boxes, with the preimages enclosed. The weights are those of the Sobolev case. With ``L^1`` in
the second term, the terms with ``f`` itself are bounded by ``c^{L^1}_{j,0}L|f|`` and
``\|L|f|\|_\infty \le λ_V\|f'\|_\infty + (B_V + 1)\|f\|_{L^1}``. ``\square``

*Uniform* (`uniform = true`). The bound of the proposition above, weighted by ``a``.

## Proof: the lift with the iterates (Experimental)

For ``n = 1`` this is [The strong resolvent of L](nisoli_a7.md).

*Statement* (`strong_resolvent_lift` with the pairs ``(α_j, β_j)`` of ``L^j``, ``j \le n``). Let
``M_k(z) = \|(zI - L_k)^{-1}\|_w``, ``δ_k = \|L - L_k\|_{s\to w}``, ``α_0 = 1``, ``β_0 = 0`` and
``S_n(z) = \sum_{j<n}|z|^{n-1-j}(α_j + β_jE_{s\to w})``. If
``|z|^n > α_n + β_nM_k(z)δ_k``, then ``z \notin σ(L)`` and
``\mathcal R_s(z, L) \le (β_nM_k(z)E_{s\to w} + S_n(z))/(|z|^n - α_n - β_nM_k(z)δ_k)``.

*Proof.* For ``(zI - L)u = f``, ``(z^n - L^n)u = \sum_{j<n}z^{n-1-j}L^jf``, the identity of the
truncated Laurent expansion in the proof of Proposition A.14 of [Nisoli (2026),
arXiv:2602.19435]; strong norms give ``(|z|^n - α_n)\|u\|_s \le β_n\|u\|_w + S_n(z)\|f\|_s``,
which is Lemma A.5 there for ``n = 1``; ``(zI - L_k)u = f + (L - L_k)u`` gives
``\|u\|_w \le M_k(z)(E_{s\to w}\|f\|_s + δ_k\|u\|_s)``; substitute. With ``f = 0`` this gives
injectivity, and ``L^n`` has a one-step inequality with contraction ``α_n``, so the essential
spectral radius of ``L`` is at most ``α_n^{1/n} < |z|``, as in Remark A.6 there and
[BlumenthalEtAl2025; Proposition 2.5(b)](@cite). ``\square`` For ``n = 1`` it is Proposition A.7
of [Nisoli (2026), arXiv:2602.19435]; the iterate version is Proposition A.8 of the version in
preparation.

*A fixed point under a triple.* If ``\|L^nf\|_s \le CA^n\|f\|_s + B\|f\|_w`` for every ``n``, with
``A < 1``, a fixed point ``h = L^nh`` satisfies ``\|h\|_s \le B\|h\|_w``, since ``CA^n \to 0``.
