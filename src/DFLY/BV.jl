@doc raw"""
    dfly(VarInterval, L1, D::PwMap) -> DFLYCoefficients

Constants ``(A, B)`` with ``\mathrm{Var}(Lf) \le A\,\mathrm{Var}(f) + B\,\|f\|_{L^1}`` on ``[0, 1]``,
for ``D`` with ``C^2`` branches ``T_i`` on ``I_i``, ``h_i = |I_i|``,
``λ = \max_i\sup|1/T_i'|`` (`max_inverse_derivative`) and
``\mathrm{dist} = \max_i\sup|T_i''/(T_i')^2|`` (`max_distortion`):
```math
(A, B) = (λ, \mathrm{dist})\ \text{for full branches},\qquad
(A, B) = \Bigl(2λ,\ \mathrm{dist} + \frac{2λ}{\min_ih_i}\Bigr)\ \text{for one non-full branch}.
```
With two or more branches not all full, the pair is that of [EslamiGora2013; Proposition 3.1](@cite),
[`_dfly_eslami_gora`](@ref), whose ``A`` counts only the endpoints whose image is not ``0`` or
``1`` and is at most ``2λ``.

Proof. ``Lf = \sum_i\psi_i``, ``\psi_i = (f\circ g_i)|g_i'|`` on ``J_i = T(I_i)``, extended by 0, and
``V_i = \mathrm{Var}_{I_i}(f)``. The product inequality and the change of variables ``y = T(x)``
give ``\mathrm{Var}_{J_i}(\psi_i) \le λV_i + \mathrm{dist}\,\|f\|_{L^1(I_i)}``. For full branches that
is the whole of ``\mathrm{Var}_{(0,1)}(\psi_i)``. Otherwise the extension by 0 adds at most the two end
values, ``λ(|f(a^+)| + |f(b^-)|)`` for ``I_i = (a, b)``; with ``c`` a point where ``|f|`` is close to
``\inf_{I_i}|f|``, ``|f(a^+)| \le \inf|f| + \mathrm{Var}_{(a,c)}f`` and
``|f(b^-)| \le \inf|f| + \mathrm{Var}_{(c,b)}f``, so
``|f(a^+)| + |f(b^-)| \le 2\inf_{I_i}|f| + V_i \le 2\|f\|_{L^1(I_i)}/h_i + V_i``. Summing over ``i``,
with ``\sum_iV_i \le \mathrm{Var}(f)``, gives the pair.

This is the inequality of Lasota and Yorke [LasotaYorke1973](@cite); a proof in the norm of
measures is in [Liverani2003; Lemma 1.2 for full branches and Section 1.6 for piecewise maps](@cite).  With the constants ``2/\inf|T'|`` and
``\max_k2/|P_k| + \mathrm{dist}`` it is [GalatoloEtAl2023; Lemma 5.1, (23)](@cite), and ``(λ, \mathrm{dist})`` for full
branches is [GalatoloEtAl2023; (24)](@cite); [GalatoloNisoli2014; Theorem 5.2](@cite) proves it for the norm of measures.  For non-full
branches the ``B`` above is smaller than that of [GalatoloEtAl2023; (23)](@cite): the term ``2/\min_ih_i`` carries the
factor ``λ``, by the bound on the two end values in the proof.

A map with an infinite derivative at a branch endpoint goes to [`dfly_inf_der`](@ref).
"""
function dfly(N1::Type{VarInterval}, N2::Type{L1}, D::PwMap)
    if has_infinite_derivative_at_endpoints(D)
        return dfly_inf_der(N1, N2, D, 10^-3)
    end

    dist = max_distortion(D)
    lam = max_inverse_derivative(D)
    vec = endpoints(D)
    disc = maximum(2 / abs(vec[i] - vec[i+1]) for i = 1:nbranches(D))

    if is_full_branch(D)
        abs(lam) < 1 || # these are intervals, so this is *not* equal to abs(lam) >= 1.
            throw(DomainError(lam, "the map is not expanding: no DFLY inequality"))
        return DFLYCoefficients(VarInterval, L1, sup(lam), sup(dist))
    elseif nbranches(D) == 1
        abs(2 * lam) < 1 || throw(DomainError(2 * lam,
            "expansivity is insufficient to prove a DFLY (2λ ≥ 1); try an iterate"))
        return DFLYCoefficients(VarInterval, L1, sup(2 * lam), sup(dist + lam * disc))
    else
        return _dfly_eslami_gora(D)
    end
end

@doc raw"""
    _dfly_eslami_gora(D::PwMap) -> DFLYCoefficients

The pair of [EslamiGora2013; Proposition 3.1](@cite) for a map with ``q \ge 2`` branches
``I_i = (a_{i-1}, a_i)`` of ``[0, 1]``, each monotone, ``C^2`` up to its endpoints, with
``|T_i'| \ge s_i > 1``:

```math
\mathrm{Var}(Lf) \le \max_i\Bigl(\frac1{s_i} + η_i\Bigr)\mathrm{Var}(f)
+ \Bigl(\frac{M}{s^2} + \frac{2\max_iη_i}{\min_i|I_i|}\Bigr)\|f\|_{L^1},
```

``s = \min_is_i``, ``M = \max_iM_i`` with ``M_i`` a Lipschitz constant of ``T_i'``, and

```math
η_1 = \max\Bigl\{\frac{δ_0^+}{s_1}, \frac{δ_1^+}{s_2}\Bigr\},\quad
η_q = \max\Bigl\{\frac{δ_{q-1}^-}{s_{q-1}}, \frac{δ_q^-}{s_q}\Bigr\},\quad
η_i = \max\Bigl\{\frac{δ_{i-1}^-}{s_{i-1}}, \frac{δ_i^+}{s_{i+1}}\Bigr\}\ (1 < i < q),
```

where ``δ_i^\pm = 0`` if ``T(a_i^\pm) \in \{0, 1\}`` and ``1`` otherwise (a "hanging"
endpoint). Here ``1/s_i`` is `branch_inverse_derivative`, ``M_i`` is
[`bound_branch_second_derivative`](@ref) (``\sup|T_i''|``, a Lipschitz constant of ``T_i'``),
and ``δ = 0`` only when the enclosure of the image of the endpoint is exactly ``0`` or ``1``;
otherwise ``δ = 1``, which can only increase ``η``. All in interval arithmetic, upper
endpoints. Since ``η_i \le λ``, ``A \le 2λ``: never worse than the classical constant, and
below ``1`` whenever ``1/s_i + 1/s_{i+1} < 1`` around every hanging endpoint
([EslamiGora2013; Theorem 3.2](@cite)), with no iterate. Throws a `DomainError` if ``A \ge 1``.
"""
function _dfly_eslami_gora(D::PwMap)
    a, b = domain(D)
    (isequal_interval(interval(a), interval(0)) && isequal_interval(interval(b), interval(1))) ||
        throw(ArgumentError("the Eslami-Góra pair is stated on [0, 1]"))
    br = branches(D)
    q = length(br)
    λ = [interval(sup(branch_inverse_derivative(x))) for x in br]       # ≥ 1/s_i
    all(l -> sup(l) < 1, λ) ||
        throw(DomainError(maximum(sup.(λ)), "a branch is not expanding: no DFLY inequality"))
    Mi = [interval(sup(bound_branch_second_derivative(x))) for x in br]
    hanging(y) = !(isequal_interval(interval(y), interval(0)) ||
                   isequal_interval(interval(y), interval(1)))
    δp = [hanging(x.Y[1]) for x in br]          # δp[i] = δ_{i-1}^+, left end of branch i
    δm = [hanging(x.Y[2]) for x in br]          # δm[i] = δ_i^-, right end of branch i
    z = interval(0)
    w(δ, l) = δ ? l : z
    η = Vector{Interval{Float64}}(undef, q)
    η[1] = max(w(δp[1], λ[1]), w(δp[2], λ[2]))
    η[q] = max(w(δm[q-1], λ[q-1]), w(δm[q], λ[q]))
    for i = 2:q-1
        η[i] = max(w(δm[i-1], λ[i-1]), w(δp[i+1], λ[i+1]))
    end
    A = maximum(sup(λ[i] + η[i]) for i = 1:q)
    A < 1 || throw(DomainError(A,
        "the Eslami-Góra constant max_i(1/s_i + η_i) is not below 1; try an iterate"))
    ep = endpoints(D)
    hmin = minimum(interval(ep[i+1]) - interval(ep[i]) for i = 1:q)
    λmax = maximum(λ)
    B = maximum(Mi) * λmax^2 + 2 * maximum(η) / hmin
    return DFLYCoefficients(VarInterval, L1, A, sup(B))
end

@doc raw"""
    dfly_rychlik(VarInterval, L1, D::PwMap; base = D, pieces = (10, 20, 40, 80)) -> DFLYCoefficients

Constants ``(A, B)`` with ``\mathrm{Var}(Lf) \le A\,\mathrm{Var}(f) + B\,\|f\|_{L^1}`` on ``[0, 1]``,
from [BoyarskyGora1997; Lemmas 5.4.2 and 5.4.3](@cite) (after Rychlik): with ``g = 1/|T'|`` on the
interiors of the branches and ``g = 0`` at the branch points, and ``Q`` a finite partition finer
than the branches,

```math
A = \|g\|_\infty + \max_{K\in Q} V_K g, \qquad B = \max_{K\in Q} \frac{V_K g}{|K|}.
```

Only ``g`` and its variation enter, not ``T''``, so a branch may have an infinite derivative at an
end (``g \to 0`` there). ``Q`` is the ``m`` equal pieces of each branch, the last piece of a branch
and the first of the next forming one ``K`` around their common point; each ``m`` in `pieces` is
tried and the pair with the least ``B/(1 - A)`` is returned. In ``V_K g`` the jump of ``g`` at a
branch end counts only if the end *hangs*, i.e. its image (`Y` of the branch) is not certified
equal to an end of the domain: when it is, the corresponding term of ``Lf`` has no jump inside
``(0, 1)``. This restriction refines the lemma; see the proof page.

The branches of `D` are compositions (`∘`, as built by `D1 ∘ D2`) of branches of `base`, and ``g``
is the product of the one-step factors ``1/|T_{c_j}'|(T^j x)``, each evaluated with
`inverse_derivative` (so that a closed form written for a branch of `base` is used) on its
argument intersected with its branch's domain. On a piece ``K = [u, v]`` of a branch,

```math
\sup_K g \le \prod_j \max(f_j(u), f_j(v)), \qquad
V_K g \le \sum_j |f_j(v) - f_j(u)| \prod_{i\ne j} \max(f_i(u), f_i(v)),
```

where ``\max(f_j(u), f_j(v))`` and ``|f_j(v) - f_j(u)|`` are used when the derivative of
`x -> inverse_derivative(f, x)` (`f` the one-step branch), enclosed on the image ``T^j(K)``, has a
certified sign, so that ``f_j`` is monotone on ``K``; otherwise, if that derivative is bounded
on ``T^j(K)``, the enclosure of ``|1/T'|`` on ``T^j(K)`` and ``\sup|(1/T')'|\,|T^j(K)|``. The
second inequality is ``\mathrm{Var}(fg) \le \mathrm{Var}(f)\sup|g| + \sup|f|\,\mathrm{Var}(g)``.
A `DomainError` is thrown where neither the sign nor a bound is certified, and if ``A \ge 1``
for every ``m``.
"""
function dfly_rychlik(::Type{VarInterval}, ::Type{L1}, D::PwMap; base::PwMap = D,
                      pieces = (10, 20, 40, 80))
    best = nothing
    for (A, B) in _rychlik_pairs(D; base, pieces)
        A < 1 || continue
        if best === nothing || B / (1 - A) < best[2] / (1 - best[1])
            best = (A, B)
        end
    end
    best === nothing && throw(DomainError(pieces, "the Rychlik constant A is not below 1 for any number of pieces; try an iterate"))
    return DFLYCoefficients(VarInterval, L1, best[1], best[2])
end

# The pairs (A, B) of the inequality of `dfly_rychlik`, one for each number of pieces in
# `pieces`, whatever A is: the inequality Var(Lf) ≤ A Var(f) + B‖f‖_{L¹} holds also with A ≥ 1
# (used, for instance, to show that L maps functions of bounded variation to functions of
# bounded variation). `dfly_rychlik` keeps the one with A < 1 and the least B/(1 - A).
function _rychlik_pairs(D::PwMap; base::PwMap = D, pieces = (10, 20, 40, 80))
    a0, a1 = domain(D)
    unit = (interval(a0), interval(a1))
    flatten(f) = f isa ComposedFunction ? vcat(flatten(f.inner), flatten(f.outer)) : Any[f]
    function base_index(f)
        k = findfirst(br -> br.f === f, base.branches)
        k === nothing && throw(ArgumentError("a one-step map of D is not a branch of base"))
        return k
    end
    domain_of(f) = (X = base.branches[base_index(f)].X; hull(X[1], X[2]))
    # the factors f_j = |1/T'|(T^j x) at an interval x of a branch with one-step maps fs
    function factors(fs, x)
        out = Interval{Float64}[]
        y = x
        for f in fs
            yc = intersect_interval(y, domain_of(f))
            isempty_interval(yc) && throw(DomainError(y, "an orbit leaves the branch it is assigned to"))
            push!(out, try
                abs(inverse_derivative(f, yc))
            catch e
                e isa DomainError || rethrow()
                throw(DomainError(yc, "1/T' cannot be evaluated at a branch end (the default " *
                    "inverse_derivative differentiates the branch, which fails where T' is infinite); " *
                    "define inverse_derivative for the branch in closed form"))
            end)
            y = f(yc)
        end
        return out
    end
    # on a piece K = [u, v] of a branch: for each factor, an upper bound of its sup and of its
    # variation on K. T^j maps K monotonically onto the interval Y_j between T^j(u) and T^j(v), so
    # Var_K f_j = Var_{Y_j} h_j with h_j = |1/T'| on its branch. If the derivative of 1/T' has a
    # certified sign on Y_j, h_j is monotone there and its variation is |h_j(end) - h_j(start)|;
    # otherwise, if that derivative is bounded on Y_j, Var ≤ sup|h_j'| |Y_j|; otherwise throw.
    function piece(fs, u, v)
        su = Interval{Float64}[]; va = Interval{Float64}[]
        yu, yv = u, v
        for f in fs
            dom = domain_of(f)
            a_ = intersect_interval(yu, dom); b_ = intersect_interval(yv, dom)
            (isempty_interval(a_) || isempty_interval(b_)) &&
                throw(DomainError(yu, "an orbit leaves the branch it is assigned to"))
            Y = intersect_interval(hull(a_, b_), dom)
            ha, hb = try
                abs(inverse_derivative(f, a_)), abs(inverse_derivative(f, b_))
            catch e
                e isa DomainError || rethrow()
                throw(DomainError(Y, "1/T' cannot be evaluated at a branch end (the default " *
                    "inverse_derivative differentiates the branch, which fails where T' is infinite); " *
                    "define inverse_derivative for the branch in closed form"))
            end
            d = try
                derivative(x -> inverse_derivative(f, x), Y)
            catch
                emptyinterval()
            end
            if !isempty_interval(d) && (inf(d) >= 0 || sup(d) <= 0)
                push!(su, interval(max(sup(ha), sup(hb))))
                push!(va, interval(sup(abs(hb - ha))))
            elseif !isempty_interval(d) && isbounded(d)
                push!(su, interval(sup(abs(inverse_derivative(f, Y)))))
                push!(va, interval(sup(abs(d)) * sup(diam(Y))))
            else
                throw(DomainError(Y, "neither the sign nor a bound of (1/T')' is certified on a piece"))
            end
            yu, yv = f(a_), f(b_)
        end
        supg = prod(su)
        var = sum(va[j] * prod((su[k] for k in eachindex(su) if k != j); init = interval(1.0))
                  for j in eachindex(su))
        return supg, var
    end
    branchdata = map(D.branches) do br
        fs = flatten(br.f)
        hang_l = !(isequal_interval(br.Y[1], unit[1]) || isequal_interval(br.Y[1], unit[2]))
        hang_r = !(isequal_interval(br.Y[2], unit[1]) || isequal_interval(br.Y[2], unit[2]))
        gl = prod(factors(fs, br.X[1]))
        gr = prod(factors(fs, br.X[2]))
        (fs = fs, X = br.X, hang_l = hang_l, hang_r = hang_r, gl = sup(gl), gr = sup(gr))
    end
    function constants(m)
        G = interval(0.0)
        VK = Interval{Float64}[]; LK = Interval{Float64}[]
        first_last = Vector{Tuple{Interval{Float64},Interval{Float64},Interval{Float64},Interval{Float64}}}()
        for d in branchdata
            lo, hi = sup(d.X[1]), inf(d.X[2])
            pts = [d.X[1]; [interval(lo + (hi - lo) * i / m) for i = 1:m-1]; d.X[2]]
            V = Interval{Float64}[]
            for i = 1:m
                sg, v = piece(d.fs, pts[i], pts[i+1])
                G = max(G, sg)
                push!(V, v)
            end
            len = interval(hi - lo) / m     # a lower bound of the piece length up to the ends' radius
            for i = 2:m-1
                push!(VK, V[i]); push!(LK, len)
            end
            push!(first_last, (V[1], V[m], len, len))
        end
        nb = length(branchdata)
        bd = branchdata
        push!(VK, first_last[1][1] + (bd[1].hang_l ? interval(bd[1].gl) : interval(0.0))); push!(LK, first_last[1][3])
        for k = 1:nb-1
            jmp = (bd[k].hang_r ? interval(bd[k].gr) : interval(0.0)) + (bd[k+1].hang_l ? interval(bd[k+1].gl) : interval(0.0))
            push!(VK, first_last[k][2] + first_last[k+1][1] + jmp)
            push!(LK, first_last[k][4] + first_last[k+1][3])
        end
        push!(VK, first_last[nb][2] + (bd[nb].hang_r ? interval(bd[nb].gr) : interval(0.0))); push!(LK, first_last[nb][4])
        A = G + maximum(VK)
        B = maximum(sup.(VK) ./ inf.(LK))
        return sup(A), B
    end
    return [constants(m) for m in pieces]
end

# ---------------------------------------------------------------------------------------
# VarCircle: the same operator, the variation that counts the jump across 0 ~ 1.
# ---------------------------------------------------------------------------------------

function _assert_unit_circle_domain(D::PwMap)
    a, b = domain(D)
    if !(isequal_interval(a, interval(0)) && isequal_interval(b, interval(1)))
        throw(ArgumentError(
            "VarCircle is the variation on [0,1] with 0 and 1 identified, " *
            "and this PwMap has domain ($a, $b)",
        ))
    end
    return nothing
end

# Whether T(1^-) and T(0^+) are the same point of the circle, 0 and 1 being identified;
# `false` whenever the stored enclosures do not settle it, which is the side that pays more.
function _same_circle_point(y1, y2)
    zeroY, oneY = interval(0), interval(1)
    isequal_interval(y1, y2) && return true
    isequal_interval(y1, zeroY) && isequal_interval(y2, oneY) && return true
    isequal_interval(y1, oneY) && isequal_interval(y2, zeroY) && return true
    return false
end

@doc raw"""
    dfly(VarCircle, L1, D::PwMap) -> DFLYCoefficients

Constants ``(A,B)`` such that the transfer operator of `D`, read as a map of the circle
``[0,1]/\{0\sim 1\}``, satisfies

```math
\mathrm{Var}_{S^1}(Lf) \le A\,\mathrm{Var}_{S^1}(f) + B\,\|f\|_{L^1},
\qquad
\mathrm{Var}_{S^1}(f) = \mathrm{Var}_{(0,1)}(f) + |f(1^-)-f(0^+)| ,
```

the norm of [`VarCircle`](@ref).  Two statements are proved below:
[`_dfly_circle_from_lift`](@ref), under the hypothesis of
[`has_monotone_mod1_lift`](@ref), which every map built by [`mod1_dynamic`](@ref)
satisfies, and [`_dfly_circle_branchwise`](@ref), which assumes nothing beyond
expansivity.  The second is returned when the first does not apply.

Where both apply they are ranked on ``B/(1-A)``, the a priori bound on the strong norm of
the invariant density that [`invariant_measure_strong_norm_bound`](@ref) reads off the
pair, with a pair failing ``A<1`` ranking last; two values of it differing by less than
``10^{-8}``, in absolute terms or relative to the larger of the two, count as equal, and
the smaller ``A`` then decides.  The tolerance is what keeps the rounding residue in ``B``
described under [`_dfly_circle_from_lift`](@ref) from deciding ``A``: on ``3x \bmod 1``
the lift gives ``(1/3, 1.67\cdot10^{-16})`` and the branchwise statement ``(2/3, 0)``, so
untolerated ranking returns ``A=2/3`` where ``A=1/3`` is proved, and the caller cannot see
from the pair that it happened.  A caller who needs to know which statement the pair came
from compares it with `_dfly_circle_from_lift(D)`; both routines may be called directly.

Two terms separate these from `dfly(VarInterval, L1, D)`, which is derived from the same
ingredients -- the minimum of ``|T'|``, the branch lengths and a bound on ``T''/(T')^2``.
The interval statement bounds a point value of ``f`` on the ``i``-th branch by
``\inf_{I_i}|f| + \mathrm{Var}_{I_i}(f)`` and so pays ``\|f\|_{L^1(I_i)}/|I_i|``, which is
where its ``B`` picks up the ``2λ/\min_i|I_i|`` of the non-full-branch case; on the circle
the two arcs joining two points carry between them the whole variation, so a point value
costs ``\|f\|_{L^1} + \frac12\mathrm{Var}_{S^1}(f)`` instead and the branch length leaves
``B`` altogether.  What appears in its place is the variation ``Lf`` acquires across ``0``,
which the interval norm does not see; for a monotone mod 1 lift that variation is paid for
by the jumps of ``f`` itself except at the two ends of the domain, and the whole of the
circle statement's ``B`` comes from those two ends.

On the beta shift ``T_0(x) = \beta x \bmod 1`` with ``\beta = (1+\sqrt{23})/2`` the pair is
``A = B = 2/\beta = 0.690151\ldots``, against ``A = 0.690151\ldots``,
``B = 2/(\beta-2) = 2.22738\ldots`` on the interval, so the a priori bound ``B/(1-A)`` on
the invariant density is ``2/(\beta-2) = 2.22738\ldots`` in a norm larger than the one in
which the interval pair gives ``2\beta/(\beta-2)^2 = 7.18860\ldots``.

Neither statement dominates the other: the lift pays ``\theta`` and
``|\lambda_L-\lambda_R|`` for the jumps of ``1/|T'|`` at the branch points, which the
branchwise statement charges to the distortion instead, so a piecewise linear map all of
whose branches are onto the circle is sharper read branchwise -- for
``4x`` on ``(0,1/2)`` continued by ``8x`` on ``(1/2,1)`` the branchwise pair is
``(1/2, 0)``, and ``B=0`` is sharp because Lebesgue is invariant, against ``(3/8, 1/4)``
from the lift.

Throws an `ArgumentError` for a `PwMap` whose domain is not ``[0,1]``, and for one with an
infinite derivative at an endpoint: [`dfly_inf_der`](@ref) covers that case on the interval
and has no circle counterpart here.

The two statements and their proofs are in the docstrings of [`_dfly_circle_from_lift`](@ref) and
[`_dfly_circle_branchwise`](@ref); they adapt the argument of [LasotaYorke1973](@cite) for the variation on the
interval to the variation on the circle.
"""
function dfly(::Type{VarCircle}, ::Type{L1}, D::PwMap)
    _assert_unit_circle_domain(D)
    if has_infinite_derivative_at_endpoints(D)
        throw(ArgumentError(
            "no VarCircle statement is proved for a map with an infinite derivative at " *
            "a branch endpoint; dfly_inf_der covers that case on the interval",
        ))
    end
    c = _dfly_circle_branchwise(D)
    if has_monotone_mod1_lift(D)
        c = _better_dfly_pair(_dfly_circle_from_lift(D), c)
    end
    c.A < 1.0 || throw(DomainError(c.A,
        "expansivity is insufficient for a DFLY on the circle (A ≥ 1); try an iterate"))
    return c
end

# Both pairs are proved, so either may be returned; `B/(1-A)` ranks them because that is
# what the pair is used for downstream, and a pair that does not contract comes last.
_dfly_apriori_bound(c) = c.A < 1.0 ? (c.B ⊘₊ (1.0 ⊖₋ c.A)) : Inf

# Two a priori bounds count as the same when they differ by less than 1e-8, absolutely or
# relative to the larger: a difference that small never reaches anything downstream, where
# the bound is multiplied by the projection error and compared with quantities orders of
# magnitude larger, and the absolute floor is far above the rounding residue that
# `_dfly_circle_from_lift` carries in `B`, a few units in the last place per branch point.
# Without it a residue of 1e-16 in `B` decides `A` by a factor two on `3x mod 1`.
_dfly_same_bound(h1, h2) = isapprox(h1, h2; rtol = 1e-8, atol = 1e-8)

function _better_dfly_pair(c1, c2)
    h1, h2 = _dfly_apriori_bound(c1), _dfly_apriori_bound(c2)
    _dfly_same_bound(h1, h2) && return c1.A <= c2.A ? c1 : c2
    return h1 <= h2 ? c1 : c2
end

@doc raw"""
    _dfly_circle_from_lift(D::PwMap) -> DFLYCoefficients

The pair of the following lemma, which needs [`has_monotone_mod1_lift`](@ref).

**Lemma.** Let ``T:[0,1]\to[0,1]`` have branches ``T_i`` on ``I_i=(a_{i-1},a_i)``,
``0=a_0<\dots<a_m=1``, with ``T_i\in C^2(\bar I_i)``,

```math
\lambda := \max_i \sup_{\bar I_i}|1/T_i'| < 1,
\qquad
\mathrm{dist} := \max_i \sup_{\bar I_i}|T_i''/(T_i')^2| < \infty,
```

and let ``T`` be the reduction mod ``1`` of a strictly monotone ``\tilde T:[0,1]\to\mathbb R``,
that is, ``T(a_i^-)=1`` and ``T(a_i^+)=0`` at every interior branch point for increasing
branches, the two exchanged for decreasing ones.  Put

```math
\lambda_L := \frac{1}{|T'(0^+)|},\qquad
\lambda_R := \frac{1}{|T'(1^-)|},\qquad
\theta := \sum_{i=1}^{m-1}\left| \frac{1}{|T'(a_i^-)|} - \frac{1}{|T'(a_i^+)|}\right| ,
```

```math
\kappa := \theta +
\begin{cases}
|\lambda_L-\lambda_R| & \text{if } T(1^-) \text{ and } T(0^+) \text{ are the same point of } S^1,\\
\lambda_L+\lambda_R & \text{otherwise.}
\end{cases}
```

Then, for every ``f\in BV(S^1)``,

```math
\mathrm{Var}_{S^1}(Lf) \le \left(\lambda+\frac{\kappa}{2}\right)\mathrm{Var}_{S^1}(f)
 + (\mathrm{dist}+\kappa)\,\|f\|_{L^1} .
```

*Proof.* Four steps.

(1) *Point values.* For ``x,y`` points of approximate continuity of ``f``, the two arcs of
the circle joining them carry between them ``\mathrm{Var}_{S^1}(f)``, and ``|f(x)-f(y)|``
is at most the variation along either of them, so ``|f(x)-f(y)|\le\frac12\mathrm{Var}_{S^1}(f)``;
integrating in ``y`` over the circle, whose length is ``1``,

```math
\|f\|_\infty \le \|f\|_{L^1} + \tfrac12\mathrm{Var}_{S^1}(f).
```

(2) *``Lf`` is a periodisation.*  Let ``G=\tilde T^{-1}:(\alpha_-,\alpha_+)\to(0,1)``, with
``\{\alpha_-,\alpha_+\}=\{\tilde T(0),\tilde T(1)\}``, let ``u = (f\circ G)\,|G'|`` on
``(\alpha_-,\alpha_+)`` and let ``u`` be extended by ``0`` to ``\mathbb R``.  The preimages
of ``y\in S^1`` are the ``G(y+n)`` with ``y+n\in(\alpha_-,\alpha_+)``, so
``Lf(y) = \sum_{n\in\mathbb Z} u(y+n)``.

(3) *The variation of a periodisation.*  For ``w\in BV(\mathbb R)`` of compact support and
``Pw=\sum_n w(\cdot+n)``, the points of a cyclic partition of the circle, translated by all
integers, form an increasing bi-infinite sequence in ``\mathbb R`` along which the cyclic
sum for ``Pw`` is bounded term by term by the variation sum for ``w``; hence
``\mathrm{Var}_{S^1}(Pw)\le\mathrm{Var}_{\mathbb R}(w)
=\mathrm{Var}_{(\alpha_-,\alpha_+)}(w)+|w(\alpha_-^+)|+|w(\alpha_+^-)|``.  When
``\alpha_+-\alpha_-\in\mathbb N``, which happens exactly when ``T(1^-)`` and ``T(0^+)`` are
the same point of ``S^1``, the two end jumps fall on one point of the circle and only their
difference survives:
``\mathrm{Var}_{S^1}(Pw)\le\mathrm{Var}_{(\alpha_-,\alpha_+)}(w)+|w(\alpha_-^+)-w(\alpha_+^-)|``.

(4) *The two pieces.*  Let ``t_i`` be the integer with ``G(t_i)=a_i``.  On each
``(t_{i-1},t_i)`` the factor ``|G'|`` is absolutely continuous, and
``\mathrm{Var}_J(\phi\psi)\le\sup_J|\psi|\,\mathrm{Var}_J(\phi)+\int_J|\phi|\,|\psi'|``
with ``\phi=f\circ G``, ``\psi=|G'|`` gives
``\lambda\,\mathrm{Var}_{I_i}(f)+\int_{I_i}|f|\,|T''/(T')^2|\,dx`` after the change of
variables ``y=T(x)``, since ``|G''/G'|=|T''/(T')^2|`` and ``\mathrm{Var}(f\circ G)=
\mathrm{Var}(f)`` for monotone ``G``.  At an interior ``t_i`` the jump of ``u`` is at most
``\lambda|f(a_i^+)-f(a_i^-)|`` plus ``\|f\|_\infty`` times the jump of ``1/|T'|`` there.
Summing, and recognising ``\sum_i\mathrm{Var}_{I_i}(f)`` plus the interior jumps of ``f`` as
``\mathrm{Var}_{(0,1)}(f)``,

```math
\mathrm{Var}_{(\alpha_-,\alpha_+)}(u) \le \lambda\,\mathrm{Var}_{(0,1)}(f)
 + \mathrm{dist}\,\|f\|_{L^1} + \theta\,\|f\|_\infty .
```

For the end terms, ``|u(\alpha_-^+)| = \lambda_L|f(0^+)|`` and
``|u(\alpha_+^-)| = \lambda_R|f(1^-)|`` for an increasing lift, the two exchanged for a
decreasing one, and writing ``\lambda_L|a|+\lambda_R|b| =
\lambda_R(|b|-|a|)+(\lambda_L+\lambda_R)|a|`` for ``|a|\le|b|`` and symmetrically otherwise,

```math
|u(\alpha_-^+)|+|u(\alpha_+^-)| \le \lambda\,|f(1^-)-f(0^+)| + (\lambda_L+\lambda_R)\|f\|_\infty ,
```

using ``\max(\lambda_L,\lambda_R)\le\lambda``; in the case of step (3) where only the
difference survives, ``\lambda_L f(0^+)-\lambda_R f(1^-) = \lambda_L(f(0^+)-f(1^-)) +
(\lambda_L-\lambda_R)f(1^-)``, and symmetrically, give the same bound with
``|\lambda_L-\lambda_R|`` in place of ``\lambda_L+\lambda_R``.  In both cases the first
summand is ``\lambda`` times the jump of ``f`` across ``0``, which completes
``\lambda\,\mathrm{Var}_{(0,1)}(f)`` into ``\lambda\,\mathrm{Var}_{S^1}(f)``, and what is
left is ``\kappa\|f\|_\infty``.  Step (1) turns that into
``\kappa\|f\|_{L^1}+\frac{\kappa}{2}\mathrm{Var}_{S^1}(f)``. ``\square``

A map with no partial branch, a ``C^1`` lift, so that ``\theta=0``, and
``|T'(0^+)|=|T'(1^-)|`` has ``\kappa=0``, hence ``A=\lambda`` and ``B=\mathrm{dist}``,
which is the pair of the full-branch case of `dfly(VarInterval, L1, D)`: for
``x\mapsto 2x`` it is ``A=1/2``, ``B=0``, and ``B/(1-A)=0`` is the variation of the
invariant density, Lebesgue.  The beta shift ``\beta x \bmod 1`` has a linear lift, so
``\mathrm{dist}=\theta=0``, and one partial branch, so
``\kappa=\lambda_L+\lambda_R=2/\beta``, giving ``A=B=2/\beta``.

The computed ``\theta``, and in the closing case the computed ``|\lambda_L-\lambda_R|``,
carry a rounding residue.  The two one-sided values at a branch point are evaluated as
separate enclosures of ``1/|T'|``, one from each branch's own formula, and interval
subtraction of an enclosure from itself returns an interval symmetric about zero rather
than zero; so a branch point where the true jump vanishes still contributes about one unit
in the last place of ``\lambda``.  For ``3x \bmod 1`` the two interior branch points and
the two ends of the domain give ``\kappa=1.67\cdot10^{-16}``, hence
``B=1.67\cdot10^{-16}`` where the true ``B`` is ``0``, while for ``2x`` and ``4x`` it is
exactly ``0`` because ``1/2`` and ``1/4`` are representable.  The pair is a valid bound
either way; what the residue costs is ``10^{-16}`` in ``B``, and the tolerance in the
ranking of `dfly(VarCircle, L1, D)`.

Testing the two enclosures for equality would not remove it, since two different numbers
can share an enclosure and so equal enclosures do not prove the jump is zero.  What proves
it is that the branches come from one ``C^1`` lift, which [`mod1_dynamic`](@ref) knows when
it builds them, reducing a single ``f`` mod ``1``, and which the `PwMap` does not record:
[`has_monotone_mod1_lift`](@ref) establishes continuity of the circle map at the branch
points, not differentiability of the lift across them.  A record of that, written where the
branches are built, is what would let ``\theta`` be zero by hypothesis instead of by an
inexact subtraction.
"""
function _dfly_circle_from_lift(D::PwMap)
    _assert_unit_circle_domain(D)
    if !has_monotone_mod1_lift(D)
        throw(ArgumentError(
            "this statement needs D to be the reduction mod 1 of a monotone map, and " *
            "has_monotone_mod1_lift(D) is false",
        ))
    end
    brs = branches(D)
    m = length(brs)

    lam = max_inverse_derivative(D)
    dist = max_distortion(D)
    abs(lam) < 1 || # these are intervals, so this is *not* equal to abs(lam) >= 1.
        throw(DomainError(lam, "the map is not expanding: no DFLY inequality"))

    λ_L = abs(inverse_derivative(brs[1].f, brs[1].X[1]))
    λ_R = abs(inverse_derivative(brs[end].f, brs[end].X[2]))
    θ = sum(
        abs(
            abs(inverse_derivative(brs[i].f, brs[i].X[2])) -
            abs(inverse_derivative(brs[i+1].f, brs[i+1].X[1])),
        ) for i = 1:m-1;
        init = interval(0),
    )
    closes = _same_circle_point(brs[1].Y[1], brs[end].Y[2])
    κ = θ + (closes ? abs(λ_L - λ_R) : λ_L + λ_R)

    # `max_inverse_derivative` maximises over the closed branches, so it bounds λ_L and
    # λ_R as well; the `max` only guards against its enclosure being looser than the two
    # endpoint evaluations, which would make A smaller than the λ of the lemma.
    λ = max(sup(lam), sup(λ_L), sup(λ_R))
    A = λ ⊕₊ (sup(κ) ⊘₊ 2.0)
    B = sup(dist) ⊕₊ sup(κ)
    return DFLYCoefficients(VarCircle, L1, A, B)
end

@doc raw"""
    _dfly_circle_branchwise(D::PwMap) -> DFLYCoefficients

The pair of the following lemma, which assumes no relation between the branches; it is what
`dfly(VarCircle, L1, D)` returns when [`has_monotone_mod1_lift`](@ref) fails, and also when
it holds but this pair has the smaller ``B/(1-A)``.

**Lemma.** Let ``T:[0,1]\to[0,1]`` have branches ``T_i\in C^2(\bar I_i)`` on
``I_i=(a_{i-1},a_i)``, ``0=a_0<\dots<a_m=1``, and put ``h_i=|I_i|``,
``\lambda_i=\sup_{\bar I_i}|1/T_i'|``, ``\mathrm{dist}_i=\sup_{\bar I_i}|T_i''/(T_i')^2|``,

```math
A_i = \begin{cases} 2\lambda_i + \mathrm{dist}_i\,h_i, & T(I_i) = (0,1),\\
2\lambda_i, & \text{otherwise,}\end{cases}
\qquad
B_i = \begin{cases} 2\,\mathrm{dist}_i, & T(I_i) = (0,1),\\
\mathrm{dist}_i + 2\lambda_i/h_i, & \text{otherwise.}\end{cases}
```

Then ``\mathrm{Var}_{S^1}(Lf) \le (\max_i A_i)\,\mathrm{Var}_{S^1}(f) +
(\max_i B_i)\,\|f\|_{L^1}`` for every ``f \in BV(S^1)``.

*Proof.*  Write ``Lf=\sum_i\psi_i`` with ``\psi_i=(f\circ g_i)|g_i'|`` on ``J_i=T(I_i)``,
extended by ``0``, and ``V_i=\mathrm{Var}_{I_i}(f)``.  On ``J_i``, the product inequality
``\mathrm{Var}_J(\phi\psi)\le\sup_J|\psi|\mathrm{Var}_J(\phi)+\int_J|\phi||\psi'|`` and the
change of variables ``y=T(x)`` give
``\mathrm{Var}_{J_i}(\psi_i)\le\lambda_iV_i+\mathrm{dist}_i\|f\|_{L^1(I_i)}``.

A point value of ``f`` on ``I_i`` is at most ``\inf_{I_i}|f| + V_i \le
\|f\|_{L^1(I_i)}/h_i + V_i``, the two end values together satisfy
``|f(a_{i-1}^+)| + |f(a_i^-)| \le 2\inf_{I_i}|f| + V_i \le 2\|f\|_{L^1(I_i)}/h_i + V_i`` (split
``I_i`` at a point where ``|f|`` is close to its infimum), and ``|f(a_i^-)-f(a_{i-1}^+)|\le V_i``.

If ``J_i`` is a proper arc, ``\mathrm{Var}_{S^1}(\psi_i)=\mathrm{Var}_{J_i}(\psi_i)
+|\psi_i(\text{left end})|+|\psi_i(\text{right end})|``, the two end terms being at most
``\lambda_i(|f(a_{i-1}^+)| + |f(a_i^-)|)``; this is the ``2\lambda_i`` and the
``\mathrm{dist}_i+2\lambda_i/h_i``.  If instead ``J_i=(0,1)``, so that ``J_i`` is the whole
circle, ``\mathrm{Var}_{S^1}(\psi_i)=\mathrm{Var}_{J_i}(\psi_i)+
|\psi_i(1^-)-\psi_i(0^+)|``, and with ``\delta_i=\mathrm{Var}_{J_i}(|g_i'|)
=\int_{I_i}|T''/(T')^2|\,dx \le \mathrm{dist}_i h_i`` that last jump is at most
``\lambda_i|f(a_i^-)-f(a_{i-1}^+)| + \delta_i\min(|f(a_i^-)|,|f(a_{i-1}^+)|)
\le \lambda_iV_i+\delta_iV_i+\delta_i\|f\|_{L^1(I_i)}/h_i``, where
``\delta_i/h_i\le\mathrm{dist}_i``; this is the ``2\lambda_i+\mathrm{dist}_ih_i`` and the
``2\,\mathrm{dist}_i``.  Summing over the branches, with
``\sum_iV_i\le\mathrm{Var}_{(0,1)}(f)\le\mathrm{Var}_{S^1}(f)`` and
``\sum_i\|f\|_{L^1(I_i)}=\|f\|_{L^1}``, gives the statement. ``\square``

On the beta shift this statement returns ``(2/\beta, 2/(\beta-2))``, ``A = 0.690151\ldots``, whose
``B/(1-A) = 7.18860\ldots`` is larger than the ``2.22738\ldots`` of the lift.  The other pair that
needs no hypothesis is the conversion of the interval one by
``\mathrm{Var}_{S^1}\le2\,\mathrm{Var}_{(0,1)}``, which doubles both constants, and neither
dominates the other: on the beta shift the doubling gives ``A=4/\beta=1.3803\ldots``, worse than
the ``2/\beta`` here, while for a map all of whose branches are onto the circle it gives
``(2\lambda, 2\,\mathrm{dist})`` and so beats this pair by the term ``\mathrm{dist}_ih_i`` in ``A``.  Only this one is
computed; the doubling is a line of arithmetic on `dfly(VarInterval, L1, D)` for a caller
who wants it.
"""
function _dfly_circle_branchwise(D::PwMap)
    _assert_unit_circle_domain(D)
    X = (interval(0), interval(1))
    A, B = 0.0, 0.0
    for br in branches(D)
        # the tolerance the rest of the package maximises with, as in `max_distortion`
        λ_i = branch_inverse_derivative(br, 1e-3)
        dist_i = bound_branch_distortion(br; tol = 1e-3)
        h_i = abs(br.X[2] - br.X[1])
        if is_full_branch(br, X)
            A_i = interval(2) * λ_i + dist_i * h_i
            B_i = interval(2) * dist_i
        else
            A_i = interval(2) * λ_i
            B_i = dist_i + interval(2) * λ_i / h_i
        end
        A = max(A, sup(A_i))
        B = max(B, sup(B_i))
    end
    return DFLYCoefficients(VarCircle, L1, A, B)
end

# W{1,1} → VarInterval bridge: the W^{1,1} seminorm is the total variation on the interval,
# so the constants are the same numbers and only the name of the norm changes.
# Accept both type and instance dispatch
_as_w11(c) = DFLYCoefficients(W{1,1}, L1, c.A, c.B)
dfly(::Type{W{1,1}}, N2::Type{L1}, D::PwMap) = _as_w11(dfly(VarInterval, L1, D))
dfly(::W{1,1}, N2::Type{L1}, D::PwMap) = _as_w11(dfly(VarInterval, L1, D))

using ProgressMeter

@doc raw"""
    dfly_inf_der(VarInterval, L1, D::PwMap, tol = 1e-3) -> DFLYCoefficients

The Lasota–Yorke pair for a map with an infinite derivative at some branch endpoints:
[GalatoloEtAl2023; Lemma 9.1](@cite) (the same estimate is in
[GalatoloNisoli2016; Appendix A.2](@cite)). For ``T`` with ``C^2`` branches on a partition ``\{P_k\}``, ``|T'| > 2``, and any set
``S`` outside which ``|T''/(T')^2| \le l``,
```math
\mathrm{Var}(Lf) \le A\,\mathrm{Var}(f) + \Bigl(\max_k\frac{2}{|P_k|} + l\Bigr)\|f\|_{L^1},\qquad
A = \frac12\int_S\Bigl|\frac{T''}{(T')^2}\Bigr| + \frac{2}{\inf|T'|} .
```
Here ``S`` is the union of the intervals ``[a, a + r/2^i]`` (or ``[a - r/2^i, a]``) at the endpoints
``a`` where the derivative is infinite, ``r`` the radius of the branch domain, and ``l`` is the
maximum of ``|T''/(T')^2|`` over the rest of every branch, enclosed by `maximise`; this is done for
``i = 3, \dots, 15`` and the pair with the least ``B/(1 - A)`` is returned.

**Hypotheses that are not checked.** Near each singular endpoint ``a``, on the interval of ``S``
between ``a`` and the cut point ``c``:

1. ``1/T'(x) \to 0`` as ``x \to a``;
2. ``1/T'`` is monotone.

Then ``\int_S|T''/(T')^2| = \int_S|(1/T')'| = |1/T'(c)|``, which is what the code adds, and
``\sup_S|1/T'| = |1/T'(c)|``, so the ``\inf|T'|`` of the lemma is taken outside ``S``, where it is
enclosed by `maximise`. Interval evaluation cannot check either near ``a``, where
``T''/(T')^2`` is unbounded. They hold for the one-dimensional Lorenz-like maps the routine is
written for.
"""
function dfly_inf_der(::Type{VarInterval}, ::Type{L1}, D::PwMap, tol = 1e-3)
    leftrightsingularity = Tuple{Bool,Bool}[]
    A = Inf
    B = Inf

    # for each branch, we check if the derivative is infinite at any of the endpoints:
    for br in branches(D)
        (left, right) = has_infinite_derivative_at_endpoints(br)

        push!(leftrightsingularity, (left, right))
    end
    est = Inf
    @showprogress enabled = SHOW_PROGRESS_BARS[] desc = "Computing infinite-derivative DFLY..." for i = 3:15
        val = 0.0
        val_summand = interval(0.0)
        l = 0.0

        for (j, br) in enumerate(branches(D))
            rad = radius(hull(br.X[1], br.X[2]))
            tol_i = rad / 2^(i + 1)
            left, right = leftrightsingularity[j]
            @debug "branch $j, left_singularity=$left, right_singularity=$right"
            f = inverse_derivative(br.f)
            g = distortion(br.f)
            left_endpoint = br.X[1]
            right_endpoint = br.X[2]
            if left
                left_endpoint += rad / 2^i
            end
            if right
                right_endpoint -= rad / 2^i
            end
            I = hull(left_endpoint, right_endpoint)
            val_br = 2 * maximise(x -> abs(f(x)), I, tol = tol_i)[1]
            @debug "maximise on $I: $val_br"
            val = max(val, sup(val_br))
            # l bounds |T''/T'^2| off S, on every branch (Lemma 9.1 needs it outside S, not
            # only at the cut points)
            # (a finer tolerance than for 1/T': near the cut g is steep and the enclosure of
            # the maximum at tol_i is three times the value on the Lorenz third iterate)
            l = max(l, sup(maximise(x -> abs(g(x)), I, tol = tol_i * 1e-4)[1]))

            if left
                # on [br.X[1], left_endpoint] =: [a, c], by hypotheses 1 and 2 of the
                # docstring (1/T'(a) = 0, 1/T' monotone), int_a^c |(1/T')'| = |1/T'(c)|
                val_summand += abs(f(left_endpoint) / 2)
                @debug "abs(f($left_endpoint)/2) = $val_summand"
            end
            if right
                # same, on [right_endpoint, br.X[2]]
                val_summand += abs(f(right_endpoint) / 2)
                @debug "abs(f($right_endpoint)/2) = $val_summand"
            end
        end
        val = val ⊕₊ sup(val_summand)
        @debug "i=$i, A=$val, B=$l"

        if val < 1.0 && l ⊘₊ (1.0 ⊖₋ val) < est
            est = l ⊘₊ (1.0 ⊖₋ val)
            A = val
            B = l
            @debug "improving on previous best"
        end
    end
    endpts = endpoints(D)
    min_width = minimum([endpts[i+1] - endpts[i] for i = 1:length(endpts)-1])

    return DFLYCoefficients(VarInterval, L1, A, B ⊕₊ sup(2 / min_width))
end
