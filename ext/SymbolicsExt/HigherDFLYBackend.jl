using Symbolics
using SymbolicUtils
using IntervalArithmetic
using TaylorSeries: Taylor1

# This file adds methods to the package's own `dfly` and `WeightedSobolev`; the bases built
# on a map, `Chebyshev(n, k, D)` and the Fourier ones, are in the basis files and call
# `WeightedSobolev(D, k)` from here.
import RigorousInvariantMeasures: dfly, WeightedSobolev, WeightedCk
using RigorousInvariantMeasures: Ck, Linf, VarInterval, dfly_triple, preimage, domain, NormKind

@doc raw"""
    SymbL(n, f)

A symbolic transfer operator applied to a symbolic function,
``(L_n f)(x) = \sum_{y\in T^{-1}(x)} f(y)/|T'(y)|^n``.
"""
struct SymbL
    n::Any
    f::Num
end

@doc raw"""
    Diff(P::SymbL, ∂, Dist)

The derivative of ``L_n g`` as a sum of two symbolic transfer operators,

```math
\frac{d}{dx} L_n g = L_{n+1}\, g' + n\, L_n\big(g\,(1/T')'\big),
```

where `∂` is the derivative in the variable ``y`` of the preimage and `Dist` stands for
``(1/T')'(y)``.  The identity is exact on increasing branches; on a decreasing branch the
first term carries a factor ``\operatorname{sgn} T' = -1``, which the ``L^1`` bounds of
[`dfly_coefficient_matrix`](@ref) do not see.  [ButterleyEtAl2021; (3.2)](@cite).
"""
Diff(P::SymbL, ∂::Differential, Dist) =
    [SymbL(P.n + 1, ∂(P.f)), SymbL(P.n, P.n * P.f * Dist)]

"""
    Diff(v::Vector{SymbL}, ∂, Dist)

The derivative of the sum of the operators in `v`, as the concatenation of the
derivatives of the summands.
"""
function Diff(v::Vector{SymbL}, ∂::Differential, Dist)
    w = SymbL[]
    for P in v
        append!(w, Diff(P, ∂, Dist))
    end
    return w
end

@doc raw"""
    compute_dfly_k_fi_DDi(k; start = 1)

The ``k``-th derivative of ``L_sf``, ``s = `` `start` ``\ge 0``, as a vector of symbolic
transfer operators ``L_n(\cdot)``, obtained by applying [`Diff`](@ref) ``k`` times to
``L_s f``; ``L = L_1`` is the transfer operator and ``L_0`` the operator of the measure of maximal
entropy.  In the output `f[i]` stands for ``f^{(i-1)}`` and `DD[m]` for ``(1/T')^{(m)}``, both
functions of the preimage ``y``.  For ``k = 0`` the output is the single `SymbL(start, f[1])`.
"""
function compute_dfly_k_fi_DDi(k::Int; start::Int = 1)
    @variables x
    @variables (f(x))[1:k+1]
    @variables Dist(x)
    @variables (DD(x))[1:k+1]

    ∂ = Differential(x)

    der_dict = Dict(
        [
            [Dist => DD[1]]
            [∂(f[i]) => f[i+1] for i = 1:k]
            [∂(DD[i]) => DD[i+1] for i = 1:k]
        ],
    )

    start >= 0 || throw(ArgumentError("start must be ≥ 0, got $start"))
    v = SymbL(start, f[1])
    for _ = 1:k
        v = Diff(v, ∂, Dist)
        for j = 1:length(v)
            temporary = expand_derivatives(v[j].f, true)
            temporary = substitute(temporary, der_dict)
            temporary = simplify(temporary; expand = true)
            v[j] = SymbL(v[j].n, temporary)
        end
    end
    return v
end

###############################################################################
# From the symbolic expansion to integer monomials
###############################################################################

# The summands of an expanded expression, as (coefficient, product) pairs.
function _summands(e)
    e = Symbolics.unwrap(e)
    if SymbolicUtils.isadd(e)
        iszero(e.coeff) ||
            error("compute_dfly_k_fi_DDi produced a constant summand $(e.coeff)")
        return [(c, t) for (t, c) in e.dict]
    end
    return [(1, e)]
end

# The factors of a product, as (coefficient, Dict(factor => exponent)).
function _factors(h)
    SymbolicUtils.ismul(h) && return (h.coeff, Dict(h.dict))
    SymbolicUtils.ispow(h) && return (1, Dict(h.base => h.exp))
    return (1, Dict(h => 1))
end

function _exact_int(c, what)
    (c isa Number && isinteger(c)) ||
        error("non-integer coefficient $c in $what of the Faà di Bruno expansion")
    return Int(c)
end

@doc raw"""
    dfly_monomials(j; start = 1) -> Vector{NamedTuple{(:n, :i, :coeff, :p)}}

The expansion of [`compute_dfly_k_fi_DDi`](@ref)`(j; start)` read as a list of monomials

```math
(L_sf)^{(j)} = \sum_t \mathrm{coeff}_t\, L_{n_t}\Big(f^{(i_t)} \prod_{m=1}^{j}
\big((1/T')^{(m)}\big)^{p_{t,m}}\Big),
```

with integer `coeff`, `n`, `i` and exponents `p` (a vector of length `j`).  Every factor of
every summand must be recognised as one `f[i]` to the first power or a power of one
`DD[m]`; anything else throws, so that a change in the output format of Symbolics cannot
drop a term in silence.
"""
function dfly_monomials(j::Int; start::Int = 1)
    @variables x
    @variables (f(x))[1:j+1]
    @variables (DD(x))[1:j+1]
    fs = [Symbolics.unwrap(s) for s in collect(f)]
    DDs = [Symbolics.unwrap(s) for s in collect(DD)]

    v = compute_dfly_k_fi_DDi(j; start = start)
    v isa SymbL && (v = [v])

    out = NamedTuple{(:n, :i, :coeff, :p),Tuple{Int,Int,Int,Vector{Int}}}[]
    for P in v
        # for start = 0 the second term of Diff carries the factor 0
        uf = Symbolics.unwrap(P.f)
        uf isa Number && iszero(uf) && continue
        for (c, h) in _summands(P.f)
            cf, dict = _factors(h)
            coeff = _exact_int(c, "a summand") * _exact_int(cf, "a product")
            i = -1
            p = zeros(Int, j)
            for (fac, e) in dict
                e = _exact_int(e, "an exponent")
                fi = findfirst(s -> isequal(s, fac), fs)
                mi = findfirst(s -> isequal(s, fac), DDs)
                if fi !== nothing
                    (i == -1 && e == 1) ||
                        error("summand $h of the expansion is not linear in f")
                    i = fi - 1
                elseif mi !== nothing
                    mi <= j || error("summand $h contains DD[$mi] beyond order $j")
                    p[mi] += e
                else
                    error("unrecognised factor $fac in summand $h of the expansion")
                end
            end
            i >= 0 || error("summand $h of the expansion contains no derivative of f")
            push!(out, (n = Int(P.n), i = i, coeff = coeff, p = p))
        end
    end
    return out
end

###############################################################################
# Certified enclosures of the derivatives of 1/T' over boxes
###############################################################################

@doc raw"""
    inverse_derivative_enclosures(D::PwMap, k; boxes = 1024)

Interval enclosures, over a cover of the domain of every branch by `boxes` boxes per
branch, of ``(1/T')^{(m)}/m!`` for ``m = 0, \dots, k``.  Returns a vector with one entry per
box, each a vector `h` with `h[m+1]` enclosing ``(1/T')^{(m)}(y)/m!`` for every ``y`` in
the box.

On a box ``X`` the branch is evaluated on the interval Taylor series ``X + t`` of order
``k+1``; the coefficient of ``t^r`` of the result encloses ``T^{(r)}(y)/r!`` for every
``y \in X``, since each coefficient is the interval evaluation of an algebraic expression
in ``y``.  The series of ``1/T'`` is formed from that of ``T'`` by the division recurrence
of TaylorSeries, again in interval arithmetic, so its coefficients enclose
``(1/T')^{(m)}(y)/m!`` for every ``y \in X``.  The boxes are
``X_1 + (X_2 - X_1)\,[\frac{b-1}{N}, \frac{b}{N}]`` for the endpoint enclosures
``X_1, X_2`` of the branch domain; consecutive boxes share a floating-point endpoint, so
their union covers the domain.

The branch functions must accept `Taylor1{Interval{Float64}}`; a branch whose derivatives
are given only through `@define_with_derivatives` is not supported.  Throws if an
enclosure of ``T'`` contains zero or is unbounded.
"""
function inverse_derivative_enclosures(D::PwMap, k::Int; boxes::Int = 1024)
    return reduce(vcat, _inverse_derivative_enclosures_by_branch(D, k; boxes = boxes))
end

# The enclosures of inverse_derivative_enclosures, grouped by branch: element b holds the boxes
# of branch b, in the same order.
function _inverse_derivative_enclosures_by_branch(D::PwMap, k::Int; boxes::Int = 1024)
    out = Vector{Vector{Vector{Interval{Float64}}}}()
    for br in branches(D)
        perbranch = Vector{Vector{Interval{Float64}}}()
        X1, X2 = br.X
        for b = 1:boxes
            X = X1 + (X2 - X1) * interval((b - 1) / boxes, b / boxes)
            push!(perbranch, _inverse_derivatives_on_box(br, X, k))
        end
        push!(out, perbranch)
    end
    return out
end

# Enclosures of (1/T')^{(m)}(y)/m!, m = 0..k, for every y in the box X of the branch br (see
# inverse_derivative_enclosures).
function _inverse_derivatives_on_box(br, X, k::Int)
    t = Taylor1([X, interval(1.0)], k + 1)
    y = br.f(t)
    dT = Taylor1([(r + 1) * y[r+1] for r = 0:k], k)
    (all(isbounded, dT.coeffs) && !in_interval(0, dT[0])) || error(
        "the enclosure $(dT[0]) of T' on the box $X contains zero or is unbounded",
    )
    h = 1 / dT
    return [h[m] for m = 0:k]
end

# The enclosure, on one box, of |coeff| * |Π_m ((1/T')^{(m)})^{p_m}| * |1/T'|^{n-1}.
function _monomial_on_box(h, n, coeff, p)
    v = interval(abs(coeff)) * abs(h[1])^(n - 1)
    for (m, e) in enumerate(p)
        e == 0 && continue
        v *= abs(interval(factorial(m)) * h[m+1])^e
    end
    return v
end

@doc raw"""
    distortion_vals(D::PwMap, k; boxes = 1024) -> Matrix{Float64}

Upper bounds `vals[i+1, n]` of

```math
\sup_y \big|(1/T')^{(i)}(y)\big|\, \big|1/T'(y)\big|^{n-1},
\qquad i = 0,\dots,k,\quad n = 1,\dots,k+1,
```

over all branches of `D`, the supremum taken jointly on each box of
[`inverse_derivative_enclosures`](@ref) rather than as a product of separate suprema.
Each entry is the upper endpoint of an interval enclosure.
"""
function distortion_vals(D::PwMap, k::Int; boxes::Int = 1024)
    H = inverse_derivative_enclosures(D, k; boxes = boxes)
    vals = zeros(k + 1, k + 1)
    for i = 0:k, n = 1:k+1
        p = zeros(Int, k)
        i >= 1 && (p[i] = 1)
        # for i = 0 the factor (1/T')^{(0)} = 1/T' is one more power of |1/T'|
        np = i == 0 ? n + 1 : n
        vals[i+1, n] = maximum(sup(_monomial_on_box(h, np, 1, p)) for h in H)
    end
    return vals
end

@doc raw"""
    dfly_coefficient_matrix(D::PwMap, k; boxes = 1024, start = 1) -> Matrix{Float64}

Upper bounds `C[j+1, i+1]` ``= c_{j,i}``, for ``0 \le i \le j \le k``, such that for every
``f \in W^{k,1}``

```math
\|(L_sf)^{(j)}\|_{L^1} \le \sum_{i=0}^{j} c_{j,i}\, \|f^{(i)}\|_{L^1},
```

where ``L_sf(x) = \sum_{T(y) = x}f(y)/|T'(y)|^s``, ``s = `` `start` ``\ge 0``, so that ``L_1`` is the
transfer operator of `D` and ``L_0`` that of the measure of maximal entropy; the entries with
``i > j`` are zero.  For ``s = 1``, ``c_{j,i} \ge \sup|P_{j,i}|`` with
``(Lf)^{(j)} = L(\sum_iP_{j,i}f^{(i)})``, which is the input `p` of
[`weighted_operator_constants`](@ref), [`lk_array`](@ref) and [`wk1_hk_constants`](@ref).

Statement and proof.  Let every branch of `D` be full and ``C^{k+1}`` with ``T' \ne 0``.
By [`dfly_monomials`](@ref), ``(Lf)^{(j)} = \sum_t \mathrm{coeff}_t L_{n_t}(f^{(i_t)}
M_t)`` with ``M_t = \prod_m ((1/T')^{(m)})^{p_{t,m}}``, up to a sign on decreasing
branches.  For each operator, changing variables on each branch,
``\|L_n g\|_{L^1} \le \int |g(y)|\,|T'(y)|^{1-n}\,dy``; hence

```math
\|(Lf)^{(j)}\|_{L^1} \le \sum_i \int |f^{(i)}(y)| \sum_{t:\,i_t = i}
|\mathrm{coeff}_t|\,|M_t(y)|\,|1/T'(y)|^{n_t-1}\,dy ,
```

and ``c_{j,i}`` is the supremum over ``y`` of the inner sum, bounded on each box of
[`inverse_derivative_enclosures`](@ref) by evaluating the sum on the box enclosures, and
then maximised over the boxes; for ``n = 0`` the factor ``|1/T'|^{-1} = |T'|`` is evaluated on the
box like the others.  The diagonal ``c_{j,j}`` bounds ``\sup |1/T'|^{j+s-1}``, and for ``s = 1``,
``c_{0,0} = 1``.  All arithmetic is interval arithmetic, and the entries are upper
endpoints.

Throws unless every branch is full: on a non-full branch ``Lf`` jumps at the image of an
endpoint and ``(Lf)^{(j)}`` is not a function.
"""
function dfly_coefficient_matrix(D::PwMap, k::Int; boxes::Int = 1024, start::Int = 1)
    is_full_branch(D) || throw(
        ArgumentError(
            "dfly_coefficient_matrix requires full branches: otherwise Lf jumps and " *
            "(Lf)^(j) is not in L1",
        ),
    )
    H = inverse_derivative_enclosures(D, k; boxes = boxes)
    C = zeros(k + 1, k + 1)
    for j = 0:k
        mons = dfly_monomials(j; start = start)
        for i = 0:j
            terms = [t for t in mons if t.i == i]
            isempty(terms) && continue
            C[j+1, i+1] = maximum(
                sup(sum(_monomial_on_box(h, t.n, t.coeff, t.p) for t in terms)) for h in H
            )
        end
    end
    return C
end

###############################################################################
# Weights of the strong norm and the constants (A, B)
###############################################################################

# The smallest weights a_1..a_k with a_k = 1 for which every row i >= 1 satisfies
# sum_{j>=i} a_j c_{j,i} <= A* a_i: a_i = sum_{j>i} a_j c_{j,i} / (A* - c_{i,i}), top down.
# Float64: the weights are a free choice, and (A, B) are recomputed for them in intervals.
function _dfly_weights(C::Matrix{Float64}, k::Int, Astar::Float64)
    a = zeros(k)
    a[k] = 1.0
    for i = k-1:-1:1
        a[i] = sum(a[j] * C[j+1, i+1] for j = i+1:k) / (Astar - C[i+1, i+1])
    end
    return a
end

# The target A*: A_target if given, after checking max_{i>=1} c_ii < A* < 1; otherwise the
# point of a Float64 grid in (max c_ii, 1) at which B(A*)/(1 - A*), in Float64, is least.
function _dfly_target(C::Matrix{Float64}, k::Int, A_target, grid::Int)
    cmax = maximum(C[i+1, i+1] for i = 1:k)
    if A_target === nothing
        Bover(As) = sum(_dfly_weights(C, k, As)[j] * C[j+1, 1] for j = 1:k) / (1 - As)
        cands = [cmax + (1 - cmax) * t / (grid + 1) for t = 1:grid]
        return cands[argmin(Bover.(cands))]
    end
    Astar = Float64(A_target)
    cmax < Astar < 1 ||
        throw(ArgumentError("A_target = $A_target must lie in (max_i c_ii, 1) = ($cmax, 1)"))
    return Astar
end

# Certified (A, B) for the weights a: the coefficient of ||f^(i)||_1 in ||Lf||_a is
# S_i = sum_{j>=i} a_j c_{j,i}; A = max_{i: a_i > 0} S_i / a_i, and a row with a_i = 0 must
# have S_i = 0. B = sum_{j>=1} a_j c_{j,0}.
function _dfly_AB(C::Matrix{Float64}, k::Int, a::Vector{Float64})
    A = 0.0
    for i = 1:k
        S = sum(interval(a[j]) * interval(C[j+1, i+1]) for j = i:k)
        if a[i] > 0
            A = max(A, sup(S / interval(a[i])))
        else
            sup(S) == 0 || error("the weight a_$i is zero but row $i of ||Lf||_a is not")
        end
    end
    B = sup(sum(interval(a[j]) * interval(C[j+1, 1]) for j = 1:k))
    return A, B
end

function _check_expanding(C::Matrix{Float64})
    C[2, 2] < 1 || error(
        "the map is not expanding: the bound on sup|1/T'| is $(C[2, 2]), not below 1",
    )
end

"""
    WeightedSobolev(D::PwMap, k; A_target = nothing, boxes = 1024, grid = 256)

The weighted seminorm whose weights `dfly(W{k,1}, L1, D; A_target)` would choose for `D`,
with the target ``A^*`` it was chosen for recorded as a label.  See
[`dfly`](@ref) for the weights and for the choice of ``A^*`` when `A_target` is omitted.
"""
function WeightedSobolev(
    D::PwMap,
    k::Integer;
    A_target = nothing,
    boxes::Int = 1024,
    grid::Int = 256,
)
    k >= 2 || throw(ArgumentError("WeightedSobolev(D, k) needs k ≥ 2, got $k"))
    C = dfly_coefficient_matrix(D, Int(k); boxes = boxes)
    _check_expanding(C)
    Astar = _dfly_target(C, Int(k), A_target, grid)
    return WeightedSobolev(k, _dfly_weights(C, Int(k), Astar); A_target = Astar)
end

###############################################################################
# dfly(W{k,1}, L1, PwMap)
###############################################################################

@doc raw"""
    dfly(::Type{W{k,1}}, ::Type{L1}, D::PwMap; A_target = nothing, weights = nothing,
         boxes = 1024, grid = 256) -> DFLYCoefficients

Constants ``(A, B)`` for ``k \ge 2`` with

```math
\|Lf\|_a \le A\,\|f\|_a + B\,\|f\|_{L^1}, \qquad
\|f\|_a = \sum_{j=1}^{k} a_j \|f^{(j)}\|_{L^1},\quad a_k = 1,
```

returned as `DFLYCoefficients(WeightedSobolev(k, a; A_target), L1, A, B)`.  The strong norm
is the weighted seminorm [`WeightedSobolev`](@ref), which carries the weights; it is
neither the seminorm ``\|f'\|_{L^1}`` that `dfly(W{1,1}, L1, D)` uses nor the unweighted
sum.

With ``c_{j,i}`` from [`dfly_coefficient_matrix`](@ref),
``\|Lf\|_a \le \sum_{i\ge 1} S_i \|f^{(i)}\|_{L^1} + B\|f\|_{L^1}`` with
``S_i = \sum_{j\ge i} a_j c_{j,i}`` and ``B = \sum_{j\ge 1} a_j c_{j,0}``, so the inequality
holds with ``A = \max_{i \ge 1} S_i/a_i`` (a row with ``a_i = 0`` must have ``S_i = 0``).
For a target ``A^*`` with ``\max_{i\ge1} c_{i,i} < A^* < 1`` the weights are

```math
a_k = 1, \qquad a_i = \frac{\sum_{j>i} a_j c_{j,i}}{A^* - c_{i,i}}, \quad i = k-1,\dots,1,
```

the smallest that give ``S_i \le A^* a_i`` for every ``i``; since every ``c_{j,i} \ge 0``,
each ``a_i`` and hence ``B`` is the least possible for that ``A^*``, and ``B`` decreases as
``A^*`` grows.  The weights are computed in `Float64`, as a free choice; ``A`` and ``B`` are
then recomputed for those exact weights in interval arithmetic, so the returned ``A`` may
exceed ``A^*`` by rounding.

`A_target` sets ``A^*``.  When it is not given, ``A^*`` is the point of a `grid` of
`Float64` values in ``(\max_{i\ge1} c_{i,i}, 1)`` at which ``B(A^*)/(1-A^*)``, evaluated in
`Float64`, is least; the certified constants are then computed at that point.

`weights` fixes the norm instead, either a vector ``(a_1,\dots,a_k)`` with ``a_k = 1`` or a
`WeightedSobolev`, and skips the choice of ``A^*``: ``A`` and ``B`` are certified for those
weights, so that a family of maps can share one norm.  It cannot be combined with
`A_target`.

Throws for ``l \ne 1``, unless the branches are full (see
[`dfly_coefficient_matrix`](@ref)), unless the bound on ``\sup|1/T'|`` is below 1, if
`A_target` is outside ``(\max_{i\ge1} c_{i,i}, 1)``, and if the certified ``A`` is not
below 1.

The expansion of ``(Lf)^{(j)}`` that gives ``c_{j,i}`` is [ButterleyEtAl2021; (3.2)](@cite) iterated
([`dfly_monomials`](@ref)); the weights and the constants are proved above.  An inequality of this
kind, for ``C^{n+1}`` expanding maps of the circle and with ``B`` not made explicit, is
[Liverani2003; (1.5)](@cite).
"""
function dfly(
    ::Type{W{k,l}},
    ::Type{L1},
    D::PwMap;
    A_target = nothing,
    weights = nothing,
    boxes::Int = 1024,
    grid::Int = 256,
) where {k,l}
    l == 1 || throw(ArgumentError("dfly(W{k,l}, L1, D) is implemented only for l = 1"))
    k >= 2 || throw(
        ArgumentError("dfly(W{$k,1}, L1, D) is not handled here; W{1,1} is in DFLY/BV.jl"),
    )
    (weights === nothing || A_target === nothing) ||
        throw(ArgumentError("give either A_target or weights, not both"))

    C = dfly_coefficient_matrix(D, k; boxes = boxes)
    _check_expanding(C)

    if weights === nothing
        Astar = _dfly_target(C, k, A_target, grid)
        norm = WeightedSobolev(k, _dfly_weights(C, k, Astar); A_target = Astar)
    else
        norm = weights isa WeightedSobolev ? weights : WeightedSobolev(k, weights)
        norm.k == k ||
            throw(ArgumentError("the weights are for k = $(norm.k), not for k = $k"))
    end

    A, B = _dfly_AB(C, k, norm.a)
    A < 1 || error("dfly(W{$k,1}, L1, D): the certified A = $A is not below 1")
    return DFLYCoefficients(norm, L1, A, B)
end

"""
    dfly(norm::WeightedSobolev, ::Type{L1}, D::PwMap; boxes = 1024)

`dfly(W{k,1}, L1, D; weights = norm)`: the constants for `D` in the given weighted
seminorm, which is what a basis carrying that norm asks for.
"""
dfly(norm::WeightedSobolev, ::Type{L1}, D::PwMap; boxes::Int = 1024) =
    dfly(W{norm.k,1}, L1, D; weights = norm, boxes = boxes)

###############################################################################
# Uniform triples in C^k: ‖Lⁿf‖_{C^k} ≤ C Aⁿ ‖f‖_{C^k} + B ‖f‖_aux for every n
###############################################################################

@doc raw"""
    distortion_polynomials(k) -> Vector{Num}

!!! warning "Experimental"
    The norms ``C^k`` and weighted ``C^k`` and their Lasota-Yorke inequalities are not published:
    the statements and proofs are in these docstrings and in the coarse-fine notes
    (CoarseDenseFineSparse, `sections/resolvent.tex`), checked by Isaia Nisoli on 2026-11-30 but
    not refereed. For ``k = 1`` the uniform triple is [BahsounEtAl2018; Proposition B.4](@cite).

The polynomials ``P_r = (u\,\partial_y)^{r-1}u'``, ``r = 1, …, k``, in `U[i]` ``= u^{(i-1)}``,
``u = 1/T'``. For a one-step inverse branch ``φ`` and ``y = φ(x)``, ``dy/dx = \pm u(y)`` and
``\log|φ'(x)| = \log|u(y)|``, so ``(\log|φ'|)^{(r)}(x) = \pm P_r(y)``: ``d/dx`` of a function
of ``y`` is ``u\,\partial_y`` of it, up to the sign of the branch, and
``\partial_x\log|u(y)| = (u'/u)\,u = u'``. The recursion is
``P_{r+1} = u\sum_i (\partial P_r/\partial U_i)\,U_{i+1}``.
"""
function distortion_polynomials(k::Int)
    @variables U[1:k+1]
    Us = collect(U)
    P = Vector{Num}(undef, k)
    P[1] = Us[2]
    for r = 1:k-1
        dP = sum(Symbolics.derivative(P[r], Us[i]) * Us[i+1] for i = 1:k)
        P[r+1] = expand(Us[1] * dP)
    end
    return P, Us
end

# e_r ≥ sup |P_r| over the domain, and λ ≥ sup |u|, from the box enclosures of the
# derivatives of u = 1/T' (inverse_derivative_enclosures), in interval arithmetic.
function _distortion_bounds(D::PwMap, k::Int; boxes::Int)
    P, Us = distortion_polynomials(k)
    fs = [Symbolics.build_function(P[r], Us; expression = Val{false}) for r = 1:k]
    e = zeros(k)
    λ = 0.0
    for h in inverse_derivative_enclosures(D, k; boxes = boxes)
        vals = [interval(factorial(m)) * h[m+1] for m = 0:k]
        λ = max(λ, sup(abs(vals[1])))
        for r = 1:k
            e[r] = max(e[r], sup(abs(fs[r](vals))))
        end
    end
    return e, λ
end

# Partial Bell polynomials B_{n,j}(x_1, …, x_{n-j+1}) for 0 ≤ j ≤ n ≤ N, by the recurrence
# B_{n,j} = Σ_{i=1}^{n-j+1} C(n-1, i-1) x_i B_{n-i,j-1}, B_{0,0} = 1; x a vector of intervals.
function _partial_bell_table(x::Vector{<:Interval}, N::Int)
    Bt = fill(interval(0.0), N + 1, N + 1)
    Bt[1, 1] = interval(1.0)
    for n = 1:N, j = 1:n
        acc = interval(0.0)
        for i = 1:(n-j+1)
            acc += interval(binomial(n - 1, i - 1)) * x[i] * Bt[n-i+1, j]
        end
        Bt[n+1, j+1] = acc
    end
    return Bt
end

@doc raw"""
    uniform_distortion_constants(D::PwMap, k; boxes = 1024) -> NamedTuple

!!! warning "Experimental"
    The norms ``C^k`` and weighted ``C^k`` and their Lasota-Yorke inequalities are not published:
    the statements and proofs are in these docstrings and in the coarse-fine notes
    (CoarseDenseFineSparse, `sections/resolvent.tex`), checked by Isaia Nisoli on 2026-11-30 but
    not refereed. For ``k = 1`` the uniform triple is [BahsounEtAl2018; Proposition B.4](@cite).

The constants of the uniform triples in ``C^k``: ``λ \ge \sup|1/T'|``, the bounds ``e_r`` of
[`distortion_polynomials`](@ref), ``E_m``, ``K_{j,r}`` and ``M``.

Lemma (uniform distortion; checked by Isaia on 2026-11-30). Let the branches of `D` be full
and ``C^{k+1}``, ``λ < 1``. For every inverse branch ``ψ`` of ``T^n``, ``n \ge 1``, and
``m \le k``, ``\sup|(\log|ψ'|)^{(m)}| \le E_m``, where

```math
E_m := \sum_{r=1}^{m} e_r\,\frac{B_{m,r}(1, Y_1(E), …, Y_{m-r}(E))}{1 - λ^r},
```

``Y_s`` the complete and ``B_{m,r}`` the partial Bell polynomials (coefficients ``\ge 0``),
``Y_s(E) = Y_s(E_1, …, E_s)``. Proof: ``\log|ψ'| = \sum_{j<n}\log|φ_j'|∘χ_j`` with ``φ_j`` an
inverse branch of ``T`` and ``χ_j`` one of ``T^j``, ``|χ_j'| \le λ^j``; by Faà di Bruno and
``χ^{(s)} = χ'\,Y_{s-1}(\log|χ'|', …)``, with ``B_{m,r}`` homogeneous of degree ``r``,
``|(\log|φ_j'|∘χ_j)^{(m)}| \le \sum_r e_rλ^{jr}B_{m,r}(1, Y(E))`` by induction on ``m``, and
the sum over ``j`` is bounded by the geometric series. For ``m = 1``,
``E_1 = \sup|T''/T'^2|/(1 - λ)``, [BahsounEtAl2018; Lemma B.1](@cite).

Then, with ``K_{j,r} := \sum_{q=r}^{j}\binom jq Y_{j-q}(E)\,B_{q,r}(1, Y_1(E), …)`` and
``M \ge \sup_n\|L^n1\|_\infty``,
``\|(L^nf)^{(j)}\|_\infty \le M\sum_{r=0}^{j}λ^{nr}K_{j,r}\|f^{(r)}\|_\infty``
(Leibniz and Faà di Bruno on ``L^nf = \sum_ψ f∘ψ\,|ψ'|``, ``|ψ'|^{(s)} = |ψ'|Y_s``,
``|ψ'| \le λ^n``, ``\sum_ψ|ψ'| = L^n1``). ``M = 1 + B_V/(1 - λ_V)`` from the pair
``(λ_V, B_V)`` of `dfly(VarInterval, L1, D)`: ``\mathrm{Var}(L^n1) \le B_V/(1 - λ_V)`` and
``\int L^n1 = 1`` [BahsounEtAl2018; Lemma B.3](@cite). All constants are upper bounds computed in
interval arithmetic.
"""
function uniform_distortion_constants(D::PwMap, k::Int; boxes::Int = 1024)
    k >= 1 || throw(ArgumentError("k must be ≥ 1, got $k"))
    is_full_branch(D) ||
        throw(ArgumentError("the uniform C^k triples need full branches"))
    e, λ = _distortion_bounds(D, k; boxes = boxes)
    λ < 1 || error("the map is not expanding: sup|1/T'| ≤ $λ is not below 1")
    λi = interval(λ)

    # E_1..E_k by the recursion in m; Y_s(E) from the partial Bell table of E
    E = Interval{Float64}[]
    Y = [interval(1.0)]                         # Y[s+1] = Y_s(E_1..E_s)
    for m = 1:k
        x = vcat(interval(1.0), Y[2:end])        # (1, Y_1, …, Y_{m-1})
        x = vcat(x, fill(interval(0.0), max(0, m - length(x))))
        Bt = _partial_bell_table(x, m)
        Em = sum(interval(e[r]) * Bt[m+1, r+1] / (1 - λi^r) for r = 1:m)
        push!(E, interval(sup(Em)))
        BE = _partial_bell_table(vcat(E, fill(interval(0.0), 1)), m)
        push!(Y, sum(BE[m+1, j+1] for j = 0:m))
    end

    x = vcat(interval(1.0), Y[2:end])
    Bt = _partial_bell_table(x, k)
    K = zeros(k + 1, k + 1)
    for j = 0:k, r = 0:j
        K[j+1, r+1] = sup(sum(interval(binomial(j, q)) * Y[j-q+1] * Bt[q+1, r+1] for q = r:j))
    end

    bv = dfly(VarInterval, L1, D)
    λV, BV = Float64(bv.A), Float64(bv.B)
    λV < 1 || error("the BV pair of the map has λ_V = $λV ≥ 1")
    M = sup(1 + interval(BV) / (1 - interval(λV)))
    return (; λ, e, E = sup.(E), K, M, λV, BV)
end

@doc raw"""
    dfly(::Type{Ck{k}}, ::Type{Ck{k-1}}, D::PwMap; boxes = 1024) -> DFLYCoefficients

!!! warning "Experimental"
    The norms ``C^k`` and weighted ``C^k`` and their Lasota-Yorke inequalities are not published:
    the statements and proofs are in these docstrings and in the coarse-fine notes
    (CoarseDenseFineSparse, `sections/resolvent.tex`), checked by Isaia Nisoli on 2026-11-30 but
    not refereed. For ``k = 1`` the uniform triple is [BahsounEtAl2018; Proposition B.4](@cite).

The uniform triple ``\|L^nf\|_{C^k} \le Mλ^{kn}\|f\|_{C^k} + B_k\|f\|_{C^{k-1}}`` for every
``n \ge 1``, ``B_k = M\max_{r<k}\sum_{j=r}^{k}K_{j,r}``, as [`dfly_triple`](@ref)
`(Ck{k}, Ck{k-1}, M, λ^k, B_k)`; the constants and the proof are those of
[`uniform_distortion_constants`](@ref): summing the bound on ``(L^nf)^{(j)}`` over
``j \le k``, the term ``r = k`` is ``Mλ^{kn}\|f^{(k)}\|_\infty`` (``K_{k,k} = 1``) and for
``r < k`` ``λ^{nr} \le 1``. For ``k = 1`` it is [BahsounEtAl2018; Proposition B.4](@cite),
``\|L^nf\|_{C^1} \le Mλ^n\|f\|_{C^1} + M(1 + E_1)\|f\|_\infty``.
"""
function dfly(::Type{Ck{k}}, ::Type{Ck{l}}, D::PwMap; boxes::Int = 1024) where {k,l}
    l == k - 1 || throw(ArgumentError("dfly(Ck{$k}, Ck{$l}, D): the weak norm is Ck{$(k-1)}"))
    c = uniform_distortion_constants(D, k; boxes = boxes)
    K, M = c.K, interval(c.M)
    Bk = maximum(sup(M * sum(interval(K[j+1, r+1]) for j = r:k)) for r = 0:k-1)
    A = sup(interval(c.λ)^k)
    return dfly_triple(Ck{k}, Ck{k - 1}, c.M, A, Bk)
end

@doc raw"""
    dfly(::Type{Ck{k}}, ::Type{L1}, D::PwMap; boxes = 1024) -> DFLYCoefficients

!!! warning "Experimental"
    The norms ``C^k`` and weighted ``C^k`` and their Lasota-Yorke inequalities are not published:
    the statements and proofs are in these docstrings and in the coarse-fine notes
    (CoarseDenseFineSparse, `sections/resolvent.tex`), checked by Isaia Nisoli on 2026-11-30 but
    not refereed. For ``k = 1`` the uniform triple is [BahsounEtAl2018; Proposition B.4](@cite).

The uniform triple with the ``L^1`` norm in the second term, ``k \ge 1``:

```math
\|L^nf\|_{C^k} \le C\,A^n\|f\|_{C^k} + B\|f\|_{L^1},\qquad A = \max(λ, λ_V),
```

``C = \max_{r\ge1}c_r`` with ``c_1 = M\sum_jK_{j,1} + \sum_jK_{j,0}``,
``c_r = M\sum_jK_{j,r}`` for ``r \ge 2``, and ``B = M\sum_jK_{j,0}``. Proof: in the bound of
[`uniform_distortion_constants`](@ref) the terms with ``r = 0`` are
``K_{j,0}L^n|f|(x)``, and ``\|L^ng\|_\infty \le \mathrm{Var}(L^ng) + \|g\|_{L^1} \le
λ_V^n\mathrm{Var}(g) + M\|g\|_{L^1}`` for ``g = |f|``, with ``\mathrm{Var}|f| \le \|f'\|_\infty``
(the step of [GalatoloEtAl2023; Theorem 7.2](@cite) for the iterates); the other terms carry
``λ^{nr} \le A^n``, ``r \ge 1``.
"""
function dfly(::Type{Ck{k}}, ::Type{L1}, D::PwMap; boxes::Int = 1024) where {k}
    k >= 1 || throw(ArgumentError("dfly(Ck{$k}, L1, D) needs k ≥ 1"))
    c = uniform_distortion_constants(D, k; boxes = boxes)
    K, M = c.K, interval(c.M)
    colsum(r) = sum(interval(K[j+1, r+1]) for j = r:k)
    cr = [sup(r == 1 ? M * colsum(1) + colsum(0) : M * colsum(r)) for r = 1:k]
    C = maximum(cr)
    B = sup(M * colsum(0))
    A = max(c.λ, c.λV)
    return dfly_triple(Ck{k}, L1, C, A, B)
end

@doc raw"""
    dfly(::Type{Ck{k}}, ::Type{Linf}, D::PwMap; boxes = 1024) -> DFLYCoefficients

!!! warning "Experimental"
    The norms ``C^k`` and weighted ``C^k`` and their Lasota-Yorke inequalities are not published:
    the statements and proofs are in these docstrings and in the coarse-fine notes
    (CoarseDenseFineSparse, `sections/resolvent.tex`), checked by Isaia Nisoli on 2026-11-30 but
    not refereed. For ``k = 1`` the uniform triple is [BahsounEtAl2018; Proposition B.4](@cite).

The uniform triple with the sup norm in the second term, ``k \ge 1``:
``\|L^nf\|_{C^k} \le C\,λ^n\|f\|_{C^k} + B\|f\|_\infty``, with ``C = M\max_{r\ge1}\sum_jK_{j,r}``
and ``B = M\sum_jK_{j,0}``: in the bound of [`uniform_distortion_constants`](@ref) the terms
``r \ge 1`` carry ``λ^{nr} \le λ^n``, and the terms ``r = 0`` are ``MK_{j,0}\|f\|_\infty``.
For ``k = 1`` it coincides with `dfly(Ck{1}, Ck{0}, D)`.
"""
function dfly(::Type{Ck{k}}, ::Type{Linf}, D::PwMap; boxes::Int = 1024) where {k}
    k >= 1 || throw(ArgumentError("dfly(Ck{$k}, Linf, D) needs k ≥ 1"))
    c = uniform_distortion_constants(D, k; boxes = boxes)
    K, M = c.K, interval(c.M)
    colsum(r) = sum(interval(K[j+1, r+1]) for j = r:k)
    C = maximum(sup(M * colsum(r)) for r = 1:k)
    B = sup(M * colsum(0))
    return dfly_triple(Ck{k}, Linf, C, c.λ, B)
end

###############################################################################
# Weighted C^k: the one-step pair and the uniform triple
###############################################################################

@doc raw"""
    sup_dfly_coefficient_matrix(D::PwMap, k; boxes = 1024, ϵ = 1e-14, max_iter = 100)

!!! warning "Experimental"
    The norms ``C^k`` and weighted ``C^k`` and their Lasota-Yorke inequalities are not published:
    the statements and proofs are in these docstrings and in the coarse-fine notes
    (CoarseDenseFineSparse, `sections/resolvent.tex`), checked by Isaia Nisoli on 2026-11-30 but
    not refereed. For ``k = 1`` the uniform triple is [BahsounEtAl2018; Proposition B.4](@cite).

Upper bounds `C[j+1, i+1]` ``= c^\infty_{j,i}``, ``0 \le i \le j \le k``, with
``\|(Lf)^{(j)}\|_\infty \le \sum_{i\le j}c^\infty_{j,i}\|f^{(i)}\|_\infty`` for ``f \in C^k``.

Statement and proof.  Let every branch be full and ``C^{k+1}``, ``T' \ne 0``. By
[`dfly_monomials`](@ref), ``(Lf)^{(j)}(x) = \sum_b\sum_t \pm\mathrm{coeff}_t\,|1/T'(y_b)|^{n_t}
f^{(i_t)}(y_b)M_t(y_b)``, ``y_b`` the preimage of ``x`` in the branch ``b``, so
``|(Lf)^{(j)}(x)| \le \sum_i\|f^{(i)}\|_\infty\sum_b\sum_{t:\,i_t=i}|\mathrm{coeff}_t||M_t(y_b)|
|1/T'(y_b)|^{n_t}`` (the power ``n_t``: no change of variables, unlike the ``L^1`` matrix).
The domain is covered by `boxes` boxes ``X``; for each, the preimages ``T_b^{-1}(X)`` are
enclosed by `preimage`, the derivatives of ``1/T'`` on them by the interval Taylor series of
the branch, and the sum over ``b`` is evaluated in interval arithmetic and maximised over
``X``. The entries are upper endpoints. Throws unless every branch is full.
"""
function sup_dfly_coefficient_matrix(D::PwMap, k::Int; boxes::Int = 1024, ϵ = 1e-14,
                                     max_iter = 100)
    is_full_branch(D) || throw(ArgumentError(
        "sup_dfly_coefficient_matrix requires full branches: otherwise (Lf)^(j) jumps"))
    mons = [dfly_monomials(j) for j = 0:k]
    C = zeros(k + 1, k + 1)
    lo, hi = inf(interval(domain(D)[1])), sup(interval(domain(D)[end]))
    for l = 1:boxes
        Xx = interval(lo) + (interval(hi) - interval(lo)) * interval((l - 1) / boxes, l / boxes)
        Hs = [_inverse_derivatives_on_box(br, preimage(Xx, br; ϵ, max_iter), k)
              for br in branches(D)]
        for j = 0:k, i = 0:j
            terms = [t for t in mons[j+1] if t.i == i]
            isempty(terms) && continue
            v = sum(sum(_monomial_on_box(h, t.n + 1, t.coeff, t.p) for t in terms) for h in Hs)
            C[j+1, i+1] = max(C[j+1, i+1], sup(v))
        end
    end
    return C
end

# The one-step matrix for the weighted C^k pair with the given second norm: the sup matrix
# for Linf; for L1, the GMNP step on the column i = 0: the terms with f itself are
# L_n(f M_t) ≤ c_{j,0}·L|f| with c the L¹ matrix, and ‖L|f|‖_∞ ≤ λ_V‖f'‖_∞ + (B_V + 1)‖f‖₁,
# so column 1 gains λ_V c_{j,0} and column 0 becomes (B_V + 1) c_{j,0}.
function _weighted_ck_matrix(D::PwMap, k::Int, aux; boxes::Int)
    Cs = sup_dfly_coefficient_matrix(D, k; boxes = boxes)
    aux === Linf && return Cs
    aux === L1 || throw(ArgumentError("the second norm must be Linf or L1, got $aux"))
    C1m = dfly_coefficient_matrix(D, k; boxes = boxes)
    bv = dfly(VarInterval, L1, D)
    λV, BV = interval(Float64(bv.A)), interval(Float64(bv.B))
    Ct = copy(Cs)
    for j = 1:k
        Ct[j+1, 2] = sup(interval(Cs[j+1, 2]) + λV * interval(C1m[j+1, 1]))
        Ct[j+1, 1] = sup((BV + 1) * interval(C1m[j+1, 1]))
    end
    return Ct
end

"""
    WeightedCk(D::PwMap, k; aux = Linf, uniform = false, A_target = nothing, theta = 2.0,
               boxes = 1024, grid = 256)

!!! warning "Experimental"
    The norms ``C^k`` and weighted ``C^k`` and their Lasota-Yorke inequalities are not published:
    the statements and proofs are in these docstrings and in the coarse-fine notes
    (CoarseDenseFineSparse, `sections/resolvent.tex`), checked by Isaia Nisoli on 2026-11-30 but
    not refereed. For ``k = 1`` the uniform triple is [BahsounEtAl2018; Proposition B.4](@cite).

The weights `dfly(norm, aux, D)` would use: for the one-step pair (`uniform = false`) those of
`WeightedSobolev(D, k)` applied to the matrix of the weighted ``C^k`` pair (see
[`dfly`](@ref)`(::WeightedCk, …)`), for a target ``A^*`` (`A_target`, or the grid choice);
for the uniform triple (`uniform = true`) the weights for `theta` described there.
"""
function WeightedCk(D::PwMap, k::Integer; aux = Linf, uniform::Bool = false,
                    A_target = nothing, theta::Real = 2.0, boxes::Int = 1024, grid::Int = 256)
    k >= 1 || throw(ArgumentError("WeightedCk(D, k) needs k ≥ 1, got $k"))
    if uniform
        c = uniform_distortion_constants(D, Int(k); boxes = boxes)
        return WeightedCk(k, _uniform_weights(c.K, Int(k), Float64(theta));
                          A_target = Float64(theta))
    end
    C = _weighted_ck_matrix(D, Int(k), aux; boxes = boxes)
    _check_one_step_diagonal(C, Int(k), aux)
    Astar = _dfly_target(C, Int(k), A_target, grid)
    return WeightedCk(k, _dfly_weights(C, Int(k), Astar); A_target = Astar)
end

# A weighted one-step pair needs every diagonal entry c_{i,i}, i ≥ 1, below 1: the weights
# cannot lower them.
function _check_one_step_diagonal(C::Matrix{Float64}, k::Int, aux)
    d = [C[i+1, i+1] for i = 1:k]
    maximum(d) < 1 || error(
        "no one-step weighted C^$k pair with second norm $aux: the diagonal entries $d are " *
        "not all below 1; use uniform = true, or the iterates")
end

# Weights for the uniform triple: a_k = 1, a_r = Σ_{j>r} a_j K_{j,r}/(θ - 1), so that
# S_r = Σ_{j≥r} a_j K_{j,r} ≤ θ a_r (K_{r,r} = 1), θ > 1. Float64, a free choice.
function _uniform_weights(K::Matrix{Float64}, k::Int, θ::Float64)
    θ > 1 || throw(ArgumentError("theta must be > 1, got $θ"))
    a = zeros(k)
    a[k] = 1.0
    for r = k-1:-1:1
        a[r] = sum(a[j] * K[j+1, r+1] for j = r+1:k) / (θ - 1)
    end
    return a
end

@doc raw"""
    dfly(norm::WeightedCk, aux, D::PwMap; uniform = false, boxes = 1024) -> DFLYCoefficients

!!! warning "Experimental"
    The norms ``C^k`` and weighted ``C^k`` and their Lasota-Yorke inequalities are not published:
    the statements and proofs are in these docstrings and in the coarse-fine notes
    (CoarseDenseFineSparse, `sections/resolvent.tex`), checked by Isaia Nisoli on 2026-11-30 but
    not refereed. For ``k = 1`` the uniform triple is [BahsounEtAl2018; Proposition B.4](@cite).

For ``\|f\|_a = \sum_{j=1}^ka_j\|f^{(j)}\|_\infty`` and `aux` `Linf` or `L1`.

`uniform = false`: the one-step pair ``\|Lf\|_a \le A\|f\|_a + B\|f\|_{\mathrm{aux}}``, from
the matrix ``c_{j,i}`` of [`sup_dfly_coefficient_matrix`](@ref) (for `L1` with the GMNP step:
the terms with ``f`` itself are ``L_n(fM_t) = L(fM_t|1/T'|^{n-1})``, bounded by
``c^{L^1}_{j,0}\,L|f|``, and ``\|L|f|\|_\infty \le \mathrm{Var}(L|f|) + \|f\|_{L^1} \le
λ_V\|f'\|_\infty + (B_V + 1)\|f\|_{L^1}`` with the pair of `dfly(VarInterval, L1, D)`,
[GalatoloEtAl2023; Theorem 7.2](@cite)), exactly as `dfly(W{k,1}, L1, D)` from its matrix:
``A = \max_{i\ge1}S_i/a_i``, ``S_i = \sum_{j\ge i}a_jc_{j,i}``, ``B = \sum_{j\ge1}a_jc_{j,0}``.

`uniform = true`: the triple ``\|L^nf\|_a \le C\,A^n\|f\|_a + B\|f\|_{\mathrm{aux}}`` for every
``n``, from the bound of [`uniform_distortion_constants`](@ref) weighted by ``a``:
``\sum_ja_j\|(L^nf)^{(j)}\|_\infty \le M\sum_r λ^{nr}S_r\|f^{(r)}\|_\infty``,
``S_r = \sum_{j\ge\max(r,1)}a_jK_{j,r}``. For `Linf`, ``A = λ``, ``C = M\max_{r\ge1}S_r/a_r``,
``B = MS_0``; for `L1`, the terms ``r = 0`` are ``S_0L^n|f|`` with
``\|L^n|f|\|_\infty \le λ_V^n\|f'\|_\infty + M\|f\|_{L^1}``, so ``A = \max(λ, λ_V)``,
``C = \max\{(MS_1 + S_0)/a_1, \max_{r\ge2}MS_r/a_r\}``, ``B = MS_0``. A weight ``a_r = 0``
needs ``S_r = 0``.
"""
function dfly(norm::WeightedCk, aux::Type{<:NormKind}, D::PwMap; uniform::Bool = false,
              boxes::Int = 1024)
    k = norm.k
    a = norm.a
    if !uniform
        C = _weighted_ck_matrix(D, k, aux; boxes = boxes)
        _check_one_step_diagonal(C, k, aux)
        A, B = _dfly_AB(C, k, a)
        A < 1 || error("dfly(WeightedCk, $aux, D): the certified A = $A is not below 1")
        return DFLYCoefficients(norm, aux, A, B)
    end
    (aux === Linf || aux === L1) ||
        throw(ArgumentError("the second norm must be Linf or L1, got $aux"))
    c = uniform_distortion_constants(D, k; boxes = boxes)
    K, M = c.K, interval(c.M)
    S(r) = sum(interval(a[j]) * interval(K[j+1, r+1]) for j = max(r, 1):k)
    ratio(r, num) = a[r] > 0 ? sup(num / interval(a[r])) :
                    (sup(num) == 0 ? 0.0 : error("the weight a_$r is zero but S_$r is not"))
    if aux === Linf
        Cc = maximum(ratio(r, M * S(r)) for r = 1:k)
        A = c.λ
    else
        Cc = max(ratio(1, M * S(1) + S(0)),
                 k >= 2 ? maximum(ratio(r, M * S(r)) for r = 2:k) : 0.0)
        A = max(c.λ, c.λV)
    end
    B = sup(M * S(0))
    return dfly_triple(norm, aux, max(Cc, 1.0), A, B)
end

@doc raw"""
    dfly(norm::WeightedCk, ::Type{Ck{l}}, D::PwMap; uniform = false, boxes = 1024)

!!! warning "Experimental"
    The norms ``C^k`` and weighted ``C^k`` and their Lasota-Yorke inequalities are not published:
    the statements and proofs are in these docstrings and in the coarse-fine notes
    (CoarseDenseFineSparse, `sections/resolvent.tex`), checked by Isaia Nisoli on 2026-11-30 but
    not refereed. For ``k = 1`` the uniform triple is [BahsounEtAl2018; Proposition B.4](@cite).

The weighted ``C^k`` seminorm ``\|f\|_a = \sum_{j=1}^ka_j\|f^{(j)}\|_\infty`` (``a_k = 1``) with
``\|f\|_{C^{k-1}}`` in the second term, ``l = k - 1``. With ``S_i = \sum_{j\ge\max(i,1)}a_jc_{j,i}``
the terms ``i < k`` all go into the second norm, since ``\|f^{(i)}\|_\infty \le
\|f\|_{C^{k-1}}``, and only ``i = k`` stays in the first, with ``\|f^{(k)}\|_\infty \le
\|f\|_a``:

- `uniform = false`, one step, ``c`` the matrix of [`sup_dfly_coefficient_matrix`](@ref):
  ``A = c_{k,k}``, ``B = \max_{i<k}S_i``; an error is thrown if ``A \ge 1``;
- `uniform = true`, every ``n``, ``c = K`` of [`uniform_distortion_constants`](@ref) times
  ``M``: the triple ``(M, λ^k, M\max_{r<k}S_r)`` (``K_{k,k} = 1``; ``λ^{nr} \le 1``, ``r < k``).

The weights enter only ``B`` here, and ``B`` is least for ``a = (0, …, 0, 1)``, the seminorm
``\|f^{(k)}\|_\infty``.
"""
function dfly(norm::WeightedCk, ::Type{Ck{l}}, D::PwMap; uniform::Bool = false,
              boxes::Int = 1024) where {l}
    k = norm.k
    l == k - 1 || throw(ArgumentError("the second norm of WeightedCk($k, …) is Ck{$(k-1)}"))
    a = norm.a
    if uniform
        c = uniform_distortion_constants(D, k; boxes = boxes)
        K, M = c.K, interval(c.M)
        S(r) = sum(interval(a[j]) * interval(K[j+1, r+1]) for j = max(r, 1):k)
        B = maximum(sup(M * S(r)) for r = 0:k-1)
        return dfly_triple(norm, Ck{k - 1}, c.M, sup(interval(c.λ)^k), B)
    end
    C = sup_dfly_coefficient_matrix(D, k; boxes = boxes)
    A = C[k+1, k+1]
    A < 1 || error("dfly(WeightedCk, Ck{$(k-1)}, D): c_{k,k} = $A is not below 1")
    S1(i) = sum(interval(a[j]) * interval(C[j+1, i+1]) for j = max(i, 1):k)
    B = maximum(sup(S1(i)) for i = 0:k-1)
    return DFLYCoefficients(norm, Ck{k - 1}, A, B)
end
