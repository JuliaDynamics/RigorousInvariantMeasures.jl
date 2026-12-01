
## the function branches is after the module

using ..RigorousInvariantMeasures:
    derivative, distortion, inverse_derivative, unique_increasing
using TaylorSeries: Taylor1, get_order
using IntervalArithmetic, IntervalOptimisation

export PwMap, rescale, RescaledBranch,
    preim,
    nbranches,
    plottable,
    branches,
    MonotonicBranch,
    mod1_dynamic,
    dfly_inf_der,
    composedPwMap,
    equal_up_to_order,
    has_infinite_derivative_at_endpoints,
    has_monotone_mod1_lift,
    intersect_domain,
    intersect_domain_bool,
    CircleMap,
    circle_smoothness,
    circle_smooth_of_order

@doc raw"""
    DomainGeometry
    OnInterval <: DomainGeometry
    OnCircle{r} <: DomainGeometry

The domain a [`PwMap`](@ref) is read on, carried as its type parameter: `OnInterval`, the
default, for a map of ``[0,1]``, and `OnCircle{r}` for a map of the circle
``[0,1]/\{0\sim1\}`` that the caller asserts is ``C^r`` as a circle map.  See
[`CircleMap`](@ref).
"""
abstract type DomainGeometry end
struct OnInterval <: DomainGeometry end
struct OnCircle{r} <: DomainGeometry end

@doc raw"""
Type used to represent a "branch" of a dynamic. The branch is represented by a map `f` with domain `X=(a,b)`. X[1] and X[2] are interval enclosures of a,b.

The map must be monotonic on [a,b]. Note that this is not the same thing as being monotonic on hull(X[1], X[2]): 
for instance, take the map x → (x-√2)^2 on [√2, 1]: the left endpoint X[1] will be prevfloat(√2)..nextfloat(√2), 
but then the map is not monotonic on the whole hull(X[1], X[2]) because it also contains points that lie left of √2.
This is a tricky case that must be dealt with.

Enclosures `Y[1], Y[2]` for f(a), f(b) and `increasing` may be provided (for instance if we know that `Y=(0,1)`), otherwise they are computed automatically.
"""
struct MonotonicBranch{T<:Function,S<:Interval}
    f::T
    X::Tuple{S,S}
    Y::Tuple{S,S}
    increasing::Bool
end

MonotonicBranch(
    f::Function,
    X,
    Y = (f(X[1]), f(X[2])),
    increasing = unique_increasing(Y[1], Y[2]),
) = MonotonicBranch{typeof(f),typeof(interval(X[1]))}(f, X, Y, increasing)

function equal_up_to_order(X, Y)
    @assert length(X) == 2 && length(Y) == 2
    if eltype(X) <: Interval && !all(isthin.(X))
        return false
    end
    if X[1] == Y[1] && X[2] == Y[2]
        return true
    end
    if X[1] == Y[2] && X[2] == Y[1]
        return true
    end
    return false
end

is_full_branch(b::MonotonicBranch{T,S}, X) where {T,S} = equal_up_to_order(b.Y, X)
# whether the enclosures b.Y and X can hold the same pair of points, in either order
_meets(a, c) = !isdisjoint_interval(interval(a), interval(c))
_may_be_full_branch(b::MonotonicBranch, X) =
    (_meets(b.Y[1], X[1]) && _meets(b.Y[2], X[2])) || (_meets(b.Y[1], X[2]) && _meets(b.Y[2], X[1]))
is_increasing(b::MonotonicBranch) = b.increasing

import Base.reverse

@doc raw"""
    Base.reverse(br:MonotonicBranch)

"Reverses" the x-axis of a branch: given ``f:[a,b] -> R``, creates a branch with the function ``g:[-b,-a] -> R`` defined as ``g(x) = f(-x)``
"""
Base.reverse(br::MonotonicBranch) = MonotonicBranch(
    x -> br.f(-x),
    (-br.X[2], -br.X[1]),
    (br.Y[2], br.Y[1]),
    !is_increasing(br),
)

@doc raw"""
Dynamic based on a piecewise monotonic map.

The map is defined as T(x) = Ts\[k\](x) if ``x \in [endpoints[k], endpoints[k+1])``.

`y_endpoints` (``k \times 2`` matrix) contains the result of applying Ts to the endpoints of each interval. These can be filled in automatically from `endpoints`,
but sometimes they are known to higher accuracy, for instance for `x -> mod(3x, 1)` we know that it is full-branch exactly.
It is assumed that the map will send its domain hull(endpoints[begin],endpoints[end]) into itself.

the array `branches` is guaranteed to satisfy branches[i].X[end]==branches[i+1].X[begin]
"""
struct PwMap{G<:DomainGeometry} <: Dynamic
    branches::Array{MonotonicBranch,1}
    full_branch::Bool
    function PwMap{G}(
        branches::Array{<:MonotonicBranch,1};
        full_branch = false,
    ) where {G<:DomainGeometry}
        new{G}(branches, full_branch)
    end
end
PwMap(branches::Array{<:MonotonicBranch,1}; full_branch = false) =
    PwMap{OnInterval}(branches; full_branch = full_branch)

"""
    as_interval(T, v) -> Interval{T}

Lift a bound, or re-type an existing interval, without relying on implicit
`Real → Interval` conversion (which IntervalArithmetic rejects).
"""
as_interval(::Type{T}, v::Interval) where {T} = interval(T, inf(v), sup(v))
as_interval(::Type{T}, v::Real) where {T} = interval(T, v)

# Working precision implied by a set of endpoints: honour whatever the caller
# passed, so an `Interval{BigFloat}` endpoint vector keeps its precision, and
# fall back to Float64 for bare reals.
endpoint_numtype(endpoints) = _numtype_or_default(eltype(endpoints))
_numtype_or_default(::Type{Interval{S}}) where {S} = S
_numtype_or_default(::Type) = Float64

@doc raw"""
    PwMap(Ts, endpoints, y_endpoints_in = nothing; full_branch = false, T)

Build a piecewise map from the branch functions `Ts` and the `endpoints`
separating them.

`T` is the interval precision the branches are built at. It defaults to the
precision of `endpoints`, so passing `Interval{BigFloat}` endpoints gives a
BigFloat dynamic and everything downstream — notably `preimages` and hence the
assemblers — runs at that precision.

Note that `T` does not reach *inside* the branch functions: a coefficient
written as a `Float64` literal in `Ts` stays a `Float64`, and rounds as one.
Write the coefficients at the target precision if that matters.
"""
function PwMap(
    Ts,
    endpoints,
    y_endpoints_in = nothing;
    full_branch = false,
    T = endpoint_numtype(endpoints),
)
    # `y_endpoints_in` cannot default to an expression mentioning `T`: positional
    # defaults are evaluated without the keyword arguments in scope.
    ep = [as_interval(T, e) for e in endpoints]
    yep =
        y_endpoints_in === nothing ?
        hcat(
            [Ts[k](ep[k]) for k = 1:length(Ts)],
            [Ts[k](ep[k+1]) for k = 1:length(Ts)],
        ) : [as_interval(T, y) for y in y_endpoints_in]

    branches = MonotonicBranch[]
    for k = 1:length(ep)-1
        y_endpoints = (yep[k, 1], yep[k, 2])
        push!(branches, MonotonicBranch(Ts[k], (ep[k], ep[k+1]), y_endpoints))
    end
    X = (ep[begin], ep[end])
    # A `full_branch = true` from the caller is accepted when the enclosures allow it, i.e.
    # when every branch's (Y[1], Y[2]) can be (X[1], X[2]) in one of the two orders (rounding
    # may keep the enclosures from being equal); it is refused when they exclude it. (Until
    # 2026-11-30 it was accepted unchecked.)
    if full_branch
        for (k, b) in enumerate(branches)
            _may_be_full_branch(b, X) || throw(ArgumentError(
                "full_branch = true, but branch $k maps its domain to ($(b.Y[1]), $(b.Y[2])), " *
                "which cannot be ($(X[1]), $(X[2]))"))
        end
    end
    full_branch_detected = full_branch || all(is_full_branch(b, X) for b in branches)
    return PwMap(branches; full_branch = full_branch_detected)
end

@doc raw"""
    RescaledBranch(f, a, w)

The branch ``y \mapsto (f(a + w y) - a)/w`` of a map conjugated by the affine map
``x = a + w y``, as built by [`rescale`](@ref). Its derivatives at ``y`` are those of `f` at
``a + w y``; `derivative` and `inverse_derivative` are taken from `f` there, so that derivatives
written by hand for `f` (with [`@define_with_derivatives`](@ref) or a method of
`inverse_derivative`) are used.
"""
struct RescaledBranch{F,S} <: Function
    f::F
    a::S
    w::S
end
(r::RescaledBranch)(y) = (r.f(r.a + r.w * y) - r.a) / r.w
derivative(r::RescaledBranch, y) = derivative(r.f, r.a + r.w * y)
inverse_derivative(r::RescaledBranch, y) = inverse_derivative(r.f, r.a + r.w * y)

@doc raw"""
    rescale(D::PwMap, a, b; y_endpoints = nothing) -> PwMap

The restriction of `D` to an invariant interval ``J = [a, b]``, conjugated to ``[0, 1]`` by
``x = a + (b - a) y``: the `PwMap` with branches ``y \mapsto (T(a + (b-a)y) - a)/(b - a)``
([`RescaledBranch`](@ref)) on the pieces of ``J`` cut by the branch points of `D` inside it.
Slopes are unchanged by the conjugation.

`y_endpoints` (a matrix with one row per branch, as for [`PwMap`](@ref)) gives the images of the
branch ends in the rescaled coordinates; pass them when they are known exactly (for instance
`0` or `1` when an end of a branch is mapped onto an end of ``J``), since the enclosures computed
from the branches are never exactly `0` or `1` and an end that is not recognised as mapped onto
an end of ``[0, 1]`` counts as hanging in [`dfly_rychlik`](@ref). Without them they are computed.
``T(J) \subseteq J`` is checked from the enclosures of the images of the branch ends (each branch
is monotone): the images, as given in `y_endpoints` or as computed, must lie in ``[0, 1]``, and a
given image must meet the enclosure computed from the branch; an `ArgumentError` is thrown
otherwise. Values given in `y_endpoints` are the caller's statement of the exact images.

If ``\tilde\rho`` is a density of the rescaled map, ``\rho(x) = \tilde\rho((x - a)/(b - a))/(b - a)``
is a density on ``J`` of the restriction of `D`, and the conjugation preserves the ``L^1``
distance between densities: ``\|\rho - \sigma\|_{L^1(J)} = \|\tilde\rho - \tilde\sigma\|_{L^1[0, 1]}``.
The variation of ``\rho`` on ``J`` is that of ``\tilde\rho`` divided by ``b - a``.
"""
function rescale(D::PwMap, a, b; y_endpoints = nothing)
    a, b = interval(a), interval(b)
    w = b - a
    sup(a) < inf(b) || throw(ArgumentError("rescale needs a < b, got $a and $b"))
    fs = Function[]; X = Interval{Float64}[]
    for br in D.branches
        l, r = br.X
        (sup(r) <= inf(a) || inf(l) >= sup(b)) && continue      # no overlap with J
        lo = inf(l) >= sup(a) ? l : a
        hi = sup(r) <= inf(b) ? r : b
        push!(fs, RescaledBranch(br.f, a, w))
        isempty(X) && push!(X, (lo - a) / w)
        push!(X, (hi - a) / w)
    end
    X[1] = interval(0)
    X[end] = interval(1)
    Y = y_endpoints === nothing ? hcat([fs[k](X[k]) for k in eachindex(fs)], [fs[k](X[k+1]) for k in eachindex(fs)]) :
        y_endpoints
    unit = interval(0, 1)
    for k in eachindex(fs), j = 1:2
        y = fs[k](X[k+j-1])
        claimed = interval(Y[k, j])
        isempty_interval(intersect_interval(y, claimed)) &&
            throw(ArgumentError("y_endpoints[$k, $j] = $claimed is not in the enclosure $y of the image"))
        issubset_interval(claimed, unit) ||
            throw(ArgumentError("T(J) ⊄ J: branch $k maps an end to $claimed in rescaled coordinates"))
    end
    return PwMap(fs, X, Y)
end

function intersect_domain(D::PwMap, x)
    return [intersect_interval(interval(x), hull(br.X[1], br.X[2])) for br in D.branches]
end

function intersect_domain_bool(D::PwMap, x)
    return [!isempty_interval(y) for y in intersect_domain(D, x)]
end

Base.show(io::IO, D::PwMap) =
    print(io, "Piecewise-defined dynamic with $(nbranches(D)) branches")

domain(D::PwMap) = (D.branches[1].X[1], D.branches[end].X[2])
#intersect_domain(T::PwMap, x) = [interval(x) ∩ hull(br.X[1], br.X[2]) for br in T.branches]
#intersect_domain_bool(T::PwMap, x) = [!(∅ == y) for y in intersect_domain(T, x)]


function is_increasing(D::PwMap)
    inc = is_increasing.(D.branches)
    if all(inc)
        return true
    elseif all(.!inc)
        return false
    else
        error("The given dynamic has branches with different orientations")
    end
end

Base.getindex(D::PwMap, k::Int64) = D.branches[k]

nbranches(D::PwMap) = length(D.branches)
endpoints(D::PwMap) = [[br.X[1] for br in branches(D)]; branches(D)[end].X[2]]
branches(D::PwMap) = D.branches

is_full_branch(D::PwMap) = D.full_branch

@doc raw"""
    has_monotone_mod1_lift(D::PwMap)

Whether `D`, read as a map of the circle ``[0,1]/\{0\sim1\}``, is the reduction mod ``1`` of
a strictly monotone ``\tilde T:[0,1]\to\mathbb R``.  Two conditions: all branches run the
same way, and at every interior branch point ``a_i`` the two one-sided limits are the two
ends of the unit interval, ``T(a_i^-)=1`` and ``T(a_i^+)=0`` for increasing branches and the
other way round for decreasing ones.  Then ``\tilde T = T + n_i`` on the ``i``-th branch,
with ``n_i`` the number of interior branch points to the left of ``I_i``, is continuous and
monotone on the whole of ``[0,1]``; conversely a monotone lift forces those limits, since an
interior branch point is a point where the lift crosses an integer.  Everything built by
[`mod1_dynamic`](@ref) has this form, with the first and the last branch free to be partial.

The condition is read off the stored image enclosures `br.Y` and asks for exact equality
with the thin intervals ``0`` and ``1``: a branch whose image endpoint is known only up to
an enclosure around ``1`` does not qualify, and `false` is then the answer that keeps the
caller on a statement needing no hypothesis.  It is the hypothesis of one of the two
statements `dfly(VarCircle, L1, D)` computes, the lift being what makes the jumps of the
inverse branches at the interior branch points pair with the jumps of ``f`` there instead
of being paid for separately.  It does not establish that the lift is ``C^1`` across the
branch points, which is a separate property of how the branches were built and is what
would make the ``\theta`` of that statement zero.
"""
function has_monotone_mod1_lift(D::PwMap)
    brs = branches(D)
    inc = is_increasing(brs[1])
    all(is_increasing(br) == inc for br in brs) || return false
    zeroY, oneY = interval(0), interval(1)
    left_end, right_end = inc ? (zeroY, oneY) : (oneY, zeroY)
    for i = 1:length(brs)-1
        isequal_interval(brs[i].Y[2], right_end) || return false
        isequal_interval(brs[i+1].Y[1], left_end) || return false
    end
    return true
end

@doc raw"""
    CircleMap{r} = PwMap{OnCircle{r}}
    CircleMap(D::PwMap, r)          # r ≥ 0 an integer, or :ω
    circle_smoothness(D) -> r, :ω or nothing

A [`PwMap`](@ref) read as a map of the circle ``[0,1]/\{0\sim1\}`` that is ``C^r`` there:
``T`` and its first ``r`` derivatives agree on the two sides of every breakpoint between
branches and across ``0 \sim 1`` (``T`` itself modulo 1).  An estimate that needs the
transfer operator to preserve ``W^{k,1}`` of the circle, such as the higher-order DFLY
inequality for a Fourier basis of order ``k``, requires `circle_smoothness(D) ≥ k`.

`r = :ω` asserts that ``T`` is real-analytic as a circle map, which the analytic Fourier
norms (`Aη`, `Cω`) need: the bounds on the strip are computed from the branches on the
complex neighbourhoods of their own domains, and they are bounds for the circle only if
those continuations glue across the breakpoints and across ``0 \sim 1``.  `:ω` satisfies
every finite order.

**The hypothesis is the caller's.**  Equality of two derivatives cannot be certified in
interval arithmetic; `CircleMap(D, r)` checks only the necessary condition that, at every
breakpoint and across ``0 \sim 1``, the enclosures of ``T^{(j)}`` from the two sides
overlap for ``j = 0, \dots, r`` (for ``j = 0`` modulo 1), and throws if one pair is
disjoint.  For `r = :ω` the same check is made for ``j = 0, \dots, 4``
(`CIRCLE_ANALYTIC_CHECK_ORDER`); real-analyticity itself is the caller's hypothesis.  It also requires a monotone mod 1 lift ([`has_monotone_mod1_lift`](@ref)).
Each branch must accept `Taylor1{Interval}` for the derivatives.

`circle_smoothness(D)` is `r` for a `CircleMap{r}` and `nothing` for any other dynamic;
`circle_smooth_of_order(D, s)` says whether the assertion covers order `s`.
"""
const CircleMap{r} = PwMap{OnCircle{r}}

const CIRCLE_ANALYTIC_CHECK_ORDER = 4

@doc raw"""
    circle_smooth_of_order(D, s) -> Bool

Whether `D` is asserted ``C^s`` on the circle: `circle_smoothness(D)` is `:ω`, or an integer
``\ge s``.  For `s = :ω`, only `:ω` qualifies.
"""
function circle_smooth_of_order(D, s)
    r = circle_smoothness(D)
    r === :ω && return true
    s === :ω && return false
    return r isa Integer && r >= s
end

circle_smoothness(::PwMap{OnCircle{r}}) where {r} = r
circle_smoothness(::Dynamic) = nothing

# enclosures of T^{(j)}, j = 0..r, at the point enclosure x, by an interval Taylor series
function _jet_at(br::MonotonicBranch, x::Interval, r::Integer)
    y = br.f(Taylor1([x, one(x)], r))
    return [y[j] * factorial(j) for j = 0:r]
end

_overlap(a::Interval, b::Interval) = !isempty_interval(intersect_interval(a, b))
_overlap_mod1(a::Interval, b::Interval) =
    _overlap(a, b) || _overlap(a, b + 1) || _overlap(a + 1, b)

function CircleMap(D::PwMap, r::Union{Integer,Symbol})
    r isa Symbol && r !== :ω &&
        throw(ArgumentError("the circle smoothness must be an integer ≥ 0 or :ω, got :$r"))
    r isa Integer && r < 0 &&
        throw(ArgumentError("the circle smoothness r must be ≥ 0, got $r"))
    J = r === :ω ? CIRCLE_ANALYTIC_CHECK_ORDER : Int(r)
    has_monotone_mod1_lift(D) ||
        throw(ArgumentError("CircleMap needs a monotone mod 1 lift (has_monotone_mod1_lift)"))
    brs = branches(D)
    # (left branch, right branch, point on the left branch, point on the right branch)
    joins = [(brs[i], brs[i+1], brs[i].X[2], brs[i+1].X[1]) for i = 1:length(brs)-1]
    push!(joins, (brs[end], brs[1], brs[end].X[2], brs[1].X[1]))
    for (m, (bl, br, xl, xr)) in enumerate(joins)
        jl, jr = _jet_at(bl, xl, J), _jet_at(br, xr, J)
        where = m == length(joins) ? "across 0 ~ 1" : "at the breakpoint $xl"
        _overlap_mod1(jl[1], jr[1]) ||
            throw(ArgumentError("T is not continuous $where: $(jl[1]) and $(jr[1])"))
        for j = 1:J
            _overlap(jl[j+1], jr[j+1]) || throw(
                ArgumentError(
                    "T is not C^$r on the circle: T^($j) is $(jl[j+1]) and $(jr[j+1]) $where",
                ),
            )
        end
    end
    tag = r === :ω ? :ω : Int(r)
    return PwMap{OnCircle{tag}}(collect(brs); full_branch = D.full_branch)
end

"""
    preim(D::PwMap, k, y, ϵ = 1e-15)

Deprecated: the preimage of `y` in branch `k`, `preimage(y, D.branches[k]; ϵ, max_iter = 100)`;
call `preimage` instead.
"""
function preim(D::PwMap, k, y, ϵ = 1e-15)
    Base.depwarn("preim(D::PwMap, k, y, ϵ) is deprecated, use preimage(y, D.branches[k]; ϵ)",
                 :preim)
    return preimage(y, D.branches[k]; ϵ = ϵ, max_iter = 100)
end

"""
Intersect an Interval or TaylorSeries with I
"""
restrict(I, x) = intersect_interval(I, x)
restrict(I, x::Taylor1) = Taylor1([intersect_interval(I, x[0]); x[1:end]], get_order(x))

"""
function that evaluates the k-th branch of a dynamic on a point x
	(assuming it's in its domain, otherwise ∅)
"""
function branch(D::PwMap, k)
    return x -> D[k].f(restrict(hull(D[k].X[1], D[k].X[2]), x))
end

# Unused as of now
# """
# hull of an iterable of intervals
# """
# common_hull(S) = interval(minimum(inf(x) for x in S), maximum(sup(x) for x in S))


# Rather than defining derivatives of a PwMap, we define Taylor1 expansions directly
@doc raw"""
Function call, and Taylor expansion, of a PwMap.
Note that this ignores discontinuities; users are free to shoot themselves
in the foot and call this on a non-smooth piecewise map. No better solutions for now.
"""
function (D::PwMap)(x::Taylor1)
    fx = fill(emptyinterval(), get_order(x) + 1)
    x_restricted = deepcopy(x)
    for i = 1:length(D.branches)
        x_restricted[0] = intersect_interval(x[0], hull(D[i].X[1], D[i].X[2]))
        if !isempty_interval(x_restricted[0])
            fx_restricted = D[i].f(x_restricted)
            fx = hull.(fx, fx_restricted.coeffs)
        end
    end
    @debug "Piecewise f($(x)) = $(Taylor1(fx, get_order(x)))"
    return Taylor1(fx, get_order(x))
end

"""
    branch_inverse_derivative(br::MonotonicBranch; tol = 0.01)

Compute a rigorous bound for the inverse_derivative of a branch
"""
function branch_inverse_derivative(br::MonotonicBranch, tol = 0.01)
    I = hull(br.X[1], br.X[2])
    h = x -> abs(inverse_derivative(br.f, x))
    val, listofboxes = maximise(h, I, tol = tol)
    @debug val, listofboxes
    return val
end

"""
    inverse_derivative(D::PwMap; tol=1e-3)

Compute a rigorous bound for the inverse_derivative of a PwMap
"""
function max_inverse_derivative(D::PwMap, tol = 1e-3)
    #for br in branches(D)
    #    val = maximise(x -> abs(1/derivative(br.f, x)), hull(br.X[1], br.X[2]), tol=tol)[1]
    #        @info val
    #    max_exp = max(val, max_exp)
    #end
    return maximum([branch_inverse_derivative(br, tol) for br in D.branches])
end

"""
    bound_branch_distortion(br::MonotonicBranch; tol = 0.01)

Compute a rigorous bound for the distortion of a branch
on an interval I, defaults to the domain of the branch
"""
function bound_branch_distortion(
    br::MonotonicBranch,
    I = hull(br.X[1], br.X[2]);
    tol = 0.01,
)
    h = x -> abs(distortion(br.f, x))
    val, listofboxes = maximise(h, I, tol = tol)
    @debug val, listofboxes
    return val
end

@doc raw"""
    bound_branch_second_derivative(br::MonotonicBranch; tol = 0.01)

A rigorous upper bound for ``\sup|T''|`` on the domain of the branch, which is a Lipschitz
constant of ``T'`` there (mean value theorem); computed as `bound_branch_distortion` is.
"""
function bound_branch_second_derivative(br::MonotonicBranch; tol = 0.01)
    I = hull(br.X[1], br.X[2])
    val, _ = maximise(x -> abs(second_derivative(br.f, x)), I, tol = tol)
    return val
end

@doc raw"""
    max_distortion(D::PwMap; tol=1e-3)

Compute a rigorous bound for the distortion of a PwMap

# Example

```jldoctest
julia> using RigorousInvariantMeasures;

julia> D0 = mod1_dynamic(x->2*x+0.5*x*(1-x), full_branch = true)
Piecewise-defined dynamic with 2 branches

julia> max_distortion(D0)
[0.444268, 0.444445]
```
"""
function max_distortion(D::PwMap, tol = 1e-3)
    # max_dist = interval(0.0)
    # for br in branches(D)
    #     val = maximise(x -> abs(distortion(br.f, x)), hull(br.X[1], br.X[2]), tol=tol)[1]
    #     max_dist = max(val, max_dist)
    # end
    # return max_dist
    return maximum([bound_branch_distortion(br; tol = tol) for br in D.branches])
end

# The value at x ∈ [0, 1] of the branch whose domain contains x (the first one, at a shared
# endpoint), as the midpoint of its enclosure: a number to draw, not a certified value.
# plottable(D) is the function x -> plottable(D, x) the plot recipes use.
function plottable(D::PwMap, x)
    0 <= x <= 1 || throw(DomainError(x, "plottable(D, x) needs x in [0, 1]"))
    for k = 1:nbranches(D)
        domain = hull(D[k].X[1], D[k].X[2])
        if in_interval(x, domain)
            return mid(interval(D[k].f(x)))
        end
    end
end
plottable(D::PwMap) = x -> plottable(D, x)

"""
    has_infinite_derivative_at_endpoints(b::MonotonicBranch)

Returns a pair (left::Bool, right::Bool) that tells if a branch has infinite derivative at any of its endpoints
"""
function has_infinite_derivative_at_endpoints(branch::MonotonicBranch)
    # the interval(0, 1e-15) summand is there because for some reason TaylorSeries fails on point intervals of singularity but not on larger intervals containing them:
    # derivative(x->x^(6/10), 0..0) # fails
    # derivative(x->x^(6/10), 0..1e-15) # succeeds

    left = !isbounded(derivative(branch.f, branch.X[1] + interval(0, 1e-15)))
    right = !isbounded(derivative(branch.f, branch.X[2] - interval(0, 1e-15)))
    return (left, right)
end

"""
has_infinite_derivative_at_endpoints(D::PwMap)

Returns a single bool to tell whether the dynamic has infinite derivative at any of its endpoint
"""
function has_infinite_derivative_at_endpoints(D::PwMap)
    return any(any(has_infinite_derivative_at_endpoints(b)) for b in D.branches)
end

@doc raw"""
    mod1_dynamic(f::Function, ε = 0.0; full_branch = false, circle_smoothness = nothing)

Utility constructor for dynamics Mod 1 on the torus [0,1].  With `circle_smoothness = r`
the result is `CircleMap(D, r)`: the caller asserts that the map is ``C^r`` on the circle
(see [`CircleMap`](@ref)).
We assume that f is monotonic and differentiable, for now (this is not restrictive, for our purposes)

# Example

```jldoctest
julia> using RigorousInvariantMeasures;

julia> D0 = mod1_dynamic(x->2*x+0.5*x*(1-x), full_branch = true)
Piecewise-defined dynamic with 2 branches
```
"""
function mod1_dynamic(
    f::Function;
    ϵ = 0.0,
    max_iter = 100,
    full_branch = false,
    T = Float64,
    circle_smoothness = nothing,
)
    X = (interval(T, 0), interval(T, 1))
    br = MonotonicBranch(f, X)
    @debug "Auxiliary branch" br

    # check monotonicity

    try
        @assert minimise(
            x -> derivative(f, x) * (is_increasing(br) ? 1 : -1),
            hull(Interval.(X)...),
        )[1] > 0
    catch exc
        if isa(exc, MethodError)
            @warn "It probably is complaining that the result of derivative(f) is not an interval"
            rethrow(exc)
        else
            rethrow(exc)
        end
    end

    Yhull = hull(Interval.(br.Y)...)
    possible_integer_parts = floor(Int, inf(Yhull)):ceil(Int, sup(Yhull))
    @debug "Possible integer parts" possible_integer_parts

    x, integer_parts =
        preimages(possible_integer_parts, br, possible_integer_parts; ϵ, max_iter)

    ep = [x; X[end]]
    Ts = [x -> f(x) - k for k in integer_parts]

    n = Base.length(x)
    zeroT, oneT = interval(T, 0), interval(T, 1)
    if is_increasing(br)
        y_endpoints::Matrix{Interval{T}} = hcat(fill(zeroT, n), fill(oneT, n))
    else
        y_endpoints = hcat(fill(oneT, n), fill(zeroT, n))
    end
    y_endpoints[1, 1] = br.Y[begin] - integer_parts[begin]
    if y_endpoints[1, 1] == 0
        y_endpoints[1, 1] = zeroT # hack to get rid of -0..0 intervals
    end
    y_endpoints[end, end] = br.Y[end] - integer_parts[end]
    if y_endpoints[end, end] == 0
        y_endpoints[end, end] = zeroT # hack to get rid of -0..0 intervals
    end
    # not needed, since the check is moved into the PwMap() constructor
    # full_branch_detected = full_branch || all(equal_up_to_order(X, y_endpoints[i,:]) for i in 1:n)

    D = PwMap(Ts, ep, y_endpoints; full_branch = full_branch, T = T)
    return circle_smoothness === nothing ? D : CircleMap(D, circle_smoothness)
end

"""
    composedPwMap(D1::PwMap, D2::PwMap)

Create explicitly D1 ∘ D2 as a PwMap; remark that the endpoints of D1 must be ordered with
respect to the canonical order on R.

The pieces are the intervals between consecutive preimages under the branches of `D2` of the
endpoints ``e_1 < … < e_{k+1}`` of `D1`; on a piece labelled ``(j, b)`` the branch `b` of `D2`
maps into the domain ``[e_j, e_{j+1}]`` of the branch `j` of `D1`. Its endpoints go to
``e_j, e_{j+1}`` (reversed if `b` decreases), or to `b.Y` at the ends of the branch `b`, and
the composed branch takes the enclosures of `D1` there: `Y` of branch `j` at ``e_j, e_{j+1}``,
`f` of branch `j` elsewhere. It increases if and only if the two branches run the same way.
(Until 2026-11-30 every piece was given `Y` and `increasing` of branch `j` of `D1`, which is
wrong when `b` decreases or does not cover ``[e_j, e_{j+1}]``.)
"""
function composedPwMap(D1::PwMap, D2::PwMap)
    e = endpoints(D1)
    x, xlabel = preimages_and_branches(e, D2; ϵ = 1e-13, max_iter = 100)
    push!(x, D2.branches[end].X[2])
    npieces = length(xlabel)
    branches = MonotonicBranch[]
    for (i, (j, bid)) in enumerate(xlabel)
        b1, b2 = D1.branches[j], D2.branches[bid]
        first_piece = i == 1 || xlabel[i-1][2] != bid
        last_piece = i == npieces || xlabel[i+1][2] != bid
        lo, hi = b2.increasing ? (e[j], e[j+1]) : (e[j+1], e[j])
        v_left = first_piece ? b2.Y[1] : lo
        v_right = last_piece ? b2.Y[2] : hi
        g(v) = isequal_interval(v, e[j]) ? b1.Y[1] :
               isequal_interval(v, e[j+1]) ? b1.Y[2] : b1.f(v)
        push!(
            branches,
            MonotonicBranch(
                b1.f ∘ b2.f,
                (x[i], x[i+1]),
                (g(v_left), g(v_right)),
                b1.increasing == b2.increasing,
            ),
        )
    end

    # full_branch is defined conservatively; it is possible that non-full-branch dynamics
    # composed could yield a full-branch composed dynamic
    full_branch = is_full_branch(D1) && is_full_branch(D2)

    return PwMap(branches; full_branch = full_branch)
end
