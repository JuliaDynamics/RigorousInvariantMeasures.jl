@doc raw"""
	Hat{S,W,T}

Hat basis on the torus ``S^1``, measured in the strong norm `S` and the weak norm
`W`; the single field `p::T` holds the midpoints of the hats.

The norm kinds are type parameters, as they are in [`Ulam`](@ref) and in
[`Chebyshev`](@ref), so that a routine may dispatch on them. The defaults are the
pair the basis carried before the parameters existed, `Lipschitz` against `Linf`.
"""
struct Hat{S<:NormKind,W<:NormKind,T<:AbstractVector} <: Basis
    p::T
    # TODO: check in constructor that p is sorted, starts with 0 and ends with 1
end

Hat{S,W}(p::T) where {S<:NormKind,W<:NormKind,T<:AbstractVector} = Hat{S,W,T}(p)

@doc """
	Hat(n::Integer; strong = Lipschitz, weak = Linf)
	Hat(p::AbstractVector; strong = Lipschitz, weak = Linf)

Hat basis on ``S^1`` on `n` equispaced points, or on the points `p`, measured in the norms
`strong` and `weak`.

`n` must be a power of two, and `p` the partition `0, 1/n, …, 1` with `n` a power of two:
then every node ``k/n`` and the integral ``1/n`` of each hat are floating-point numbers, and
[`integral_covector`](@ref), which stores ``1/n`` computed in `Float64`, is exact.  Anything else throws an
`ArgumentError`.
"""
Hat(n::Integer; strong::Type{<:NormKind} = Lipschitz, weak::Type{<:NormKind} = Linf) =
    Hat(LinRange(0.0, 1.0, n + 1); strong, weak)

Hat(
    p::AbstractVector;
    strong::Type{<:NormKind} = Lipschitz,
    weak::Type{<:NormKind} = Linf,
) = Hat{strong,weak}(_check_dyadic_partition(p, "Hat"))

"""
	Base.length(B::Hat)

Return the size of the Hat basis
"""
Base.length(B::Hat) = Base.length(B.p) - 1

"""
	IntervalOnTorus

A separate type for intervals on the torus (mod 1) to "remind" us of the quotient

The interval is normalized in the constructor: the caller may assume that
* 0 <= inf(i) < 1
* sup(i) < inf(i) + 1 OR i==interval(0,1)
"""
struct IntervalOnTorus{T<:Real}
    I::Interval{T}
    function IntervalOnTorus{T}(I::Interval) where {T<:Real}
        # Note that this test may "expand" intervals such as 1e-30..1, to 0..1, but it is not a big issue anyway
        if diam(I) >= 1.0
            new{T}(interval(0, 1))
        else
            # Note that I - floor(inf(I)) may return something smaller than zero in some rounding modes
            new{T}(max(I - floor(inf(I)), 0))
        end
    end
end
IntervalOnTorus(I::Interval{T}) where {T} = IntervalOnTorus{T}(I)

@doc raw"""
	HatFunctionOnTorus

Hat function (on the torus)

This is a piecewise linear function such that:
	f(x) = 0 if x <= lo
	f(mi) = 1
	f(x) = 0 if x >= ho
"""
struct HatFunctionOnTorus{T<:Number}
    lo::T
    mi::T
    hi::T
    function HatFunctionOnTorus{T}(lo, mi, hi) where {T<:Number}
        @assert 0 <= lo < 1
        @assert 0 <= mi < 1
        @assert 0 <= hi < 1
        new{T}(lo, mi, hi)
    end
end
HatFunctionOnTorus(lo::T, mi::T, hi::T) where {T<:Number} =
    HatFunctionOnTorus{T}(lo, mi, hi);
HatFunctionOnTorus(lo::Number, mi::Number, hi::Number) =
    HatFunctionOnTorus(promote(lo, mi, hi)...)

"""
Evaluate a HatFunctionOnTorus correctly on an IntervalOnTorus

Assumption: this is only called on functions defined on our partition,
so either mi==0, hi==0, or the three values are in increasing order
"""
function (f::HatFunctionOnTorus{T})(x::IntervalOnTorus) where {T}
    lo = Interval{T}(f.lo)
    mi = Interval{T}(f.mi)
    hi = Interval{T}(f.hi)
    # Since I is normalized, we only need two "hats": the one centered in mi,
    # and the one centered in mi+1. It is not complicated to check this
    # (one needs to treat mi==0 separately)

    # constructs correct endpoints for the hat centered in mi, also in the edge cases
    if mi == 0
        lo = lo - 1
    end
    if hi == 0
        hi = 1
    end

    I = x.I
    left_branch = (I - lo) / (mi - lo)
    right_branch = (hi - I) / (hi - mi)
    # 1 is not necessary in practice, but it avoids spurious results from rounding
    first_hat = max(min(left_branch, right_branch, 1), 0)

    I = x.I - 1
    left_branch = (I - lo) / (mi - lo)
    right_branch = (hi - I) / (hi - mi)
    # 1 is not necessary in practice, but it avoids spurious results from rounding
    second_hat = max(min(left_branch, right_branch, 1), 0)

    return max(first_hat, second_hat)
end

"""
	Base.getindex(B::Hat, i::Int)

Make so that B[j] returns a HatFunctionOnTorus with the j-th basis element
"""
function Base.getindex(B::Hat, i::Int)
    n = length(B)
    @boundscheck 1 <= i <= n || throw(BoundsError(B, i))
    return HatFunctionOnTorus(B.p[mod(i - 1, 1:n)], B.p[mod(i, 1:n)], B.p[mod(i + 1, 1:n)])
end

# """
# Return (in an iterator) the pairs (i, (x, |T'(x)|)) where x is a preimage of p[i], which
# describe the "dual" L* evaluation(p[i])
# """
# function Base.iterate(S::DualComposedWithDynamic{T, D}, state = (1, 1)) where T<:Hat where D<:Dynamic
# 	@assert is_full_branch(S.dynamic)

# 	i, k = state

# 	if i == length(S.basis)+1
# 			return nothing
# 	end

# 	x = preim(S.dynamic, k, S.basis.p[i], S.ϵ)
# 	absT′ = abs(derivative(S.dynamic, x))

# 	if k == nbranches(S.dynamic)
# 		return ((i, (x, absT′)), (i+1, 1))
# 	else
# 		return ((i, (x, absT′)), (i, k+1))
# 	end
# end

function is_dual_element_empty(::Hat, d)
    # TODO: the preim() may indeed be empty, so there could be an additional check here
    return false
end

is_refinement(Bf::Hat, Bc::Hat) = Bc.p ⊆ Bf.p

function integral_covector(B::Hat)
    n = length(B)
    return 1 / n * ones(Interval{Float64}, n)'
end

function one_vector(B::Hat)
    return ones(length(B))
end


"""
	nonzero_on(B::Hat, dual_element)

Return the range of indices of the elements of the basis whose support intersects
with the given dual element (i.e., a pair (y, absT')).
The range may end with length(B)+1; this must be interpreted "mod length(B)":
it means that it intersects with the hat function peaked in 0 as well
(think for instance y = 0.9999).
"""
function nonzero_on(B::Hat, dual_element)
    y, absT′ = dual_element
    # Note that this cannot rely on arithmetic unless it is verified

    y = intersect_interval(y, interval(0.0, 1.0)) # we assume it's bona-fide interval in [0,1]
    # this should work for preims(), since they are supposed to return
    # a number in [0,1]

    # finds in which semi-open interval [p[k], p[k+1]) inf(y) and sup(y) fall
    # IA 1.0: inf/sup may return -0.0 for an interval starting at 0; that breaks
    # `searchsortedlast` (cf. the `iszero(a) && (a = zero(a))` guard in Preimages.jl).
    nz(x) = iszero(x) ? zero(x) : x
    lo = searchsortedlast(B.p, nz(inf(y)))
    hi = searchsortedlast(B.p, nz(sup(y)))
    lo = min(lo, length(B)) # lo may be n+1 if inf(y)==1
    hi = min(hi, length(B)) # hi may be n+1 if sup(y)==1
    hi = hi + 1 # because the hat centered in p[k] is also nonzero in the interval before

    if lo == 1 # 1:N+1 does not make sense and would mean that the first interval is counted twice
        hi = min(hi, length(B))
    end
    return (lo, hi)
end

"""
Given a preimage ``y`` of a point ``x``, this iterator returns
``\\phi_j(y)/T'(y) ``
"""
function Base.iterate(S::ProjectDualElement{T,DT}, state = S.j_min) where {T<:Hat,DT}
    if state == S.j_max + 1
        return nothing
    end
    y, absT′ = S.dual_element
    j = state
    y_normalized = IntervalOnTorus(y)
    n = length(S.basis)

    return ((j, S.basis[mod(j, 1:n)](y_normalized) / absT′), state + 1)
end

strong_norm(B::Hat{S,W}) where {S,W} = S
weak_norm(B::Hat{S,W}) where {S,W} = W
aux_norm(B::Hat) = L1

# ∫ φ_i = 1/n for every hat of the equispaced circle basis, as in integral_covector(B::Hat)
evaluate_integral(B::Hat, i, T) = T(1) / length(B)

function Base.iterate(S::AverageZero{<:Hat}, state = 1)
    n = length(S.basis)
    if state == n
        return nothing
    end
    v = zeros(Float64, n)
    v[1] = 1
    v[state+1] = -1
    return (v, state + 1)
end

Base.length(S::AverageZero{<:Hat}) = length(S.basis) - 1

weak_projection_error(B::Hat) = 0.5 ⊘₊ Float64(length(B), RoundDown)
aux_normalized_projection_error(B::Hat) = 0.5 ⊘₊ Float64(length(B), RoundDown)
strong_weak_bound(B::Hat) = 2.0 ⊗₊ Float64(length(B), RoundDown)
aux_weak_bound(B::Hat) = 1.0
weak_by_strong_and_aux_bound(B::Hat) = (1.0, 1.0)
bound_weak_norm_abstract(
    B::Hat,
    D = nothing;
    dfly_coefficients = basis_dfly(B, D),
) = check_dfly_coefficients(B, D, dfly_coefficients)[2] ⊕₊ 1.0

opnormbound(B::Hat, N::Type{Linf}, A::AbstractVecOrMat{S}) where {S} =
    opnormbound(N, A)
normbound(B::Hat, N::Type{Linf}, v) = normbound(N, v)

@doc raw"""
    normbound(B::Hat, ::Type{Lipschitz}, v)

Rigorous upper bound for the Lipschitz seminorm (the strong norm of the `Hat`
basis) of the continuous piecewise-linear function on the torus ``S^1`` with
`Hat` coefficients `v` (its values at the nodes ``p_1,\dots,p_n``).  On a linear
piece the slope is constant, so the seminorm is exactly the largest absolute
slope over the ``n`` pieces, including the wrap-around piece joining the last
node to the first:

```math
\mathrm{Lip}(f) = \max_i \frac{|v_{i+1}-v_i|}{p_{i+1}-p_i},
```

with ``v_{n+1} := v_1`` and ``p_{n+1}-p_n`` the length of the wrap-around piece.
The quotients are evaluated in interval arithmetic.
"""
function normbound(B::Hat, ::Type{Lipschitz}, v)
    n = length(B)
    slope(a, b, h) = abs(interval(b) - interval(a)) / interval(h)
    m = slope(v[n], v[1], B.p[n+1] - B.p[n])          # wrap-around piece
    for i = 1:(n-1)
        m = max(m, slope(v[i], v[i+1], B.p[i+1] - B.p[i]))
    end
    return sup(m)
end

@doc raw"""
    normbound(B::Hat, ::Type{L1}, v)

Rigorous upper bound for the ``L^1`` norm (the auxiliary norm of the `Hat`
basis) of the continuous piecewise-linear function on the torus with `Hat`
coefficients `v`.  On each piece ``[p_i,p_{i+1}]`` the trapezoidal value
``(p_{i+1}-p_i)\,(|v_i|+|v_{i+1}|)/2`` is an upper bound for ``\int|f|`` (exact
when ``f`` does not change sign, e.g. for a density); summing over the ``n``
pieces, wrap-around included, bounds ``\|f\|_{L^1}``.  Evaluated in interval
arithmetic.
"""
function normbound(B::Hat, ::Type{L1}, v)
    n = length(B)
    piece(a, b, h) = interval(h) * (abs(interval(a)) + abs(interval(b))) / 2
    s = piece(v[n], v[1], B.p[n+1] - B.p[n])          # wrap-around piece
    for i = 1:(n-1)
        s += piece(v[i], v[i+1], B.p[i+1] - B.p[i])
    end
    return sup(s)
end

function invariant_measure_strong_norm_bound(
    B::Hat,
    D::Dynamic;
    dfly_coefficients = basis_dfly(B, D),
)
    check_dfly_coefficients(B, D, dfly_coefficients; dominating = true)
    return _fixed_point_strong_bound(dfly_coefficients)
end

struct HatDual <: Dual
    x::Vector{Interval} #TODO: a more generic type may be needed in future
    xlabel::Vector{Int}
    x′::Vector{Interval}
end

Dual(B::Hat, D; ϵ, max_iter) =
    HatDual(preimages_and_derivatives(B.p, D, 1:length(B.p)-1; ϵ, max_iter)...)
Base.length(dual::HatDual) = length(dual.x)
Base.eltype(dual::HatDual) =
    Tuple{eltype(dual.xlabel),Tuple{eltype(dual.x),eltype(dual.x′)}}
function Base.iterate(dual::HatDual, state = 1)
    if state <= length(dual.x)
        return ((dual.xlabel[state], (dual.x[state], abs(dual.x′[state]))), state + 1)
    else
        return nothing
    end
end
