@doc raw"""
	HatNP{S,W,T}

Hat basis on the interval [0,1], the non-periodic counterpart of [`Hat`](@ref),
measured in the strong norm `S` and the weak norm `W`; the single field `p::T` holds
the nodes.

The norm kinds are type parameters, as they are in [`Ulam`](@ref) and in
[`Chebyshev`](@ref), so that a routine may dispatch on them. The defaults are the
pair the basis carried before the parameters existed, `Lipschitz` against `Linf`.
"""
struct HatNP{S<:NormKind,W<:NormKind,T<:AbstractVector} <: Basis
    p::T
    # TODO: check in constructor that p is sorted, starts with 0 and ends with 1
end

HatNP{S,W}(p::T) where {S<:NormKind,W<:NormKind,T<:AbstractVector} = HatNP{S,W,T}(p)

@doc """
	HatNP(n::Integer; strong = Lipschitz, weak = Linf)
	HatNP(p::AbstractVector; strong = Lipschitz, weak = Linf)

Hat basis on [0,1] on `n+1` equispaced nodes, or on the nodes `p`, measured in the
norms `strong` and `weak`.
"""
HatNP(n::Integer; strong::Type{<:NormKind} = Lipschitz, weak::Type{<:NormKind} = Linf) =
    HatNP{strong,weak}(LinRange(0.0, 1.0, n + 1))

HatNP(
    p::AbstractVector;
    strong::Type{<:NormKind} = Lipschitz,
    weak::Type{<:NormKind} = Linf,
) = HatNP{strong,weak}(p)

"""
	Base.length(B::HatNP)

Return the size of the HatNP basis
"""
Base.length(B::HatNP) = Base.length(B.p)


"""
Hat function (on the reals)

This is a piecewise linear function such that:
	f(x) = 0 if x <= lo
	f(mi) = 1
	f(hi)
"""
struct HatFunction{T<:Number}
    lo::T
    mi::T
    hi::T
    function HatFunction{T}(lo, mi, hi) where {T<:Number}
        @assert lo <= mi <= hi
        new{T}(lo, mi, hi)
    end
end
HatFunction(lo::T, mi::T, hi::T) where {T<:Number} = HatFunction{T}(lo, mi, hi);
HatFunction(lo::Number, mi::Number, hi::Number) = HatFunction(promote(lo, mi, hi)...)

"""
Evaluate a HatFunction (on the real line).

Must work correctly when S is an interval.
"""
function (f::HatFunction{T})(x::S) where {T} where {S<:Number}
    lo = convert(S, f.lo)
    mi = convert(S, f.mi)
    hi = convert(S, f.hi)

    left_branch = (x - lo) / (mi - lo)
    right_branch = (hi - x) / (hi - mi)
    # 1 is not necessary in practice, but it avoids spurious results from rounding
    return max(min(left_branch, right_branch, 1), 0)
end

"""
	Base.getindex(B::HatNP, i::Int)

makes so that B[j] returns a HatFunction with the j-th basis element
"""
function Base.getindex(B::HatNP, i::Int)
    n = length(B) - 1
    @boundscheck 1 <= i <= n + 1 || throw(BoundsError(B, i))
    if i == 1
        x_minus_one = -1.0 / n
        return HatFunction(x_minus_one, B.p[1], B.p[2])
    elseif i == n + 1
        x_plus_one = 1.0 + 1.0 / n
        return HatFunction(B.p[end-1], B.p[end], x_plus_one)
    end
    return HatFunction(B.p[i-1], B.p[i], B.p[i+1])
end


function is_dual_element_empty(::HatNP, d)
    # TODO: the preim() may indeed be empty, so there could be an additional check here
    return false
end

is_refinement(Bf::HatNP, Bc::HatNP) = Bc.p ⊆ Bf.p

# ∫_0^1 of the hat on the nodes p: (p[i+1] - p[i-1])/2 inside, (p[2] - p[1])/2 and
# (p[end] - p[end-1])/2 at the ends, whose hats are cut at 0 and 1. On the equispaced
# basis `HatNP(n)` the nodes are k/n, so the weights are h = 1/n inside and h/2 at the ends,
# enclosed in interval arithmetic. (Until 2026-11-30 every weight was 1/(n + 1).)
function _hatnp_weights(B::HatNP, ::Type{T} = Float64) where {T}
    m = length(B)
    p = B.p
    if p isa AbstractRange
        h = interval(T, 1) / interval(T, m - 1)
        return [i == 1 || i == m ? h / 2 : h for i = 1:m]
    end
    q = interval.(T, p)
    return [(q[min(i + 1, m)] - q[max(i - 1, 1)]) / 2 for i = 1:m]
end

integral_covector(B::HatNP) = _hatnp_weights(B)'

function one_vector(B::HatNP)
    return ones(length(B))
end


"""
Return the range of indices of the elements of the basis whose support intersects
with the given dual element (i.e., a pair (y, absT')).
The range may end with length(B)+1; this must be interpreted "mod length(B)":
it means that it intersects with the hat function peaked in 0 as well
(think for instance y = 0.9999).
"""
function nonzero_on(B::HatNP, dual_element)
    #@info typeof(dual_element)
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
    hi = min(hi + 1, length(B)) # because the hat centered in p[k] is also nonzero in the interval before

    if lo == 1 # 1:N+1 does not make sense and would mean that the first interval is counted twice
        hi = min(hi, length(B))
    end
    return (lo, hi)
end

"""
Given a preimage ```y``` of a point ```x```, this iterator returns
```\\phi_j(y)/T'(y) ```
"""
function Base.iterate(S::ProjectDualElement{T,DT}, state = S.j_min) where {T<:HatNP,DT}
    if state == S.j_max + 1
        return nothing
    end
    y, absT′ = S.dual_element
    j = state
    n = length(S.basis)

    return ((j, S.basis[mod(j, 1:n)](y) / absT′), state + 1)
end

strong_norm(B::HatNP{S,W}) where {S,W} = S
weak_norm(B::HatNP{S,W}) where {S,W} = W
aux_norm(B::HatNP) = L1

evaluate_integral(B::HatNP, i, T) = _hatnp_weights(B, T)[i]

# A basis of the average-zero vectors: with weights h/2, h, …, h, h/2 the vectors
# 2e₁ - eⱼ (1 < j < n) and e₁ - eₙ have integral exactly 0, and u = Σ cⱼ vⱼ has uⱼ = -cⱼ,
# so ‖c‖_∞ ≤ ‖u‖_∞ and the Linf norm of the images of these vectors bounds the operator
# norm on U⁰. (Until 2026-11-30 the vectors were e₁ - eⱼ, which are not average zero for
# these weights.) On non-equispaced nodes the ratio of the weights is not exact in floating
# point, and an ArgumentError is thrown.
function Base.iterate(S::AverageZero{<:HatNP}, state = 1)
    n = length(S.basis)
    S.basis.p isa AbstractRange || throw(ArgumentError(
        "AverageZero(::HatNP) is implemented for equispaced nodes (HatNP(n)) only"))
    if state == n
        return nothing
    end
    j = state + 1
    v = zeros(Float64, n)
    v[1] = j == n ? 1.0 : 2.0
    v[j] = -1
    return (v, state + 1)
end

Base.length(S::AverageZero{<:HatNP}) = length(S.basis) - 1

weak_projection_error(B::HatNP) = 0.5 ⊘₊ Float64(length(B) - 1, RoundDown)
aux_normalized_projection_error(B::HatNP) = 0.5 ⊘₊ Float64(length(B) - 1, RoundDown)
strong_weak_bound(B::HatNP) = 2.0 ⊗₊ Float64(length(B) - 1, RoundDown)
aux_weak_bound(B::HatNP) = 1.0
weak_by_strong_and_aux_bound(B::HatNP) = (1.0, 1.0)
opnormbound(B::HatNP, N::Type{Linf}, A::AbstractVecOrMat{S}) where {S} =
    opnormbound(N, A)
normbound(B::HatNP, N::Type{Linf}, v) = normbound(N, v)

function invariant_measure_strong_norm_bound(B::HatNP, D::Dynamic)
    A, B = basis_dfly(B, D)
    @assert A < 1.0
    return B ⊘₊ (1.0 ⊖₋ A)
end

struct HatNPDual <: Dual
    x::Vector{Interval} #TODO: a more generic type may be needed in future
    xlabel::Vector{Int}
    x′::Vector{Interval}
end

function HatNPDualBranch(y, br::MonotonicBranch, ylabel = 1:length(y); ϵ, max_iter)
    if is_increasing(br)
        endpoint_X = br.X[2]
        der = derivative(br.f)(endpoint_X)
        preim_der = preimages_and_derivatives(y, br, ylabel; ϵ, max_iter)
        return [preim_der[1]; endpoint_X],
        [preim_der[2]; length(preim_der[2]) + 1],
        [preim_der[3]; der]
    else
        # Decreasing branch: `preimages` returns the left end x[k] of the preimage of
        # the cell [y[l], y[l+1]], l = xlabel[k]; since the branch decreases, x[k] is
        # the preimage of the node y[l+1]. The node y[1] has preimage br.X[2].
        endpoint_X = br.X[2]
        der = derivative(br.f)(endpoint_X)
        preim_der = preimages_and_derivatives(y, br, ylabel; ϵ, max_iter)
        return [preim_der[1]; endpoint_X], [preim_der[2] .+ 1; 1], [preim_der[3]; der]
    end
end

# D::PwMap: the body needs `branches(D)`, and an untyped D made this method ambiguous with
# Dual(::Union{Chebyshev,HatNP}, ::ApproxInducedLSV) of InducedLSV.jl (Aqua, 2026-11-30)
function Dual(B::HatNP, D::PwMap; ϵ = 0.0, max_iter = 100)
    is_full_branch(D) || throw(ArgumentError("Dual(::HatNP, D) needs a full-branch map"))
    results =
        collect(HatNPDualBranch(B.p, b, 1:length(B.p)-1; ϵ, max_iter) for b in branches(D))
    x = vcat((result[1] for result in results)...)
    xlabel = vcat((result[2] for result in results)...)
    x′ = vcat((result[3] for result in results)...)
    return HatNPDual(x, xlabel, x′)
end

Base.length(dual::HatNPDual) = length(dual.x)
Base.eltype(dual::HatNPDual) =
    Tuple{eltype(dual.xlabel),Tuple{eltype(dual.x),eltype(dual.x′)}}
function Base.iterate(dual::HatNPDual, state = 1)
    if state <= length(dual.x)
        return ((dual.xlabel[state], (dual.x[state], abs(dual.x′[state]))), state + 1)
    else
        return nothing
    end
end

function change_of_basis(Bu::Ulam, Bh::HatNP, v::Vector{T}) where {T}
    @assert length(Bh) == length(Bu) + 1
    w = zeros(T, length(Bh))
    w[1] = v[1]
    for i = 2:length(Bu)
        w[i] = (v[i-1] + v[i]) / 2
    end
    w[end] = v[end]
    return w
end
