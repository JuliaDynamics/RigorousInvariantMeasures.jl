using IntervalArithmetic, LinearAlgebra

@doc raw"""
	Ulam{S,W,T}

Ulam basis on [0,1] associated to the partition
``p = \{x_0 = 0, x_1, \ldots, x_n=1\}``, measured in the strong norm `S` and the
weak norm `W`; the partition itself is the single field `p::T`.

The norm kinds are type parameters, as they are in [`Chebyshev`](@ref) and
[`FourierAnalytic`](@ref), so that a routine may dispatch on them. The Ulam space
carries two distinct variations, [`VarInterval`](@ref) and [`VarCircle`](@ref), and
which of the two a run bounds is a property of the basis rather than of the vector
handed to `normbound`; `strong_norm` reads the parameter and the estimates that
call it follow. The defaults are the pair the basis carried before the parameters
existed, `VarInterval` against `L1`.
"""
struct Ulam{S<:NormKind,W<:NormKind,T<:AbstractVector} <: Basis
    p::T
    # TODO: check in constructor that p is sorted, starts with 0 and ends with 1
end

Ulam{S,W}(p::T) where {S<:NormKind,W<:NormKind,T<:AbstractVector} = Ulam{S,W,T}(p)

"""
	Ulam(n::Integer; strong = VarInterval, weak = L1)
	Ulam(p::AbstractVector; strong = VarInterval, weak = L1)

Ulam basis on the partition of [0,1] into `n` equal cells, or on the partition `p`, measured
in the norms `strong` and `weak`.

`n` must be a power of two, and `p` the partition `0, 1/n, …, 1` with `n` a power of two:
then every point ``k/n`` and the width ``1/n`` are floating-point numbers, and
[`integral_covector`](@ref), which stores ``1/n`` computed in `Float64`, is exact.  Anything else throws an
`ArgumentError`.
"""
Ulam(n::Integer; strong::Type{<:NormKind} = VarInterval, weak::Type{<:NormKind} = L1) =
    Ulam(LinRange(0.0, 1.0, n + 1); strong, weak)

Ulam(
    p::AbstractVector;
    strong::Type{<:NormKind} = VarInterval,
    weak::Type{<:NormKind} = L1,
) = Ulam{strong,weak}(_check_dyadic_partition(p, "Ulam"))

@doc raw"""
	Base.length(B::Ulam)
Returns the size of the Ulam basis (the size of the underlying vector -1)
"""
Base.length(B::Ulam) = length(B.p) - 1

@doc raw"""
	Base.getindex(B::Ulam, i::Int)
Returns the i-th element of the Ulam basis as a function.

# Example

```jldoctest
julia> using RigorousInvariantMeasures

julia> B = Ulam(16)
Ulam{VarInterval, L1, LinRange{Float64, Int64}}(LinRange{Float64}(0.0, 1.0, 17))

julia> B[1](1/32)
1

julia> B[2](1/32)
0
```

"""
function Base.getindex(B::Ulam, i::Int)
    return x -> (B.p[i] <= x < B.p[i+1] ? 1 : 0)
end

function is_dual_element_empty(::Ulam, d)
    return isempty_interval(d[1]) || isempty_interval(d[2])
end

#Base.length(S::DualComposedWithDynamic{<:Ulam, <:Dynamic}) = length(S.basis) * nbranches(S.dynamic)

# """
# Returns dual elements which are pairs (i, (a,b))
# i is an interval index, and (a,b) are the endpoints of its preimage
# """
# function Base.iterate(S::DualComposedWithDynamic{<:Ulam, <:Dynamic}, state = (1, 1, nothing))
# 	# a = preim(S.dynamic, k, S.basis.p[i], S.ϵ) is cached in the state (when i \neq 1)
# 	i, k, a = state

# 	if k == nbranches(S.dynamic)+1
# 		return nothing
# 	end

# 	if a == nothing
# 		@assert i==1
# 		a = preim(S.dynamic, k, S.basis.p[i], S.ϵ)
# 	end

# 	# a = preim(S.dynamic, k, S.basis.p[i], S.ϵ) # moved into state
# 	b = preim(S.dynamic, k, S.basis.p[i+1], S.ϵ)

# 	if isempty_interval(a) && !isempty_interval(b)
# 		ep = endpoints(S.dynamic)
# 		if orientation(S.dynamic, k) > 0
# 			a = convert(typeof(b), ep[k])
# 		else
# 			a = convert(typeof(b), ep[k+1])
# 		end
# 	elseif isempty_interval(b) && !isempty_interval(a)
# 		ep = endpoints(S.dynamic)
# 		if orientation(S.dynamic, k) > 0
# 			b = convert(typeof(a), ep[k+1])
# 		else
# 			b = convert(typeof(a), ep[k])
# 		end
# 	end

# 	if i == length(S.basis)
# 		return ((i, (a, b)), (1, k+1, nothing))
# 	else
# 		return ((i, (a, b)), (i+1, k, b))
# 	end
# end

# Base.eltype(f::DualComposedWithDynamic{<:Ulam, <:Dynamic}) = Tuple{Int64,Tuple{Interval{Float64},Interval{Float64}}}

"""
	nonzero_on(B::Ulam, (a, b))

Returns the indices of the elements of the Ulam basis that intersect with the interval y
We do not assume an order of a and b; this should not matter unless
the preimages are computed with very low accuracy.
We assume, though, that y comes from the (possibly inexact) numerical approximation
of an interval in ``[0,1]``, i.e., we restrict to ``y \\cap [0,1]``
"""
function nonzero_on(B::Ulam, (a, b))
    y = hull(a, b)

    # finds in which semi-open interval [p[k], p[k+1]) inf(y) and sup(y) fall
    # IA 1.0: inf/sup may return -0.0 for an interval starting at 0; that breaks
    # `searchsortedlast` (cf. the `iszero(a) && (a = zero(a))` guard in Preimages.jl).
    nz(x) = iszero(x) ? zero(x) : x
    lo = searchsortedlast(B.p, nz(inf(y)))
    hi = searchsortedlast(B.p, nz(sup(y)))

    # they may be n+1 if sup(y)==1
    lo = clamp(lo, 1, length(B))
    hi = clamp(hi, 1, length(B))

    return (lo, hi)
end

"""
	relative_measure((a,b)::Tuple{<:Interval,<:Interval}, (c,d)::Tuple{<:Interval,<:Interval})

Relative measure of the intersection of (a,b) wrt the whole interval (c,d)
Assumes that a,b and c,d are sorted correctly
"""
function relative_measure(
    (a, b)::Tuple{<:Interval,<:Interval},
    (c, d)::Tuple{<:Interval,<:Interval},
)
    # this is a bit lazy because we could compute orientations and tell which is which
    # but it won't matter unless a,b are computed with very low precision
    a, b = min(a, b), max(a, b)

    lower = max(a, c)
    upper = min(b, d)
    intersection = max(upper - lower, 0) / (d - c)
    return intersection
end

"""
Given a preimage of an interval ```I_i```, this iterator returns
its relative intersection with all the elements of the Ulam basis that
have nonzero intersection with it
"""
function Base.iterate(S::ProjectDualElement{BT,DT}, state = S.j_min) where {BT<:Ulam,DT}
    if state == S.j_max + 1
        return nothing
    end
    j = state
    x = relative_measure(S.dual_element, (interval(S.basis.p[j]), interval(S.basis.p[j+1])))
    return (j, x), state + 1
end
Base.eltype(f::ProjectDualElement{<:Ulam,DT}) where {DT} = Tuple{Int64,Interval{Float64}}

evaluate(B::Ulam, i, x) = (x > (i - 1) / length(B)) && (x < i / length(B)) ? 1 : 0

evaluate_integral(B::Ulam, i, T::Type) = T(1) / length(B)

"""
	iterate(S::AverageZero{<:Ulam}, state = 1)

Return the elements of the basis of average ``0`` functions in the Ulam 
Basis
"""
function Base.iterate(S::AverageZero{<:Ulam}, state = 1)
    n = length(S.basis)
    if state == n
        return nothing
    end
    v = zeros(Float64, n)
    v[1] = 1
    v[state+1] = -1
    return (v, state + 1)
end

"""
	Base.length(S::AverageZero{Ulam})

Return the size of the Average Zero space
"""
Base.length(S::AverageZero{<:Ulam}) = length(S.basis) - 1

is_refinement(Bf::Ulam, Bc::Ulam) = Bc.p ⊆ Bf.p

function integral_covector(B::Ulam)
    n = length(B)
    return 1 / n * ones(Interval{Float64}, n)'
end

is_integral_preserving(B::Ulam) = true

function one_vector(B::Ulam)
    return ones(length(B))
end

strong_norm(B::Ulam{S,W}) where {S,W} = S
weak_norm(B::Ulam{S,W}) where {S,W} = W
aux_norm(B::Ulam) = L1

# See BasisDefinition for docs on these constants
# These must be rounded up correctly!

weak_projection_error(B::Ulam) = 0.5 ⊘₊ Float64(length(B), RoundDown)
aux_normalized_projection_error(B::Ulam) = 0.0
@doc raw"""
    strong_weak_bound(B::Ulam)

The constant ``M_{1n}`` of ``\|v\|_s \le M_{1n}\|v\|_{L^1}`` for ``v`` in the Ulam space,
equal to ``2/\min_i h_i`` with ``h_i = x_{i+1}-x_i``, and so to ``2n`` on the equispaced
partition.

Each jump of ``\varphi_v = \sum_i v_i\chi_{[x_i,x_{i+1})}`` is bounded by the two values it
separates, so the cyclic sum gives
``\mathrm{Var}_{S^1}(\varphi_v) = \sum_i|v_{i+1}-v_i| \le 2\sum_i|v_i| \le
2\|\varphi_v\|_{L^1}/\min_i h_i``, and [`VarInterval`](@ref) has one jump fewer, so the same
constant serves both; it is attained in both, on the equispaced partition, by the vector
carrying ``+1`` and ``-1`` on two cells sharing no boundary and ``0`` elsewhere. That vector
has average zero, so the constant is sharp on the subspace of average zero as well, which is
where [`norms_of_powers_dfly`](@ref) applies it.

It was ``n`` until 2026-11-07, smaller than the variation of that vector by a factor two.
"""
strong_weak_bound(B::Ulam) = 2.0 ⊘₊ minimum(B.p[i+1] ⊖₋ B.p[i] for i = 1:length(B))
aux_weak_bound(B::Ulam) = 1.0
weak_by_strong_and_aux_bound(B::Ulam) = (0.0, 1.0)
bound_weak_norm_from_linalg_norm(B::Ulam) = (1.0, 0.0)
bound_linalg_norm_L1_from_weak(B::Ulam) = 1.0
bound_linalg_norm_L∞_from_weak(B::Ulam) = Float64(length(B), RoundUp)
bound_weak_norm_abstract(B::Ulam, D = nothing; dfly_coefficients = nothing) = 1.0

opnormbound(B::Ulam, N::Type{L1}, A::AbstractVecOrMat{S}) where {S} = opnormbound(N, A)
#opnormbound(B::Ulam, N::Type{L1}, Q::IntegralPreservingDiscretizedOperator) = opnormbound(N, Q.L)
normbound(B::Ulam, N::Type{L1}, v) = normbound(N, v)

# Weak norm = L¹, dual = L^∞. For Ulam, v[i] is the constant value of the
# reconstruction on cell i, so ‖φ_v‖_{L^∞} = max_i |v[i]|.
weak_dual_norm_bound(B::Ulam, v::AbstractVector) = maximum(abs, v)


@doc raw"""
    integral_pairing(ϕ::Observable{<:Ulam}, ρ::AbstractVector, ρ_w_error;
                     ρ_dual_weak_bound = …)

For Ulam the pairing simplifies: ``ρ_N`` is piecewise constant and
``ϕ.v[i] = N\,\int_{I_i} ϕ\,dx`` is `N` times the exact cell integral, so

```math
\frac{1}{N}\sum_i ϕ.v[i]\,ρ_N[i]
\;=\; \sum_i ρ_N[i]\,\int_{I_i} ϕ\,dx
\;=\; \int_0^1 ϕ\,ρ_N\,dx.
```

There is no projection-error term ``\|ϕ - ϕ_N\|_w\,\|ρ_N\|_{w^*}`` to add
here — the discrete pairing already equals ``\int ϕ\,ρ_N`` exactly
(modulo floating-point rounding, which interval lifting of `ρ` covers).
The only error contribution is from ``ρ \neq ρ_N``:
``|\int ϕ\,(ρ - ρ_N)\,dx| \leq \|ϕ\|_{L^∞}\,\|ρ - ρ_N\|_{L^1}``.

The `ρ_dual_weak_bound` kwarg is accepted for API symmetry with the
Fourier method but is unused for Ulam.
"""
function integral_pairing(
    ϕ::Observable{<:Ulam},
    ρ::AbstractVector,
    ρ_w_error;
    ρ_dual_weak_bound = nothing,
)
    @assert length(ϕ.v) == length(ρ)
    ρi = _lift_to_interval(ρ)
    val = (transpose(ϕ.v) * ρi) / interval(length(ϕ.B))
    err = sup(ϕ.weak_dual_bound) * ρ_w_error
    return val + interval(-err, err)
end

@doc raw"""
    p1 * p2  for two `ProjectedFunction{<:Ulam}` on the same basis

Componentwise multiplication of the cell-value vectors. For Ulam each
``p_i.v`` is the cell-value vector of the piecewise-constant
reconstruction; their pointwise product is again piecewise-constant on
the same partition with cell value ``p_1.v[i] \cdot p_2.v[i]``.

Bounds combine via Hölder:
```math
\|fg - φ_{p_1}φ_{p_2}\|_{L^1}
  \;\leq\; \|f\|_{L^∞}\,\|g - φ_{p_2}\|_{L^1}
        + \|φ_{p_2}\|_{L^∞}\,\|f - φ_{p_1}\|_{L^1}
```

so

    weak_dual_bound = p1.weak_dual_bound * p2.weak_dual_bound
    proj_error =
        p1.weak_dual_bound * p2.proj_error
        + p2.weak_dual_bound * p1.proj_error
"""
function Base.:*(
    p1::RigorousInvariantMeasures.ProjectedFunction{<:Ulam},
    p2::RigorousInvariantMeasures.ProjectedFunction{<:Ulam},
)
    @assert length(p1.v) == length(p2.v) "Multiplication requires same length"
    return RigorousInvariantMeasures.ProjectedFunction(
        p1.B,
        p1.v .* p2.v,
        RigorousInvariantMeasures._mul_bound(p1.weak_dual_bound, p2.weak_dual_bound),
        RigorousInvariantMeasures._add_bound(
            RigorousInvariantMeasures._mul_bound(p1.weak_dual_bound, p2.proj_error),
            RigorousInvariantMeasures._mul_bound(p2.weak_dual_bound, p1.proj_error),
        ),
    )
end

"""
    invariant_measure_strong_norm_bound(B::Ulam, D::Dynamic; dfly_coefficients)

The a priori bound `B/(1-A)` on the strong norm of the invariant density, in the strong
norm of `dfly_coefficients`: a pair stated for `VarCircle` bounds the variation on the
circle, which also bounds the variation on the interval, while a pair stated for
`VarInterval` bounds only the latter.
"""
function invariant_measure_strong_norm_bound(
    B::Ulam,
    D::Dynamic;
    dfly_coefficients = basis_dfly(B, D),
)
    check_dfly_coefficients(B, D, dfly_coefficients; dominating = true)
    return _fixed_point_strong_bound(dfly_coefficients)
end

struct UlamDual <: Dual
    x::Vector{Interval} #TODO: a more generic type may be needed in future
    xlabel::Vector{Int}
    lastpoint::Interval
end
Dual(B::Ulam, D; ϵ, max_iter) =
    UlamDual(preimages(B.p, D, 1:length(B.p)-1; ϵ, max_iter)..., domain(D)[end])

Base.length(dual::UlamDual) = length(dual.x)
Base.eltype(dual::UlamDual) =
    Tuple{eltype(dual.xlabel),Tuple{eltype(dual.x),eltype(dual.x)}}
function Base.iterate(dual::UlamDual, state = 1)
    n = length(dual.x)
    if state < n
        return (dual.xlabel[state], (dual.x[state], dual.x[state+1])), state + 1
    elseif state == n
        return (dual.xlabel[n], (dual.x[n], dual.lastpoint)), state + 1
    else
        return nothing
    end
end

@doc raw"""
    normbound(B::Ulam, ::Type{VarInterval}, v)

Rigorous upper bound for the total variation on the interval of the
piecewise-constant function on ``[0,1]`` with Ulam coefficients `v` (its variation
is exactly ``\sum_j |v_{j+1}-v_j|``; the sum is evaluated in interval arithmetic).
The jump across the two endpoints of the domain is not counted; see
[`VarCircle`](@ref) for the norm that counts it.
"""
function normbound(B::Ulam, ::Type{VarInterval}, v)
    return sup(sum(abs(interval(v[i+1]) - interval(v[i])) for i = 1:length(v)-1))
end

@doc raw"""
    normbound(B::Ulam, ::Type{VarCircle}, v)

Rigorous upper bound for the total variation on the circle of the piecewise-constant
function with Ulam coefficients `v`, which is exactly
``\sum_j |v_{j+1}-v_j| + |v_1-v_n|``, the last term being the jump across the
identified endpoints of ``[0,1]``; the sum is evaluated in interval arithmetic.
"""
function normbound(B::Ulam, ::Type{VarCircle}, v)
    n = length(v)
    n == 1 && return 0.0
    s = sum(abs(interval(v[i+1]) - interval(v[i])) for i = 1:n-1)
    return sup(s + abs(interval(v[1]) - interval(v[n])))
end

@doc raw"""
    projection_defect_coefficients(B::Ulam, D::Dynamic; dfly_coefficients)

Sharp Ulam discretization-defect constants ``(c_s, c_w) = (1 + A,\; B)``, i.e.

```math
\|(L - Q_h)\,v\|_{L^1} \le K_h\big[(1+A)\,\mathrm{Var}(v) + B\|v\|_{L^1}\big],
\qquad K_h = 1/(2n).
```

*Proof.*  For Ulam the projection ``\Pi`` is the conditional expectation on
the cells, so ``\|\Pi\|_{L^1} \le 1``, ``\|(I-\Pi)g\|_{L^1} \le K_h
\mathrm{Var}(g)``, the discretized operator is integral preserving
(``Q_h = \Pi L \Pi``, no correction term), and ``\|L\|_{L^1} \le 1``.
Decomposing ``L - Q_h = (I-\Pi)L + \Pi L(I-\Pi)`` (on the range of ``\Pi``
the second term even vanishes):

```math
\|(I-\Pi)Lv\|_{L^1} \le K_h \mathrm{Var}(Lv) \le K_h(A\,\mathrm{Var}(v) + B\|v\|_{L^1}),
\qquad
\|\Pi L(I-\Pi)v\|_{L^1} \le \|(I-\Pi)v\|_{L^1} \le K_h \mathrm{Var}(v). \qquad\square
```

This improves the generic compatible-discretization constants
``(2(\|L\|_w+A), 2B)`` of [GalatoloEtAl2023; Lemma 3.5](@cite) by roughly a factor ``4``.
"""
function projection_defect_coefficients(
    B::Ulam,
    D::Dynamic;
    dfly_coefficients = basis_dfly(B, D),
    normL = nothing,   # unused; kept for interface uniformity
)
    check_dfly_coefficients(B, D, dfly_coefficients)
    A = interval(dfly_coefficients[1])
    Bd = interval(dfly_coefficients[2])
    return (1 + A, Bd)
end
