"""
Functions to estimate Q|_{U^0}. See our paper for details.
"""

using LinearAlgebra
using SparseArrays

export norms_of_powers_noise, correlation_sequence_noise, noise_step, NoiseStepBound,
    norms_of_powers_recursive_noise

"""
    NoisyOperator(Q::DiscretizedOperator, K::NoiseKernel)

The discretized annealed operator `K ∘ Q`: the transfer operator `Q` followed by the noise
kernel `K`, on the basis of both. [`powernormbounds`](@ref), [`finepowernormbounds`](@ref),
[`invariant_vector`](@ref), [`residualbound`](@ref) and [`distance_from_invariant`](@ref)
dispatch on it; `QK * v` is `K * (Q * v)`.
"""
struct NoisyOperator{TQ<:DiscretizedOperator,TK<:NoiseKernel}
    Q::TQ
    K::TK
end

Base.:*(QK::NoisyOperator, v::AbstractVector) = QK.K * (QK.Q * v)

"""
    NoiseStepBound(map_rounding, map_norm, noise_rounding, noise_norm)

The four constants of the a priori rounding bound of one step `v ← MK(Mv)`, with `M` the
midpoint of an integral-preserving `Q` (Galatolo, Nisoli, Numerical Remark 1 in §8.3 of
"An elementary approach to rigorous approximation of invariant measures", SIAM J. Appl.
Dyn. Syst. 13 (2014)): if `v` is within `ϵ` of the exact vector, the computed `M v` is within
`map_rounding ‖v‖ + map_norm ϵ` of the exact `Q v`, where `map_rounding = γ_z ‖M‖ + ‖rad Q‖`
and `map_norm ≥ ‖Q‖`; the noise step likewise, with `noise_rounding = γ_k ‖MK‖ + δ_k` and
`noise_norm ≥ ‖MK‖`. The norms are those `opnormbound` returns for the basis.
"""
struct NoiseStepBound{T}
    map_rounding::T
    map_norm::T
    noise_rounding::T
    noise_norm::T
end

function NoiseStepBound(B::Basis, N::Type{<:NormKind}, Q::DiscretizedOperator, MK::NoiseKernel)
    is_integral_preserving(Q) ||
        throw(ArgumentError("the step bound is written for an integral-preserving operator"))
    T = typeof(sup(zero(eltype(Q.L))))
    M = mid.(Q.L)
    δ = opnormbound(B, N, radius.(Q.L))
    γz = gamma(T, max_nonzeros_per_row(Q.L))
    nrmM = opnormbound(B, N, M)
    δₖ = opradius(N, MK)
    γₖ = gamma(T, nonzero_per_row(MK))
    nrm_MK = opnormbound(B, N, MK)
    return NoiseStepBound(γz ⊗₊ nrmM ⊕₊ δ, nrmM ⊕₊ δ, γₖ ⊗₊ nrm_MK ⊕₊ δₖ, nrm_MK ⊕₊ δₖ)
end

"""
    noise_step(B, N, M, MK, v, ϵ, nrmv, c::NoiseStepBound) -> (v, ϵ, nrmv)

One step `v ← MK(Mv)` in floating point, `nrmv ≥ ‖v‖` on entry, and the bound `ϵ` on the
distance from the exact iterate carried through it as in [`NoiseStepBound`](@ref); returns
the new vector, its error bound and an upper bound on its norm.
"""
function noise_step(B, N, M, MK, v, ϵ, nrmv, c::NoiseStepBound)
    v = M * v
    ϵ = c.map_rounding ⊗₊ nrmv ⊕₊ c.map_norm ⊗₊ ϵ
    nrmv = opnormbound(B, N, v)
    v = MK * v
    ϵ = c.noise_rounding ⊗₊ nrmv ⊕₊ c.noise_norm ⊗₊ ϵ
    return v, ϵ, opnormbound(B, N, v)
end

@doc raw"""
    correlation_sequence_noise(ϕ::ProjectedFunction{<:Ulam}, Q, MK, g, nlags; g_error = 0.0)

Enclosures of ``\int ϕ\, \tilde L^n g\, dm`` for ``n = 0, …, `nlags`-1``, where
``\tilde L = MK ∘ Q`` is the discretised annealed operator on the Ulam basis of `ϕ` and `Q`
is integral preserving. The iterates are computed in floating point on the midpoint of
`Q`, each within the bound of [`noise_step`](@ref) of the exact ``\tilde L^n g``, starting
from `g_error ≥ \|g_{\mathrm{exact}} - g\|_{L^1}`, and are paired with `ϕ` by
[`integral_pairing`](@ref), which charges ``\|ϕ\|_{L^∞}`` times that bound.

What is enclosed is the correlation of the *discretised* operator: the distance between
``\tilde L^n`` and the operator it discretises is not part of the result.
"""
function correlation_sequence_noise(ϕ::ProjectedFunction{<:Ulam}, Q::DiscretizedOperator,
                                    MK::NoiseKernel, g::AbstractVector, nlags::Integer;
                                    g_error::Real = 0.0)
    B = ϕ.B
    k = length(B)
    c = NoiseStepBound(B, L1, Q, MK)
    M = mid.(Q.L)
    v = collect(float.(g))
    # opnormbound counts Σ|vᵢ|, integral_pairing takes ∫|·| dm = Σ|vᵢ|/k
    ϵ = Float64(g_error, RoundUp) ⊗₊ Float64(k, RoundUp)
    nrmv = opnormbound(B, L1, v)
    C = Vector{typeof(interval(0.0))}(undef, nlags)
    for n = 1:nlags
        C[n] = integral_pairing(ϕ, v, ϵ ⊘₊ Float64(k, RoundDown))
        n < nlags && ((v, ϵ, nrmv) = noise_step(B, L1, M, MK, v, ϵ, nrmv, c))
    end
    return C
end

"""
    norms_of_powers_noise(B::Ulam, N, m, Q, MK, f; normv0, normQ)

Upper bounds on `‖(MK Q)^k|_{U⁰}‖`, `k = 1, …, m`, in the norm `N` as `opnormbound` counts
it, for an integral-preserving `Q` (every Ulam operator is). Each basis vector
`e₁ - e_{j+1}` of the zero-average space is iterated in floating point by
[`noise_step`](@ref), its rounding carried by [`NoiseStepBound`](@ref); the result is
the largest column norm plus its error, which bounds the norm on `U⁰` up to the factor
`2` lost in writing an element of `U⁰` in this basis. Callers should take the minimum
with the trivial bounds, as [`powernormbounds`](@ref) does on a `NoisyOperator`.

`f`, the integral covector, must be an interval vector with equal entries.
`normv0` and `normQ` may be passed to skip computing `‖e₁ - e_{j+1}‖` and `‖Q‖`.
"""
function norms_of_powers_noise(
    B::Ulam,
    N::Type{L1},
    m::Integer,
    Q::DiscretizedOperator,
    MK::NoiseKernel,
    f::AbstractArray;
    normv0::Real = -1.0, #used as "missing" value
    normQ::Real = -1.0,
)
    @assert eltype(f) <: Interval
    is_integral_preserving(Q) ||
        throw(ArgumentError("norms_of_powers_noise is written for an integral-preserving Q"))
    T = typeof(sup(zero(eltype(Q.L)))) # gets "Float64" from Q.L
    n = size(Q.L, 1)
    M = mid.(Q.L)

    c = NoiseStepBound(B, N, Q, MK)
    if normQ != -1.0
        c = NoiseStepBound(c.map_rounding, normQ, c.noise_rounding, c.noise_norm)
    end

    normcachers = [NormCacher{N}(B, n) for j = 1:m]
    v = zeros(T, n)
    for j = 1:n-1
        v .= zero(T)
        v[1] = one(T)
        v[j+1] = -one(T)
        nrmv = normv0 == -1.0 ? opnormbound(B, N, v) : normv0
        ϵ = zero(T)
        for k = 1:m
            v, ϵ, nrmv = noise_step(B, N, M, MK, v, ϵ, nrmv, c)
            add_column!(normcachers[k], v, ϵ)
        end
    end
    return map(get_norm, normcachers)
end

"""
    norms_of_powers_trivial_noise(B, N, Q, MK, m)

The bounds `‖(MK Q)^k‖ ≤ (‖Q‖‖MK‖ + δ)^k`, `k = 1, …, m`, on the whole space, with `δ` the
radius of `MK` ([`norms_of_powers_trivial`](@ref), rounded upward).
"""
function norms_of_powers_trivial_noise(
    B::Basis,
    N::Type{<:NormKind},
    Q::DiscretizedOperator,
    MK::NoiseKernel,
    m::Integer,
)
    δₖ = opradius(N, MK)
    nrm_MK = opnormbound(B, N, MK)
    # ‖(K Q)^k‖ ≤ (‖Q‖‖K‖ + δ)^k, the powers rounded upward
    return norms_of_powers_trivial(opnormbound(B, N, Q) ⊗₊ nrm_MK ⊕₊ δₖ, m)
end

"""
    _twogrid_norms(BKh, coarse_norms, trivial_norms)

The two-grid recursion of [`norms_of_powers_from_coarser_grid_noise`](@ref):
`fine[1] = trivial[1]` and
`fine[k+1] = C_k + BKh (1 + Σ_{i<k} C_i (T_{k-i} + T_{k-i-1}))`, `C_0 = T_0 = 1`,
with upward rounding, `C` the coarse norms and `T` the trivial bounds on the fine operator.
"""
function _twogrid_norms(BKh, coarse_norms::Vector, trivial_norms::Vector)
    m = length(coarse_norms)
    trivial_norms0(k::Integer) = k == 0 ? 1.0 : trivial_norms[k]
    coarse_norms0(k::Integer) = k == 0 ? 1.0 : coarse_norms[k]
    fine_norms = fill(NaN, m + 1)
    fine_norms[1] = trivial_norms0(1)
    for k = 1:m
        temp = 0.0
        for i = 0:k-1
            temp =
                temp ⊕₊
                coarse_norms0(i) ⊗₊ (trivial_norms0(k - i) ⊕₊ trivial_norms0(k - i - 1))
        end
        fine_norms[k+1] = coarse_norms0(k) ⊕₊ BKh ⊗₊ (temp ⊕₊ 1.0)
    end
    return fine_norms
end

"""
    norms_of_powers_from_coarser_grid_noise(fine_basis, coarse_basis, Q, NK, coarse_norms)

Bounds on the norms of the powers of the fine noisy operator on `U⁰` from `coarse_norms`
(Galatolo, Monge, Nisoli, Nonlinearity 33 (2020) 4237, Lemma 29), by [`_twogrid_norms`](@ref)
with `BKh` the product of the `dfly` constant of `NK` on the fine basis and
`weak_projection_error(coarse_basis)`, and the trivial bounds of the fine operator.
"""
function norms_of_powers_from_coarser_grid_noise(
    fine_basis::Ulam,
    coarse_basis::Ulam,
    Q::DiscretizedOperator,
    NK::NoiseKernel,
    coarse_norms::Vector,
)
    is_refinement(fine_basis, coarse_basis) ||
        throw(ArgumentError("the fine basis is not a refinement of the coarse basis"))
    m = length(coarse_norms)
    trivial_norms =
        norms_of_powers_trivial_noise(fine_basis, weak_norm(fine_basis), Q, NK, m + 1)
    _, B = basis_dfly(fine_basis, NK)
    return _twogrid_norms(B ⊗₊ weak_projection_error(coarse_basis), coarse_norms, trivial_norms)
end

"""
    powernormbounds(B, QK::NoisyOperator; threshold = 0.1, max_powers = 4096,
                    target = 1e-8, max_extend = 2^20)

Bounds on `‖(K Q)^k|_{U⁰}‖` for `k = 1, 2, …`, `QK = NoisyOperator(Q, K)`:
[`norms_of_powers_noise`](@ref) with `m` doubled from 8 until one bound is below
`threshold`, the minimum with the trivial bounds `(‖Q‖‖K‖ + δ)^k`, and the extension by
`C_{i+j} ≤ C_i C_j` ([`refine_norms_of_powers`](@ref)) until the last bound is below
`target`. Throws an `ArgumentError` if no bound is below `threshold` with `m ≤ max_powers`
computed powers, or the extension does not reach `target` within `max_extend` powers.
"""
function powernormbounds(B, QK::NoisyOperator; threshold = 0.1, max_powers::Integer = 4096,
                         target = 1e-8, max_extend::Integer = 2^20)
    Q, NK = QK.Q, QK.K
    m = 8
    computed_norms = []
    while true
        computed_norms =
            norms_of_powers_noise(B, weak_norm(B), m, Q, NK, integral_covector(B))
        if any(computed_norms .< threshold)
            break
        end
        2m <= max_powers || throw(ArgumentError(
            "no bound on the norm of a power of the noisy operator is below threshold = " *
            "$threshold over $m powers (smallest $(minimum(computed_norms))); raise max_powers"))
        m = 2 * m
    end
    trivial_norms = norms_of_powers_trivial_noise(B, weak_norm(B), Q, NK, m)
    norms = min.(trivial_norms, computed_norms)

    m_extend = 2 * m
    better_norms = []
    while true
        better_norms = refine_norms_of_powers(norms, m_extend)
        if better_norms[end] < target
            break
        end
        2m_extend <= max_extend || throw(ArgumentError(
            "the bounds extended to $m_extend powers end at $(better_norms[end]), not below " *
            "target = $target; raise max_extend"))
        m_extend = 2 * m_extend
    end

    return better_norms

end

"""
    finepowernormbounds(B, Bfine, QKfine::NoisyOperator, coarse_norms)

Bounds on the norms of the powers of the finer noisy operator `QKfine` on `U⁰`, from
`coarse_norms` computed for the coarser one on `B`: the minimum of the trivial bounds and
those of [`norms_of_powers_from_coarser_grid_noise`](@ref), extended by
`C_{i+j} ≤ C_i C_j` ([`refine_norms_of_powers`](@ref)).
"""
function finepowernormbounds(B, Bfine, QKfine::NoisyOperator, coarse_norms)
    Qfine, NKfine = QKfine.Q, QKfine.K
    m = length(coarse_norms)

    trivial_norms_fine =
        norms_of_powers_trivial_noise(Bfine, weak_norm(Bfine), Qfine, NKfine, m + 1)
    twogrid_norms_fine =
        norms_of_powers_from_coarser_grid_noise(Bfine, B, Qfine, NKfine, coarse_norms)

    norms_fine = min.(trivial_norms_fine, twogrid_norms_fine)

    better_norms_fine = refine_norms_of_powers(norms_fine, m + 1)
    return better_norms_fine
end

@doc raw"""
    norms_of_powers_recursive_noise(coarse_basis::Ulam, NK, coarse_norms; first = 1.0)

Bounds ``F_k ≥ \|Λ^k|_V\|_{L^1}``, ``k = 1, …, m+1`` with `m = length(coarse_norms)`, for
``Λ = σ N_ξ σ L σ``, where either ``σ = π_{δ'}`` is the Ulam projection of a refinement of
`coarse_basis` (``Λ`` the finer discretisation) or ``σ = \mathrm{Id}`` (``Λ`` the true
operator), from bounds ``C_k ≥ \|L_c^k|_V\|`` for the coarse ``L_c = π_δ N_ξ π_δ L π_δ``:

```math
F_{n+1} \le C_n F_1 + \frac{δ}{ξ}\Bigl(F_n + \sum_{i=0}^{n-1} C_i \bigl(F_{n-1-i} + F_{n-i}\bigr)\Bigr),
\qquad C_0 = F_0 = 1,
```

with `first` ``≥ F_1`` and ``δ/ξ`` the product of `weak_projection_error(coarse_basis)` and the
`dfly` constant of `NK`, i.e. ``\|(π_δ - 1)N_ξ\|_{L^1}`` and ``\|N_ξ(π_δ - 1)\|_{L^1}``
(Galatolo, Monge, Nisoli, Nonlinearity 33 (2020) 4237, (17)-(18)).

This is Lemma 29 with (36) there, keeping the norms of ``Λ^j`` where the proof bounds them
by ``1``: ``L_c^n N_σ - Λ^n N_σ`` telescopes, with ``A = π_δ N_ξ π_δ L``, into
``\sum_i A^i π_δ N_ξ [π_δ L π_δ - σ L σ] N_ξ σ (L σ N_σ)^{n-1-i} + (π_δ - σ) N_ξ σ (L σ N_σ)^n``,
``π_δ L π_δ - σ L σ = π_δ L (π_δ - σ) + (π_δ - σ) L σ`` and ``π_δ - σ = (π_δ - 1)σ``; on
``v = Lσu``, ``u ∈ V``, the factors ``(L σ N_σ)^j v = L σ Λ^j u`` are bounded by ``F_j``.
With every ``F_j = 1`` it is the bound of [`norms_of_powers_from_coarser_grid_noise`](@ref);
each ``F_{n+1}`` is also capped by ``F_n F_1``, and the result is extended by
``F_{i+j} ≤ F_i F_j`` ([`refine_norms_of_powers`](@ref)).
"""
function norms_of_powers_recursive_noise(coarse_basis::Ulam, NK::NoiseKernel,
                                         coarse_norms::Vector; first::Real = 1.0)
    _, Bv = basis_dfly(coarse_basis, NK)
    return norms_of_powers_recursive_noise(Bv ⊗₊ weak_projection_error(coarse_basis), coarse_norms; first)
end

@doc raw"""
    norms_of_powers_recursive_noise(δξ::Real, coarse_norms; first = 1.0)
    norms_of_powers_recursive_noise(a::Real, b::Real, coarse_norms; first = 1.0)

The recursion of the method above with its constants given, for a discretisation in any
dimension, with ``a ≥ \|(π_δ - 1) N_ξ\|_{L^1}`` and ``b ≥ \|N_ξ (π_δ - 1)\|_{L^1}`` kept apart:

```math
F_{n+1} \le C_n F_1 + a F_n + \sum_{i=0}^{n-1} C_i \bigl(a F_{n-1-i} + b F_{n-i}\bigr),
\qquad C_0 = F_0 = 1.
```

The telescoping of the method above meets the projection difference as ``(π_δ - σ) N_ξ σ`` (in
its last term and in the first half of each ``π_δ L π_δ - σ L σ = π_δ L(π_δ - σ) + (π_δ - σ) L σ``)
and as ``N_ξ (π_δ - σ)`` (in the second half); for ``σ`` the Ulam projection of a refinement, or the
identity, ``π_δ - σ = σ(π_δ - 1) = (π_δ - 1)σ`` and ``σ`` is an ``L^1`` contraction, so the first form
costs ``a`` and the second ``b``.  With `δξ` alone, `a = b = δξ`; on the one-dimensional Ulam basis
the method above takes the product of `weak_projection_error(coarse_basis)` and the `dfly`
constant of the kernel.  Each ``F_{n+1}`` is also capped by ``F_n F_1``, and the result is extended
by ``F_{i+j} ≤ F_i F_j``.  Rounded upward.
"""
norms_of_powers_recursive_noise(δξ::Real, coarse_norms::Vector; first::Real = 1.0) =
    norms_of_powers_recursive_noise(δξ, δξ, coarse_norms; first)

function norms_of_powers_recursive_noise(a::Real, b::Real, coarse_norms::Vector; first::Real = 1.0)
    a >= 0 && b >= 0 || throw(ArgumentError("the constants a = $a, b = $b must be nonnegative"))
    a, b = Float64(a, RoundUp), Float64(b, RoundUp)
    m = length(coarse_norms)
    C(k) = k == 0 ? 1.0 : coarse_norms[k]
    F = fill(NaN, m + 1)
    F0(k) = k == 0 ? 1.0 : F[k]
    F[1] = Float64(first, RoundUp)
    for n = 1:m
        s = a ⊗₊ F0(n)
        for i = 0:n-1
            s = s ⊕₊ C(i) ⊗₊ (a ⊗₊ F0(n - 1 - i) ⊕₊ b ⊗₊ F0(n - i))
        end
        F[n+1] = min(C(n) ⊗₊ F[1] ⊕₊ s, F[n] ⊗₊ F[1])
    end
    return refine_norms_of_powers(F, m + 1)
end

"""
    abstractpowernormboundsnoise(B, NK, coarse_norms; m = length(coarse_norms))

The two-grid bounds of [`norms_of_powers_from_coarser_grid_noise`](@ref) with every power of
the fine operator bounded by `1` (an `L¹` contraction) in place of its trivial bounds, and
the `dfly` constant of `NK` on `B`; capped by `1` and extended by `C_{i+j} ≤ C_i C_j`.
[`norms_of_powers_recursive_noise`](@ref) keeps those norms instead, and is at least as tight.
"""
function abstractpowernormboundsnoise(B, NK, coarse_norms; m = length(coarse_norms))
    _, Bv = basis_dfly(B, NK)
    abstract_norms = _twogrid_norms(Bv ⊗₊ weak_projection_error(B), coarse_norms,
                                    ones(length(coarse_norms) + 1))
    return refine_norms_of_powers(min.(ones(m + 1), abstract_norms), m + 1)
end

"""
    invariant_vector(B, QK::NoisyOperator; iter = 10)

A floating-point approximation of the fixed point of `QK`, by `iter` steps of the power
iteration from `one_vector(B)` on the midpoint of `QK.Q`, normalized so that
`integral_covector(B) * w ≈ 1`. Not certified: the certified distance from the fixed point
is [`distance_from_invariant`](@ref).
"""
function invariant_vector(B::Basis, QK::NoisyOperator; iter = 10)
    mQ = mid(QK.Q)
    v = one_vector(B)
    for _ = 1:iter
        v = mQ * v
        v = QK.K * v
    end
    v = v ./ (mid.(integral_covector(B)) * v)
    return v
end

"""
    residualbound(B, N, QK::NoisyOperator, w)

An upper bound on `‖K Q w - w‖` in the norm `N`, `QK = NoisyOperator(Q, K)`: `Q w` is
formed in interval arithmetic, and `K` applied to the interval vector encloses the exact
product (the `mul!` methods of the kernels).
"""
function residualbound(B::Basis, N::Type{<:NormKind}, QK::NoisyOperator, w::AbstractVector)
    v = QK.K * (QK.Q * w)
    return normbound(B, N, v - w)
end

"""
    distance_from_invariant(B, QK::NoisyOperator, w, norms; ε₁, ε₂, normQ)

A certified bound on the distance in the weak norm of `B` between `w` and the fixed point of
`QK` normalized to integral 1, from `norms[k] ≥ ‖QK^k|_{U⁰}‖`; `ε₁` bounds the residual
([`residualbound`](@ref)), `ε₂` the normalization defect of `w`.
"""
function distance_from_invariant(
    B::Basis,
    QK::NoisyOperator,
    w::AbstractVector,
    norms::Vector;
    ε₁::Float64 = residualbound(B, weak_norm(B), QK, w),
    ε₂::Float64 = mag(integral_covector(B) * w - 1),
    normQ::Float64 = opnormbound(B, weak_norm(B), QK.Q),
)
    NK = QK.K
    ε₂ <= 1e-8 || throw(ArgumentError(
        "w is not normalized: |∫w - 1| ≤ ε₂ = $ε₂ > 1e-8; normalize it so that integral_covector(B) * w ≈ 1"))
    _, us = basis_dfly(B, NK)
    Cs = infinite_sum_norms(norms)
    Kh = weak_projection_error(B)
    normw = normbound(B, weak_norm(B), w)

    return Cs ⊗₊ (2.0 ⊗₊ Kh ⊗₊ (1.0 ⊕₊ normQ) ⊗₊ us ⊕₊ ε₁ ⊘₊ (1.0 ⊖₋ ε₂)) ⊕₊
           ε₂ ⊘₊ (1.0 ⊖₋ ε₂) ⊗₊ normw
end

# The names of the noise pipeline before `NoisyOperator`; kept for one release.
function powernormboundsnoise(B; Q::DiscretizedOperator, NK::NoiseKernel, threshold = 0.1)
    Base.depwarn("powernormboundsnoise(B; Q, NK) is deprecated, use " *
                 "powernormbounds(B, NoisyOperator(Q, NK))", :powernormboundsnoise)
    return powernormbounds(B, NoisyOperator(Q, NK); threshold)
end
function finepowernormboundsnoise(B, Bfine, coarse_norms; Qfine::DiscretizedOperator,
                                  NKfine::NoiseKernel)
    Base.depwarn("finepowernormboundsnoise(B, Bfine, norms; Qfine, NKfine) is deprecated, use " *
                 "finepowernormbounds(B, Bfine, NoisyOperator(Qfine, NKfine), norms)",
                 :finepowernormboundsnoise)
    return finepowernormbounds(B, Bfine, NoisyOperator(Qfine, NKfine), coarse_norms)
end
function invariant_vector_noise(B::Basis, Q::DiscretizedOperator, NK::NoiseKernel;
                                tol = 0.0, iter = 10)
    Base.depwarn("invariant_vector_noise(B, Q, NK) is deprecated, use " *
                 "invariant_vector(B, NoisyOperator(Q, NK))", :invariant_vector_noise)
    return invariant_vector(B, NoisyOperator(Q, NK); iter)
end
function residualboundnoise(B::Basis, N::Type{<:NormKind}, Q::DiscretizedOperator,
                            NK::NoiseKernel, w::AbstractVector)
    Base.depwarn("residualboundnoise(B, N, Q, NK, w) is deprecated, use " *
                 "residualbound(B, N, NoisyOperator(Q, NK), w)", :residualboundnoise)
    return residualbound(B, N, NoisyOperator(Q, NK), w)
end
function distance_from_invariant_noise(B::Basis, Q::DiscretizedOperator, NK::NoiseKernel,
                                       w::AbstractVector, norms::Vector; kwargs...)
    Base.depwarn("distance_from_invariant_noise(B, Q, NK, w, norms) is deprecated, use " *
                 "distance_from_invariant(B, NoisyOperator(Q, NK), w, norms)",
                 :distance_from_invariant_noise)
    return distance_from_invariant(B, NoisyOperator(Q, NK), w, norms; kwargs...)
end
