using IntervalArithmetic
using ..RigorousInvariantMeasures: MonotonicBranch, PwMap, Dual, C1, NormCacher, Aη, W, L2, NormKind, WeightedSobolev
import ..RigorousInvariantMeasures: derivative
using LinearAlgebra

export FourierAnalytic

# we will store the Fourier expansion in the following way,
# to make it as coherent possible as the output of the FFT
# [0:N; -N:-1]

@doc raw"""
    FourierAnalytic(k::Integer, n::Integer; η = 0.1, T = Float64)
    FourierAnalytic(p::AbstractVector, k::Integer)
    FourierAnalytic(k_freq::Integer, n::Integer, ::Type{W{j,l}}; T = Float64)

Fourier basis of ``2k+1`` frequencies, collocated at `n` points, for densities
that are **analytic on a strip**. Coefficients are stored in FFT order,
``[0:k; -k:-1]``.

The strong norm defaults to [`Aη`](@ref)`(η)` — the weighted ``\ell^1`` norm on
a strip of half-width ``η`` — with [`L2`](@ref) as the weak norm; this is the
setting in which the analytic Lasota-Yorke inequality is proved. The third
constructor swaps the strong norm for the Sobolev `W{j,l}` seminorm instead.

W{1,1} Fourier bases are not supported: no projection error is derived for Sobolev order 1.
Use `Ulam` for ``W^{1,1}``/BV, or a Fourier basis with Sobolev order ``\ge 2`` and `L2`
weak norm, preferably `FourierAnalytic(k_freq, n, D::CircleMap, s)`, which builds it on the
weighted norm of the map.

Assembly requires the `FFTWExt` extension: load `FFTW` alongside this package,
or `assemble(B, D)` will raise a `MethodError`.
"""
struct FourierAnalytic{S<:NormKind,W<:NormKind,T<:AbstractVector} <: Fourier
    p::T
    k::Integer
    strong::S
    weak::W
end

Base.length(B::FourierAnalytic) = 2 * B.k + 1

# Default constructors (backward-compatible): Aη strong, L2 weak
function FourierAnalytic(k::Integer, n::Integer; η = 0.1, T = Float64)
    return FourierAnalytic(FourierPoints(n, T), k, Aη(η), L2())
end
function FourierAnalytic(p::AbstractVector, k::Integer)
    return FourierAnalytic(p, k, Aη(0.1), L2())
end

# Sobolev constructor
function FourierAnalytic(k_freq::Integer, n::Integer, ::Type{W{j,l}}; T = Float64) where {j,l}
    return FourierAnalytic(FourierPoints(n, T), k_freq, W{j,l}(), L2())
end

@doc raw"""
    FourierAnalytic(k_freq, n, a::WeightedSobolev; T = Float64)
    FourierAdjoint(k_freq, n, a::WeightedSobolev; T = Float64)
    FourierAnalytic(k_freq, n, D::CircleMap, s; A_target = nothing, T = Float64)
    FourierAdjoint(k_freq, n, D::CircleMap, s; A_target = nothing, T = Float64)

The Fourier basis of ``2k_{freq}+1`` frequencies on `n` points whose strong norm is the
weighted seminorm `a` of order ``s = a.k \ge 2``, [`WeightedSobolev`](@ref), and whose weak
norm is `L2`.

In the first two forms the weights are the caller's, `a = WeightedSobolev(s, [a_1, …, a_s])`,
and nothing needs Symbolics.  Lasota–Yorke constants estimated by hand are then passed to
the routines that use them as `dfly_coefficients = DFLYCoefficients(a, L1, A, B)`, and
[`check_dfly_coefficients`](@ref) throws if they are stated in another norm, or if the map
they are used with is not a [`CircleMap`](@ref) asserted ``C^s`` on the circle.

In the last two the weights are chosen for `D` by `WeightedSobolev(D, s; A_target)`, which
needs the Symbolics extension; without it they throw an `ArgumentError`.  The map must be a
`CircleMap` asserted ``C^s`` on the circle (`circle_smoothness(D) ≥ s`), which is what keeps
``Lf`` in ``W^{s,1}`` of the circle; the hypothesis is the caller's.
"""
function FourierAnalytic(k_freq::Integer, n::Integer, a::WeightedSobolev; T = Float64)
    _fourier_weighted_order(a)
    return FourierAnalytic(FourierPoints(n, T), k_freq, a, L2())
end
function FourierAnalytic(
    k_freq::Integer,
    n::Integer,
    D::CircleMap,
    s::Integer;
    A_target = nothing,
    T = Float64,
)
    _require_symbolics("FourierAnalytic")
    return FourierAnalytic(k_freq, n, _fourier_weighted_norm(D, s, A_target); T = T)
end

Base.show(io::IO, B::FourierAnalytic) =
    print(io, "FourierAnalytic on $(length(B.p)) points, freq $(B.k), strong=$(B.strong), weak=$(B.weak)")

###############################################################################
# Norm interface
###############################################################################

strong_norm(B::FourierAnalytic) = B.strong
weak_norm(B::FourierAnalytic) = typeof(B.weak)
aux_norm(B::FourierAnalytic) = L1

# --- Projection errors ---

# Aη strong norm: exponential decay of the Fourier tail.
#
# On the unit ball of ||f||_{Aη} = Σ|ĉ_k| e^{2πη|k|} we have |ĉ_k| ≤ e^{-2πη|k|},
# so the truncation error is
#
#     Σ_{|k|>N} |ĉ_k| ≤ Σ_{|k|>N} e^{-2πη|k|} = 2 e^{-2πη(N+1)} / (1 - e^{-2πη}),
#
# which DECAYS in N. This used to return exp(+2πNη) — the sign was flipped, so
# the "projection error" grew like e^{+2πηN} (2.9e17 at N=64, η=0.1, against the
# 3.4e-18 it should be). It went unnoticed because the placeholder Aη dfly
# returned B = 0, making invariant_measure_strong_norm_bound zero and killing the
# product it appears in.
function _aeta_tail_bound(B::FourierAnalytic{Aη})
    N = B.k
    η = interval(B.strong.η)
    q = exp(-2 * interval(pi) * η)
    return sup(2 * q^(N + 1) / (1 - q))
end

weak_projection_error(B::FourierAnalytic{Aη}) = _aeta_tail_bound(B)
aux_normalized_projection_error(B::FourierAnalytic{Aη}) = _aeta_tail_bound(B)

# W{k,l} and WeightedSobolev strong norms: per unit of ||f^(k)||_1, see
# `_fourier_sobolev_projection_error` in FourierCommon.jl. (Until 2026-11-25 this returned
# (2πN)^{-k} from ||f^(k)||_{L²} <= ||f||_{W^{k,1}}, which does not hold.)
weak_projection_error(B::FourierAnalytic{<:Union{W,WeightedSobolev}}) =
    _fourier_sobolev_projection_error(B)
aux_normalized_projection_error(B::FourierAnalytic{<:Union{W,WeightedSobolev}}) =
    _fourier_sobolev_projection_error(B)

# --- Strong-weak bound: ||v||_s ≤ M₁n · ||v||_{L²} ---

@doc raw"""
Return the weak-strong norm bound when restricted on the finite dimensional subspace.
For Aη, by Cauchy-Schwarz:
``||v||_{Aη} = \sum |ĉ_k| e^{2πη|k|} \leq (\sum e^{4πη|k|})^{1/2} \cdot ||ĉ||_{ℓ²}``
Geometric series: ``\sum_{|k|\leq N} e^{4πη|k|} = 1 + 2(e^{4πη} - e^{4πη(N+1)})/(1 - e^{4πη})``
"""
function strong_weak_bound(B::FourierAnalytic{Aη})
    k = B.k
    η = interval(B.strong.η)
    λ = 4 * interval(pi) * η

    # Sum of geometric series: 1 + 2*(e^λ - e^{λ(N+1)})/(1 - e^λ)
    # = 1 + 2*e^λ*(1 - e^{λN})/(1 - e^λ)
    geo_sum = 1 + 2 * exp(λ) * (1 - exp(λ * k)) / (1 - exp(λ))
    return sup(sqrt(geo_sum))
end

@doc raw"""
For W^{k,1}: Bernstein + Cauchy-Schwarz on [0,1]:
``||v^{(j)}||_{L¹} ≤ ||v^{(j)}||_{L²} ≤ (2πN)^j ||v||_{L²}``
Sum: ``M₁n = \sum_{j=0}^{k} (2πN)^j``
"""
function strong_weak_bound(B::FourierAnalytic{W{k,l}}) where {k,l}
    N = B.k
    M = interval(1.0)
    for j = 1:k
        M = M + (2 * interval(pi) * N)^j
    end
    return sup(M)
end


# WeightedSobolev: ||v||_a = Σ_{j>=1} a_j ||v^(j)||_1 <= Σ_{j>=1} a_j (2πK)^j ||v||_{L²}, from
# ||v^(j)||_{L¹} <= ||v^(j)||_{L²} <= (2πK)^j ||v||_{L²} on trigonometric polynomials of degree K.
function strong_weak_bound(B::FourierAnalytic{WeightedSobolev})
    M = interval(0.0)
    for (j, a) in enumerate(B.strong.a)
        M = M + interval(a) * (2 * interval(pi) * B.k)^j
    end
    return sup(M)
end

###############################################################################
# Dual and assembly (unchanged)
###############################################################################

struct FourierAnalyticDual <: Dual
    x::Vector{Interval} #TODO: a more generic type may be needed in future
    xlabel::Vector{Int}
    xp::Vector{Interval}
end

using ..RigorousInvariantMeasures: preimages_and_derivatives, is_full_branch, is_increasing, branches

# Each Fourier point y ∈ [0, 1) has exactly one preimage on a full increasing branch, so the
# preimages of all the points, branch by branch, are the whole dual.
function FourierAnalyticDualBranch(
    y,
    br::MonotonicBranch,
    ylabel = 1:length(y);
    ϵ,
    max_iter,
)
    return preimages_and_derivatives(y, br, ylabel; ϵ, max_iter)
end

# Full, increasing branches only. On any other branch the collocation terms above are wrong:
# a non-full branch leaves points without a preimage, and the decreasing case used to take the
# preimages of all but the last point and append the endpoint of the branch, an Ulam-style
# convention that does not fit the Fourier points. (Until 2026-11-30 the check was commented
# out and the wrong terms were computed.)
function Dual(B::FourierAnalytic, D::PwMap; ϵ, max_iter)
    is_full_branch(D) ||
        throw(ArgumentError("Dual(::FourierAnalytic, D) needs a full-branch map"))
    all(is_increasing, branches(D)) ||
        throw(ArgumentError("Dual(::FourierAnalytic, D) needs increasing branches"))
    results = collect(
        FourierAnalyticDualBranch(B.p, b, 1:length(B.p); ϵ, max_iter) for b in branches(D)
    )
    x = vcat((result[1] for result in results)...)
    xlabel = vcat((result[2] for result in results)...)
    xp = vcat((result[3] for result in results)...)
    return FourierAnalyticDual(x, xlabel, xp)
end

# Node `j` contributes ϕ(x_j)/|T'(x_j)| to entry `xlabel[j]`, so the weight is
# the (real) reciprocal derivative. Cf. `eval_on_dual` below.
dual_nodes(B::FourierAnalytic, computed_dual::FourierAnalyticDual) =
    (computed_dual.x, computed_dual.xlabel, [1 / abs(d) for d in computed_dual.xp])

function eval_on_dual(B::FourierAnalytic, computed_dual::FourierAnalyticDual, ϕ)

    x, labels, xp = computed_dual.x, computed_dual.xlabel, computed_dual.xp

    w = zeros(Complex{Interval{Float64}}, length(B.p))
    for j = 1:length(x)
        C = ϕ(x[j]) / abs(xp[j])
        if !isempty_interval(real(C)) && !isempty_interval(imag(C))
            w[labels[j]] += C
        end
    end

    return w

end

# assemble(::FourierAnalytic, D; …) is provided by the FFTWExt extension.
