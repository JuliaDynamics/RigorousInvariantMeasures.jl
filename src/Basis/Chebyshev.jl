@doc raw"""
    Chebyshev{S<:NormKind, WK<:NormKind, T<:AbstractVector} <: Basis

Chebyshev basis ``φ_i(x) = T_{i-1}(2x-1)`` on ``[0,1]``, carrying its strong and
weak norms as type parameters in the same style as
[`FourierAnalytic`](@ref).

Three weak norms are available:

- [`L2`](@ref), ``L^2(dx)``: the default, what `Chebyshev(n, k)` builds;
- `C1`, selected by `Chebyshev(n, k, C1)`: the setting of
  [NisoliTaylorCrush2023](@cite), whose Theorems 3.13 and 3.14 supply the projection errors
  used below;
- [`L2μ`](@ref), selected by `Chebyshev(n, k, L2μ)`: ``L^2(μ)`` for the arcsine measure
  ``dμ = dx/(π\sqrt{x(1-x)})``, against which the ``T_m`` are orthogonal, so that Parseval
  holds on the coefficients. Use [`l2_measure_conversion_bounds`](@ref) and
  [`gram_restrict_to_average_zero`](@ref) to move between ``L^2(μ)`` and ``L^2(dx)``.

The strong norm is ``W^{k,1}`` in each case.  For ``k \ge 2``, `dfly(W{k,1}, L1, D)`
states its constants in the weighted seminorm [`WeightedSobolev`](@ref)
``\sum_{j\ge1} a_j\|f^{(j)}\|_{L^1}``, not in the ``W^{k,1}`` norm the constants of this
basis assume; a basis built as `Chebyshev(p, k, WeightedSobolev(k, a), weak)` carries that
norm, and the constants derived for it so far are listed under
[`weak_by_strong_and_aux_bound`](@ref).
"""
struct Chebyshev{S<:NormKind,WK<:NormKind,T<:AbstractVector,G} <: Basis
    p::T
    k::Integer
    strong::S
    weak::WK
    # The EllipseGeometry the basis is built on, or `nothing`; set only by
    # `Chebyshev(n, G::EllipseGeometry)`.
    geometry::G
    # TODO: check in constructor that p is sorted, starts with 0 and ends with 1
end
Chebyshev(p::AbstractVector, k::Integer, strong::NormKind, weak::NormKind) =
    Chebyshev(p, k, strong, weak, nothing)

ChebCouples(n, T) = hcat(
    [
        Interval{T}(pi)
        (reverse([Interval{T}(0.0); [j * Interval{T}(pi) / n for j = 1:n-1]]))
    ],
    [
        Interval{T}(0.0)
        (reverse([Interval{T}(1.0); [cos(j * Interval{T}(pi) / n) for j = 1:n-1]]) .+ 1) / 2
    ],
)

ChebPoints(n, T) = ChebCouples(n, T)[:, 2]

# Strong W^{k,1}; weak L². As for FourierAnalytic the weak norm is L², but for
# `L2` here is L²(dx), the ambient measure of the rest of the package; `C1` is
# the legacy Nisoli-Taylor-Crush norm.
function Chebyshev(n::Integer, k::Integer, ::Type{WK} = L2; T = Float64) where {WK<:NormKind}
    return Chebyshev(ChebPoints(n, T), k, W{k,1}(), WK())
end
Chebyshev(p::AbstractVector, k::Integer, ::Type{WK} = L2) where {WK<:NormKind} =
    Chebyshev(p, k, W{k,1}(), WK())

# Analytic (Bernstein-ellipse) strong norm, weak L2 — the Chebyshev counterpart
# of `FourierAnalytic(k, n; η)`. `k` is unused for this strong norm.
function Chebyshev(n::Integer, strong::Eρ; T = Float64)
    return Chebyshev(ChebPoints(n, T), 0, strong, L2())
end
Chebyshev(p::AbstractVector, strong::Eρ) = Chebyshev(p, 0, strong, L2())

@doc raw"""
    Chebyshev(n, G::EllipseGeometry; T = Float64)

The Chebyshev basis of degree `n` with strong norm [`Eρ`](@ref)`(G.ρ)` and weak norm `L2`,
built on the ellipse geometry `G`, which it stores.  The geometry holds no dynamic;
[`certify_compatibility`](@ref)`(G, D)` proves that a map is compatible with it.  The
Legendre basis on the same geometry and of the same degree is [`legendre_basis`](@ref)`(B)`.
"""
Chebyshev(n::Integer, G::EllipseGeometry; T = Float64) =
    Chebyshev(ChebPoints(n, T), 0, Eρ(G.ρ), L2(), G)

@doc raw"""
    Chebyshev(n, a::WeightedSobolev; weak = L2, T = Float64)
    Chebyshev(n, k, D::PwMap; A_target = nothing, weak = L2, T = Float64)

The Chebyshev basis of degree `n` whose strong norm is the weighted seminorm `a` of order
``k = a.k \ge 2``, [`WeightedSobolev`](@ref).

In the first form the weights are the caller's, `a = WeightedSobolev(k, [a_1, …, a_k])`,
and nothing needs Symbolics.  Lasota–Yorke constants estimated by hand are then passed to
the routines that use them as `dfly_coefficients = DFLYCoefficients(a, L1, A, B)`, and
[`check_dfly_coefficients`](@ref) throws if they are stated in another norm; with the
Symbolics extension loaded, `dfly(a, L1, D)` certifies them for a map `D`.

In the second form the weights are chosen for `D` by `WeightedSobolev(D, k; A_target)`, as
`dfly(W{k,1}, L1, D; A_target)` chooses them, so `dfly(strong_norm(B), aux_norm(B), D)`
returns coefficients in the basis's own norm.  It needs the Symbolics extension and throws
an `ArgumentError` without it.  For a family of maps, build the basis from one map and pass
it with the others: `dfly` then certifies each map in the same norm, and throws if
``A \ge 1`` for one of them.
"""
function Chebyshev(n::Integer, a::WeightedSobolev; weak::Type{<:NormKind} = L2, T = Float64)
    a.k >= 2 || throw(ArgumentError("a WeightedSobolev Chebyshev basis needs k ≥ 2, got $(a.k)"))
    return Chebyshev(ChebPoints(n, T), a.k, a, weak())
end
function Chebyshev(
    n::Integer,
    k::Integer,
    D::PwMap;
    A_target = nothing,
    weak::Type{<:NormKind} = L2,
    T = Float64,
)
    _require_symbolics("Chebyshev")
    return Chebyshev(n, WeightedSobolev(D, k; A_target = A_target); weak = weak, T = T)
end
Base.show(io::IO, B::Chebyshev) =
    print(io, "Chebyshev basis on $(length(B)) points, highest degree $(length(B)-1)")

"""
Return the size of the Chebyshev basis
"""
Base.length(B::Chebyshev) = length(B.p)

##########################################################
# These are the methods to rigorously enclose the image of a Chebyshev polynomial
# they need refactoring, but not now
#########################################################
"""
	_eval_T

Eval the Chebyshev polynomial up to degree n on an array of 
points in [-1, 1].

Not satisfactory, the intervals explode

"""
function _eval_T(n, x::Array{T}) where {T}
    k = length(x)
    M = zeros(T, k, n + 1)
    M[:, 1] = ones(k)
    M[:, 2] = x
    for i = 3:n+1
        M[:, i] = (2 * x) .* M[:, i-1] - M[:, i-2]
    end
    return M
end

""" 
	eval_Clenshaw_BackwardFirst

Eval a polynomial in Chebyshev basis, ClenshawBackward, using ball arithmetic,
following [LedouxMoroz2019](@cite).
"""
function eval_Clenshaw_BackwardFirst(coeff::Vector{Interval{S}}, x::Interval{T}) where {S,T}
    coeff_a = mid.(coeff)
    coeff_r = radius.(coeff)
    a, r = midradius(x)
    m = length(coeff)
    u = zeros(Interval{T}, m + 1)
    ϵ = zeros(Interval{T}, m + 1)
    u[m] = coeff_a[m]
    for k in reverse(2:m-1)
        u_temp = 2 * a * u[k+1] - u[k+2] + Interval{T}(coeff_a[k])
        u[k], ϵ[k] = midradius(u_temp)
    end
    u_temp = a * u[2] - u[3] + Interval{T}(coeff_a[1])
    u[1], ϵ[1] = midradius(u_temp)

    e = zeros(Interval{T}, m + 1)
    e[m] = coeff_r[m]
    for k in reverse(2:m-1)
        e[k] = e[k+1] + 2 * r * abs(u[k+1]) + ϵ[k] + coeff_r[k]
    end
    e[1] = e[2] + r * abs(u[1]) + ϵ[1] + coeff_r[1]
    γ = sup(e[1])
    return u[1] + interval(-γ, γ)
end
eval_Clenshaw_BackwardFirst(coeff::Vector{Float64}, x::Interval) =
    eval_Clenshaw_BackwardFirst(Interval.(coeff), x)

function eval_Clenshaw_BackwardSecond(
    coeff::Vector{Interval{S}},
    x::Interval{T},
) where {S,T}
    coeff_a = mid.(coeff)
    coeff_r = radius.(coeff)
    a, r = midradius(x)
    m = length(coeff)
    u = zeros(Interval{T}, m + 1)
    ϵ = zeros(Interval{T}, m + 1)
    u[m] = coeff_a[m]
    for k in reverse(2:m-1)
        u_temp = 2 * a * u[k+1] - u[k+2] + Interval{T}(coeff_a[k])
        u[k], ϵ[k] = midradius(u_temp)
    end
    u_temp = 2 * a * u[2] - u[3] + Interval{T}(coeff_a[1])
    u[1], ϵ[1] = midradius(u_temp)

    e = zeros(Interval{T}, m + 1)
    e[m] = coeff_r[m]
    for k in reverse(2:m-1)
        e[k] = e[k+1] + (k + 1) * (2 * r * abs(u[k+1]) + ϵ[k] + coeff_r[k])
    end
    e[1] = e[2] + 2 * r * abs(u[1]) + ϵ[1] + coeff_r[1]
    γ = sup(e[1])
    return u[1] + interval(-γ, γ)
end


function Clenshaw(coeff, x)
    n = length(coeff)
    u = zeros(typeof(x), n + 1)
    u[n] = coeff[n]
    for k in reverse(2:n-1)
        u[k] = coeff[k] + 2 * x * u[k+1] - u[k+2]
    end
    u[1] = coeff[1] + x * u[2] - u[3]
    return u[1]
end

function ClenshawSecond(coeff, x::T) where {T<:Real}
    n = length(coeff)
    u = zeros(T, n + 1)
    u[n] = coeff[n]
    for k in reverse(2:n-1)
        u[k] = coeff[k] + 2 * x * u[k+1] - u[k+2]
    end
    u[1] = coeff[1] + 2 * x * u[2] - u[3]
    return u[1]
end


Clenshaw(coeff, x::Interval{T}) where {T} = eval_Clenshaw_BackwardFirst(coeff, x)
function ChebyshevDerivative(coeff, x::Interval{T}) where {T}
    n = length(coeff)
    coeff_der = [(i - 1) * Interval{T}(coeff[i]) for i = 2:n]
    #@info coeff
    #@info coeff_der
    return eval_Clenshaw_BackwardSecond(coeff_der, x)
end

# Evaluates on the whole enclosure 2x - 1, not on its midpoint: the radius r of the
# argument enters the error term of eval_Clenshaw_BackwardFirst (Ledoux-Moroz, Algorithm 2),
# so the result encloses the polynomial at every point of x.
evalChebyshev(coeff, x::Interval) = eval_Clenshaw_BackwardFirst(coeff, 2 * x - 1)
evalChebyshevDerivative(coeff, x::Interval) = 2 * ChebyshevDerivative(coeff, 2 * x - 1)
function evalChebyschevCentered(coeff, x::Interval)
    m = interval(mid.(x))
    return evalChebyshev(coeff, m) + evalChebyshevDerivative(coeff, x) * (x - m)
end
###############################################################################
###############################################################################

# Projection errors per unit of ||f^(k)||_{L1[0,1]}, k = B.k.
#
# The basis interpolates at the n+1 points (1 + cos(jπ/n))/2, n = length(B) - 1, so
# π_n f(x) = (p_n g)(2x - 1) for g(t) = f((1 + t)/2) and p_n the degree-n Chebyshev
# interpolant on [-1, 1]. Hence ||f - π_n f||_∞ = ||g - p_n g||_∞ and
# ||f' - (π_n f)'||_∞ = 2 ||g' - (p_n g)'||_∞. With ν = k - 1, g^(ν)(t) = 2^{-ν} f^(ν)((1+t)/2),
# so Var_{[-1,1]} g^(ν) = 2^{-ν} Var_{[0,1]} f^(ν) = 2^{-ν} ||f^(k)||_{L1[0,1]}: the strong
# norms of this basis (W^{k,1}, or WeightedSobolev with a_k = 1) control ||f^(k)||_1, which
# is the variation of f^(k-1), so the theorems below are used at ν = k - 1, not ν = k.
#
# C0 (Trefethen, ATAP, Theorem 7.2, eq. (7.5), with the product form of Theorem 7.1, i.e.
# NTC2023 Theorems 3.12/3.13): ||g - p_n g||_∞ <= 2 Σ_{m>n} |a_m| and
# |a_m| <= 2V/(π m(m-1)...(m-ν)), and Σ_{m>n} 1/(m(m-1)...(m-ν)) = 1/(ν n(n-1)...(n-ν+1))
# by telescoping, so ||g - p_n g||_∞ <= 4V/(π ν n(n-1)...(n+1-ν)) for n >= ν >= 1. NTC2023
# Theorem 3.13 states this bound with 2V, which is Trefethen's (7.4) for the truncated
# series; the interpolant carries the factor 2 of (7.5).
#
# C1 (NTC2023 Theorem 3.14): ||g' - (p_n g)'||_∞ <= 2 Σ_{m>n} |a_m| m², and with Theorem 3.12
# at order ν, m/(m-1) <= (n+1)/n and telescoping over the remaining ν-1 factors,
# <= 4(n+1)V/(n(ν-2)π(n-2)(n-3)...(n+1-ν)) for ν > 2, n >= ν + 1. The proof applies Theorem
# 3.12 at order ν, so V is the variation of g^(ν); the statement of Theorem 3.14 says
# ||g^(ν)||_1 = V instead, one derivative fewer. We use the proof's hypothesis.
function _cheb_projection_C0(B::Chebyshev)
    n = length(B) - 1
    ν = B.k - 1
    ν >= 1 || throw(ArgumentError("the projection error needs k ≥ 2, got k = $(B.k)"))
    n >= ν || throw(ArgumentError("the projection error needs degree n ≥ k - 1"))
    den = Float64(π, RoundDown) ⊗₋ Float64(ν) ⊗₋ reduce(⊗₋, [Float64(n - i) for i = 0:ν-1])
    return (4.0 ⊗₊ 2.0^(-ν)) ⊘₊ den
end
function _cheb_projection_C1_derivative(B::Chebyshev)
    n = length(B) - 1
    ν = B.k - 1
    ν > 2 || throw(
        ArgumentError(
            "the C1 projection error (NTC2023 Theorem 3.14 at ν = k - 1) needs k ≥ 4, " *
            "got k = $(B.k)",
        ),
    )
    n >= ν + 1 || throw(ArgumentError("the C1 projection error needs degree n ≥ k"))
    den =
        Float64(n) ⊗₋ Float64(ν - 2) ⊗₋ Float64(π, RoundDown) ⊗₋
        reduce(⊗₋, [Float64(n - i) for i = 2:ν-1])
    # the factor 2 is d/dx = 2 d/dt
    return (2.0 ⊗₊ 4.0 ⊗₊ Float64(n + 1) ⊗₊ 2.0^(-ν)) ⊘₊ den
end

# ||f - π_n f||_{C1} = ||f - π_n f||_∞ + ||f' - (π_n f)'||_∞, per unit of ||f^(k)||_1.
weak_projection_error(B::Chebyshev{S,C1}) where {S} =
    _cheb_projection_C0(B) ⊕₊ _cheb_projection_C1_derivative(B)
# ||f - π_n f||_{L1} <= ||f - π_n f||_∞, per unit of ||f^(k)||_1.
aux_normalized_projection_error(B::Chebyshev) = _cheb_projection_C0(B)

"""
	strong_weak_bound(B::Chebyshev)

V.A. Markov estimate from GRADIMIR MILOVANOVIC EXTREMAL PROBLEMS AND 
INEQUALITIES OF MARKOV-BERNSTEIN TYPE FOR POLYNOMIALS
"""
# TODO: Check the indexes

function strong_weak_bound(B::Chebyshev{S,C1}) where {S}
    n = length(B) - 1
    k = B.k - 1
    # we want to estimate the norm of f^(k) by the C1 norm of f, so we use Markov estimate
    # for derivative k-1
    den = reduce(⊗₋, [Float64(2k - 1 - 2 * i, RoundDown) for i = 0:k-1])
    num = reduce(⊗₊, [Float64(n^2 - i^2, RoundDown) for i = 0:k-1])
    return num ⊘₊ den ⊕₊ 1.0 # the 1.0 is to take into account the L1 norm of f
end
# aux_weak_bound: M₂ with ||v||_{L¹(dx)} ≤ M₂ ||v||_{weak}.
#
# For weak = L²(dx), Cauchy-Schwarz on the probability measure dx gives 1; for
# weak = C1, ||v||_{L¹} ≤ ||v||_∞ ≤ ||v||_{C¹} gives 1 as well.
aux_weak_bound(B::Chebyshev{S,WK}) where {S<:NormKind,WK<:NormKind} = 1.0

"""
    weak_by_strong_and_aux_bound(B::Chebyshev)

Returns `(S₁, S₂)` such that `||f||_{C1} ≤ S₁·||f||_{W^{k,1}} + S₂·||f||_{L1}`.

For k ≥ 2: Sobolev embedding gives ||f||_∞ ≤ ||f||_{L1} + ||f'||_{L1} and
||f'||_∞ ≤ ||f'||_{L1} + ||f''||_{L1}, so ||f||_{C1} ≤ 2·||f||_{W^{k,1}}.

For k = 1: uses Markov inequality ||p'||_∞ ≤ 2n²·||p||_∞ for polynomials of
degree n on [0,1], giving ||f||_{C1} ≤ (1 + 2n²)·||f||_{W^{1,1}}.
"""
function weak_by_strong_and_aux_bound(B::Chebyshev{S,C1}) where {S}
    if B.k >= 2
        return (2.0, 0.0)
    else
        n = Float64(length(B) - 1, RoundUp)
        return (1.0 ⊕₊ 2.0 ⊗₊ n ⊗₊ n, 0.0)
    end
end

@doc raw"""
    weak_by_strong_and_aux_bound(B::Chebyshev{WeightedSobolev})

`(S₁, S₂)` with ``\|f\|_{\mathrm{weak}} \le S_1\|f\|_a + S_2\|f\|_{\mathrm{aux}}`` for the
weighted seminorm ``\|f\|_a = \sum_{j\ge1} a_j\|f^{(j)}\|_{L^1}`` of
[`WeightedSobolev`](@ref), from the same two inequalities on ``[0,1]`` as the ``W^{k,1}``
method, ``\|f\|_∞ \le \|f\|_{L^1} + \|f'\|_{L^1}`` and
``\|f'\|_∞ \le \|f'\|_{L^1} + \|f''\|_{L^1}``, with
``\|f^{(j)}\|_{L^1} \le \|f\|_a / a_j``.  The seminorm has no ``\|f\|_{L^1}`` term, so that
term is charged to the auxiliary norm and ``S_2 \ne 0``:

- weak `C1`, ``k \ge 2``: ``\|f\|_{C^1} \le \|f\|_{L^1} + 2\|f'\|_{L^1} + \|f''\|_{L^1}``,
  so ``S_1 = \max(2/a_1, 1/a_2)``, ``S_2 = 1``;
- weak `L2` (``dx``): ``\|f\|_{L^2} \le \|f\|_∞``, so ``S_1 = 1/a_1``, ``S_2 = 1``;
- weak `L2μ`, auxiliary `L1μ`: as for `L2`, with
  ``\|f\|_{L^1(dx)} \le (π/2)\|f\|_{L^1(μ)}`` since ``dx/dμ = π\sqrt{x(1-x)} \le π/2``,
  so ``S_2 = π/2``.

Throws if ``a_1 = 0``, and for ``k = 1``.
"""
function weak_by_strong_and_aux_bound(B::Chebyshev{WeightedSobolev,C1})
    a = _weighted_sobolev_weights(B)
    return (max(2.0 ⊘₊ a[1], 1.0 ⊘₊ a[2]), 1.0)
end
weak_by_strong_and_aux_bound(B::Chebyshev{WeightedSobolev,L2}) =
    (1.0 ⊘₊ _weighted_sobolev_weights(B)[1], 1.0)
weak_by_strong_and_aux_bound(B::Chebyshev{WeightedSobolev,L2μ}) =
    (1.0 ⊘₊ _weighted_sobolev_weights(B)[1], Float64(π, RoundUp) ⊘₊ 2.0)

function _weighted_sobolev_weights(B::Chebyshev{WeightedSobolev})
    n = B.strong
    n.k == B.k || throw(ArgumentError("the basis has k = $(B.k), its norm k = $(n.k)"))
    n.k >= 2 || throw(ArgumentError("WeightedSobolev Chebyshev bases need k ≥ 2"))
    n.a[1] > 0 || throw(ArgumentError("the weight a_1 must be positive, got $(n.a[1])"))
    return n.a
end

# strong_weak_bound assumes a W^{k,1} strong norm and has not been derived for the weighted
# seminorm, which needs a Markov constant for each derivative order; it throws rather than
# fall through to the generic methods. The projection errors are per unit of ||f^(k)||_1
# <= ||f||_a (a_k = 1) and apply unchanged.
for WK in (C1, L2, L2μ)
    @eval function strong_weak_bound(B::Chebyshev{WeightedSobolev,$WK})
        error("strong_weak_bound is not derived for the WeightedSobolev strong norm")
    end
end

@doc raw"""
    bound_weak_norm_from_linalg_norm(B::Chebyshev)

Returns `(W₁, W₂)` such that `||f||_{C1} ≤ W₁·||ĉ||_{ℓ¹} + W₂·||ĉ||_{ℓ∞}`.

For ``f(x) = \sum_{j=0}^{d} c_j T_j(2x - 1)`` on ``[0, 1]``, with ``d`` = `length(B) - 1`:
since ``|T_j| \le 1`` on ``[-1, 1]``, ``\|f\|_∞ \le \|ĉ\|_{ℓ^1}``; since
``f'(x) = 2\sum_j c_j T_j'(2x - 1)`` and ``|T_j'| \le j^2`` on ``[-1, 1]`` (Markov),
``\|f'\|_∞ \le 2d^2\|ĉ\|_{ℓ^1}``. So ``W_1 = 1 + 2d^2``, attained by ``T_d(2x - 1)``.
(Until 2026-11-30 this used ``(d - 1)^2``, below the norm of ``T_d(2x - 1)``.)
"""
function bound_weak_norm_from_linalg_norm(B::Chebyshev{S,C1}) where {S}
    d = Float64(length(B) - 1)
    W₁ = 1.0 ⊕₊ 2.0 ⊗₊ d ⊗₊ d
    return (W₁, 0.0)
end

"""
    bound_linalg_norm_L1_from_weak(B::Chebyshev)

Returns `A` such that `||ĉ||_{ℓ¹} ≤ A·||f||_{C1}`.

Chebyshev coefficients satisfy |cⱼ| ≤ 2·||f||_∞ for j ≥ 1 and |c₀| ≤ ||f||_∞,
so ||ĉ||_{ℓ¹} ≤ (2n-1)·||f||_∞ ≤ (2n-1)·||f||_{C1} where n = length(B).
"""
function bound_linalg_norm_L1_from_weak(B::Chebyshev{S,C1}) where {S}
    n = Float64(length(B))
    return 2.0 ⊗₊ n ⊖₊ 1.0
end

"""
    bound_linalg_norm_L∞_from_weak(B::Chebyshev)

Returns `A` such that `||ĉ||_{ℓ∞} ≤ A·||f||_{C1}`.

max_j |cⱼ| ≤ 2·||f||_∞ ≤ 2·||f||_{C1}.
"""
function bound_linalg_norm_L∞_from_weak(B::Chebyshev{S,C1}) where {S}
    return 2.0
end
weak_norm(B::Chebyshev) = typeof(B.weak)
aux_norm(B::Chebyshev) = L1
# Weak L²(μ) pairs with auxiliary L¹(μ): both facts the estimates rest on --
# Parseval and |b̂_k| ≤ 2‖f‖_{L¹(μ)} -- live against μ, and matching the two
# measures makes aux_weak_bound a plain Cauchy-Schwarz 1.
aux_norm(B::Chebyshev{S,L2μ}) where {S<:NormKind} = L1μ
# Return the INSTANCE, not the type, exactly as `FourierAnalytic` does. The
# analytic strong norms carry a parameter (`Eρ` its ρ, `Aη` its η), so the type
# alone cannot reconstruct the norm: `dfly(Eρ, L1, D)` — a type — misses
# `dfly(::Eρ, ::Type{L1}, D)`; it is a `MethodError` (it used to fall through to a
# stub that logged "Not implemented" and returned `nothing`, surfacing far away as
# `MethodError: no method matching iterate(::Nothing)` inside
# `distance_from_invariant`).
#
# For the parameterless `W{k,l}` this changes nothing: the instance fallback
# `dfly(n1::NormKind, n2, D) = dfly(typeof(n1), n2, D)` forwards to the type
# method. (`weak_norm` keeps returning the type, as in `FourierAnalytic`.)
strong_norm(B::Chebyshev) = B.strong

"""
	Base.getindex(B::Chebyshev, i::Int)

Make so that B[j] returns a HatFunctionOnTorus with the j-th basis element
"""
function Base.getindex(B::Chebyshev, i::Int)
    n = length(B)
    v = zeros(n)
    v[i] = 1
    @boundscheck 1 <= i <= n || throw(BoundsError(B, i))
    return x -> evalChebyshev(v, x)
end

@doc raw"""
    is_refinement(Bf::Chebyshev, Bc::Chebyshev)

Whether `Bf` refines `Bc`, i.e. whether the Chebyshev points of `Bc` are a
subset of those of `Bf`. With degrees ``n_f`` and ``n_c`` the points are
``\cos(jπ/n)``, so nesting holds exactly when ``n_c \mid n_f``.

Note the argument order: the contract of [`is_refinement`](@ref) is
`(fine, coarse)`, as for `Ulam` and `HatNP`. This method used to be written
`(Bc, Bf)` with the body `length(Bc) < length(Bf)`, so a correct
`is_refinement(fine, coarse)` call returned `false` and
`norms_of_powers_from_coarser_grid` logged "The fine basis is not a refinement
of the coarse basis" on every coarse–fine run.
"""
function is_refinement(Bf::Chebyshev, Bc::Chebyshev)
    nf, nc = length(Bf) - 1, length(Bc) - 1
    return nf >= nc && nc > 0 && nf % nc == 0
end
integral_covector(B::Chebyshev; T = Float64) =
    [Interval{T}(1); 0; [0.5 * Interval{T}((-1)^n + 1) / (1 - n^2) for n = 2:length(B)-1]]'
one_vector(B::Chebyshev) = [1; zeros(length(B) - 1)]

Base.length(S::AverageZero{T}) where {T<:Chebyshev} = length(S.basis) - 1

function Base.iterate(S::AverageZero{T}, state = 1) where {T<:Chebyshev}
    B = S.basis
    i = state
    if i == length(B)
        return nothing
    end
    v = zeros(length(B))
    v[i+1] = 1
    v[1] = -mid.(integral_covector(B)[i+1])
    return v, state + 1
end

struct ChebyshevDual <: Dual
    x::Vector{Interval} #TODO: a more generic type may be needed in future
    xlabel::Vector{Int}
    x′::Vector{Interval}
end

function ChebDualBranch(y, br::MonotonicBranch, ylabel = 1:length(y); ϵ, max_iter)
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

function Dual(B::Chebyshev, D::PwMap; ϵ, max_iter)
    is_full_branch(D) || throw(ArgumentError("Dual(::Chebyshev, D) needs a full-branch map"))
    results =
        collect(ChebDualBranch(B.p, b, 1:length(B.p)-1; ϵ, max_iter) for b in branches(D))
    x = vcat((result[1] for result in results)...)
    xlabel = vcat((result[2] for result in results)...)
    x′ = vcat((result[3] for result in results)...)
    return x, xlabel, x′
end

Base.length(dual::ChebyshevDual) = length(dual.x)
Base.eltype(dual::ChebyshevDual) =
    Tuple{eltype(dual.xlabel),Tuple{eltype(dual.x),eltype(dual.x′)}}
function Base.iterate(dual::ChebyshevDual, state = 1)
    if state <= length(dual.x)
        return ((dual.xlabel[state], (dual.x[state], abs(dual.x′[state]))), state + 1)
    else
        return nothing
    end
end


# chebtransform and assemble(::Chebyshev, ::Dynamic; …) live in the FFTWExt
# extension. Loading `using FFTW` provides them.

using IntervalOptimisation

# An interval enclosing sup_{x∈[0,1]} |∑ v_k T_k(2x-1)| (branch and bound, IntervalOptimisation).
# A failure of `maximize` propagates: there is no non-rigorous fallback.
infnormoffunction(B::Chebyshev, v) =
    maximize(x -> abs(evalChebyschevCentered(v, x)), interval(0, 1))[1]

# Same, for the derivative of the expansion.
infnormofderivative(B::Chebyshev, v) =
    maximize(x -> abs(evalChebyshevDerivative(v, x)), interval(0, 1))[1]


is_integral_preserving(B::Chebyshev) = false

@doc raw"""
    restrict_to_average_zero(B::Chebyshev, BM::BallMatrix, f; certification = nothing)

Throws an `ArgumentError`. The restriction to the average-zero subspace on a Chebyshev basis is
[`gram_restrict_to_average_zero`](@ref) applied to the full operator `operator_ballmatrix(Q)`:
``\ker f`` is invariant under ``Q = L + e\,w``, so no spectral projector is needed. The Riesz
projector version that stood here took the projector error of `certify_spectral_gap_discretized`, which is
now a bound in the ``L^2(dx)`` (Gram) coordinates and not in those of `BM`; and its one caller,
`norms_of_powers(B, L2, m, Q, f)`, passes `BallMatrix(Q.L)`, which is not the operator.
"""
function restrict_to_average_zero(B::Chebyshev, BM::BallMatrix, f;
                                   certification = nothing)
    throw(ArgumentError(
        "restrict_to_average_zero(::Chebyshev, …): use " *
        "gram_restrict_to_average_zero(B, operator_ballmatrix(Q)) on the full operator"))
end

@doc raw"""
    certify_spectral_gap_discretized(B::Basis, Q::DiscretizedOperator; route = :auto,
                                     radius = :geometric, samples = 256, dense_max = 4096,
                                     ks = 20, Leig = 60, order = :auto,
                                     dfly_coefficients = nothing)

!!! warning "The discretized operator only"
    This certifies the spectral gap of the **discretized** operator ``L + e\,w`` of `Q`, a
    finite-rank matrix, and of nothing else. It is not the spectral gap of the transfer operator:
    that needs the lift of [Nisoli2026; Proposition A.7](@cite), with a
    Lasota-Yorke inequality and a bound on ``\|L - Q\|_{s\to w}``, and the routine that composes
    them is planned for the next release (see the developer notes).

Certify that the spectrum of the operator ``A = L + e\,w`` of `Q` (see
[`operator_ballmatrix`](@ref); every operator in its ball), other than the eigenvalue 1, lies in
the open disc ``|z| < ρ``, so that the spectral gap of ``A`` is at least ``1 - ρ``, and bound the
resolvent of ``A`` on the contour in the ``L^2(dx)`` norm of the span of `B`: ``\|A\|_G = \|RAR^{-1}\|_2``
with ``G = R^*R`` the Gram matrix, ``R`` = [`l2_gram_factor`](@ref)`(B)`. Both routes work with
``Â = RAR^{-1}``, which has the spectrum of ``A``. The routes are in `src/SpectralGap.jl`.

The statement is about the finite-rank operator only: nothing here uses a Lasota-Yorke
inequality or a projection error, and no bound on the transfer operator follows from it alone
(see [`strong_resolvent_lift`](@ref) and [`coarse_fine_weak_resolvent`](@ref)). The name
`certify_spectral_gap`, under which it was released in 0.3.0, is deprecated.

The radius of the contour is placed between ``ℓ = \max(λ̃₂, a)`` and 1, ``λ̃₂`` an estimate
of the second largest modulus and ``a`` the contraction of the Lasota-Yorke inequality
``\|Lf\|_s \le a\|f\|_s + b\|f\|_w`` when `dfly_coefficients = (a, b)` is passed (else
``ℓ = λ̃₂``; for pairs ``(α_j, β_j)`` of the iterates ``L^j``, ``a = \min_j α_j^{1/j}``, and for a
triple [`dfly_triple`](@ref), ``a = A``, the rates below which ``|z|^n > α_n`` cannot hold), as chosen by `radius`: `:geometric` (the default) ``\sqrt{ℓ}``, `:arithmetic`
``(ℓ + 1)/2``, or a number in ``(ℓ, 1)``; an `ArgumentError` is thrown otherwise. The
estimate ``λ̃₂`` is in floating point and nothing below relies on it. The lift of
[`strong_resolvent_lift`](@ref) ([Nisoli2026; Proposition A.7](@cite)) needs ``|z| > a`` on the
contour, so with `dfly_coefficients` it is also checked, after the certification, that a lower
bound `min_abs_z` of ``\min_{z∈Γ}|z|`` exceeds ``a``, and an error is thrown otherwise.

`route = :auto` takes `:dense` when `size(Q, 1) ≤ dense_max` and `:krylov` otherwise.

# `:dense`
CertifScripts of CertifiedPseudospectra on the ball matrix ``Â``:
1. `compute_schur_and_error(Â)`, an approximate Schur factorisation with certified defects;
   ``λ̃₂`` is read off its diagonal.
2. `run_certification` on `CertificationCircle(0, r)`. The certified contour ``Γ`` is the
   polygon through the samples of that circle (see the docstring of `bound_resolvent_schur`);
   `M_inf` bounds ``\|(zI - Â)^{-1}\|_2`` on ``Γ``.
3. ``ρ`` is an upper bound, with directed rounding, of ``\max_{z ∈ Γ}|z|`` (attained at a
   vertex) and of ``ℓ(Γ)/(2π)``; it is checked that the second does not exceed the first and that
   ``ρ < 1``.
4. The projector error ``δ_P = ρM_∞^2ε_K/(1 - ε_KM_∞)``, ``ε_K`` the Schur defect `cert.errT`,
   is the bound ``ℓ(Γ)/(2π)\cdot ε_KM^2/(1 - η)`` of [Nisoli2026; Lemma 2.9](@cite),
   with ``η = ε_KM_∞ < 1`` (an error is thrown otherwise). It is in the coordinates of ``Â``.

That the resolvent bound on ``Γ`` leaves one eigenvalue outside and the rest inside is the
spectral enclosure theorem: [Nisoli2026; Propositions 2.4 and 2.6](@cite) and
[BlumenthalEtAl2025; Theorem 2.8](@cite).

# `:krylov`
The splitting of CertifiedPseudospectra (Nisoli, *The reverse Ritz inclusion*,
arXiv:2610.30530) on the matrix-free ``Â`` of [`conjugated_linop`](@ref), whose rounding
constant covers the radius of `Q` and of the Gram factor:
1. ``λ̃₂`` from the Ritz values of `Leig` Arnoldi steps (`eigendirections`).
2. The frame `two_sided_frame(…, r; ks, Leig)` (def:Q) and `certify_split` with
   `target = r`, `compression = :full`, `order`.
3. `certify_gap(sc, r)` (cor:gap): exactly one eigenvalue of modulus ``> r`` and the hypothesis
   of prop:count on the whole circle ``|z| = r``, so every other eigenvalue has ``|λ| < r``;
   an error is thrown unless `certified`.
4. `certify_projector(sc, 0, r; region = :exterior)` (prop:projector): `M_inf` ``\ge
   \sup_{|z| = r}\|(Â - zI)^{-1}\|_2`` and `projector_error` ``\ge \|P - P_0\|``; an error is
   thrown unless `ok`.
Here ``ρ = r``: the contour is the circle itself.

Returns a named tuple with `spectral_gap` (``1 - ρ`` rounded down, a bound for the discretized
operator), `ρ`, `min_abs_z`, `M_inf`,
`projector_error`, `second_largest_estimate` (not certified), `route`, `gram` (the factor) and
the route's own data: `α`, `certification`, `schur_data`, `eigenvalue_index` for `:dense`;
`split`, `gap`, `projector`, `linop` for `:krylov`.
"""
function certify_spectral_gap_discretized(B::Basis, Q::DiscretizedOperator; route::Symbol = :auto,
                              radius = :geometric, samples::Integer = 256,
                              dense_max::Integer = 4096, ks::Integer = 20,
                              Leig::Integer = 60, order = :auto, dfly_coefficients = nothing)
    n = size(Q.L, 1)
    n == length(B) ||
        throw(DimensionMismatch("operator is $n×$n, basis has $(length(B)) elements"))
    a = dfly_coefficients === nothing ? nothing : _dfly_rate(dfly_coefficients)
    a === nothing || 0 <= a < 1 ||
        throw(ArgumentError("the DFLY contraction must be in [0, 1) for the lift, got a = $a"))
    route === :auto && (route = n <= dense_max ? :dense : :krylov)
    route === :dense && return _spectral_gap_dense(B, Q; radius, samples, a)
    route === :krylov && return _spectral_gap_krylov(B, Q; radius, ks, Leig, order, a)
    throw(ArgumentError("route must be :auto, :dense or :krylov, got $route"))
end

function opnormbound(B::Chebyshev, N::Type{C1}, v::Vector{S}) where {S}
    return normbound(B, N, v)
end

function opnormbound(B::Chebyshev, N::Type{C1}, w::LinearAlgebra.Adjoint)
    return normbound(B, N, w')
end

function opnormbound(B::Chebyshev, N::Type{C1}, A::Matrix{S}) where {S}
    n, m = size(A)
    norm = 0.0
    for i = 1:m
        norm = max(
            norm,
            Float64(opnormbound(B, N, A[:, i]), RoundUp),
        )
    end
    # D = log(N+1) bounds ||·||_{ℓ¹} ≤ D ||·||_{C¹} via Chebyshev coefficient decay
    # (Theorem 3.12 in Nisoli–Taylor-Crush 2023); columns must be unnormalized.
    return norm ⊗₊ sup(log(interval(m + 1)))   # log enclosed; Float64(log(m + 1), RoundUp) was the identity
end

normbound(B::Chebyshev, N::Type{C1}, v) =
    Float64(sup(infnormoffunction(B, v) + infnormofderivative(B, v)), RoundUp)

mutable struct NormCacherC1 <: NormCacher{C1}
    B::Basis
    C::Float64
    function NormCacherC1(B, n)
        new(B, 0.0)
    end
end
NormCacher{C1}(B, n) = NormCacherC1(B, n)

function add_column!(Cacher::NormCacherC1, v::AbstractVector, ε::Float64)
    Cacher.C = max(Cacher.C, opnormbound(Cacher.B, C1, v) ⊕₊ ε)
end

"""
Return the norm of the matrix the NormCacher is working on.
"""
function get_norm(Cacher::NormCacherC1)
    n = length(Cacher.B)
    return Cacher.C ⊗₊ sup(log(interval(n + 1)))   # log enclosed, as above
end

###############################################################################
# Gram matrix
###############################################################################

@doc raw"""
    gram_matrix(B::Chebyshev; T = Float64)
    inv_gram_matrix(B::Chebyshev; T = Float64)

Gram matrix ``G_{ij} = \langle φ_i, φ_j \rangle`` of the Chebyshev basis
``φ_i(x) = T_{i-1}(2x-1)`` on ``[0,1]``, and its inverse.

The inner product is taken against the **arcsine probability measure**

```math
dμ(x) = \frac{dx}{π\sqrt{x(1-x)}}, \qquad \int_0^1 dμ = 1,
```

the measure that makes the Chebyshev polynomials orthogonal. Substituting
``t = 2x-1`` turns it into the familiar ``dt/(π\sqrt{1-t^2})``, so

```math
G = \operatorname{diag}(1, \tfrac12, \tfrac12, \dots, \tfrac12),
\qquad
G^{-1} = \operatorname{diag}(1, 2, 2, \dots, 2).
```

(Against the unnormalized weight ``1/\sqrt{1-t^2}`` every entry is ``π`` times
these.) Both are returned as `Diagonal` of intervals; every entry is exactly
representable, so the enclosures are thin.

# Transporting an ``\ell^2`` bound to the function space

For ``f = \sum_i c_i φ_i`` we have ``\|f\|_{L^2(μ)}^2 = c^* G c``, so an
operator with coefficient matrix `Q` satisfies

```math
\|Q\|_{L^2(μ) \to L^2(μ)} = \|G^{1/2}\,Q\,G^{-1/2}\|_{\ell^2}.
```

This is the point of using this weight rather than Lebesgue: `G` is diagonal,
so the similarity is a cheap rescaling and `BallArithmetic`'s ``\ell^2``
estimators (`upper_bound_L2_opnorm`, `svd_bound_L2_opnorm_inverse`, …) apply to
`gram_sqrt(B) * Q * inv_gram_sqrt(B)` directly. Under Lebesgue the Gram matrix
is dense and ill-conditioned and no such shortcut exists.

!!! warning
    ``L^2(μ)`` is *not* ``L^2(\mathrm{Leb})``. The rest of the package — the
    Lasota–Yorke constants, `integral_covector`, the invariant-density
    normalization — is set in Lebesgue. Norms computed here refer to the
    weighted space; the spectrum is unchanged by the similarity, but constants
    are not interchangeable.

See also [`gram_sqrt`](@ref), [`inv_gram_sqrt`](@ref).
"""
function gram_matrix(B::Chebyshev; measure::Symbol = :arcsine, T = Float64)
    n = length(B)
    if measure === :arcsine
        d = fill(interval(T, 1) / interval(T, 2), n)
        d[1] = interval(T, 1)
        return LinearAlgebra.Diagonal(d)
    elseif measure === :lebesgue
        return _lebesgue_gram(n, T)
    else
        throw(ArgumentError("measure must be :arcsine or :lebesgue, got $measure"))
    end
end

# G_ij = 1/2 [ 1/(1-(m+n)^2) + 1/(1-(m-n)^2) ] for m+n even, 0 otherwise,
# with m = i-1, n = j-1. The denominators are exact integers, so each entry is
# a single correctly-rounded division. m+n and m-n share parity, so the two
# vanishing denominators (|m±n| = 1) only occur when the entry is 0 anyway.
function _lebesgue_gram(n::Integer, ::Type{T}) where {T}
    G = zeros(Interval{T}, n, n)
    one_T = interval(T, 1)
    half = one_T / interval(T, 2)
    for i = 1:n, j = 1:n
        m, k = i - 1, j - 1
        isodd(m + k) && continue
        G[i, j] =
            half * (one_T / interval(T, 1 - (m + k)^2) + one_T / interval(T, 1 - (m - k)^2))
    end
    return G
end

function inv_gram_matrix(B::Chebyshev; measure::Symbol = :arcsine, T = Float64)
    n = length(B)
    if measure === :arcsine
        d = fill(interval(T, 2), n)
        d[1] = interval(T, 1)
        return LinearAlgebra.Diagonal(d)
    elseif measure === :lebesgue
        return _verified_inverse(_lebesgue_gram(n, T))
    else
        throw(ArgumentError("measure must be :arcsine or :lebesgue, got $measure"))
    end
end

@doc raw"""
    _verification_succeeded(res)

Whether a BallArithmetic verification result reports success, read from whichever field
that version of the package carries.

The flag is one `Bool`, and the name of the field holding it is not stable across the
versions this package declares compatibility with: registered 0.3.0 calls it `verified`
on a `KrawczykResult` and `success` on a `VerifiedCholeskyResult`, while the unreleased
0.4 calls both `certified`. Reading one name ties the file to one version and throws a
`FieldError` against the other, which is what it did against 0.3.0.

The proper repair is to settle the name upstream and pin the dependency; until then this
reads the result rather than the version.
"""
function _verification_succeeded(res)
    for name in (:certified, :verified, :success)
        hasproperty(res, name) && return getproperty(res, name)
    end
    error(
        "no verification flag on a $(typeof(res)): expected one of certified, verified " *
        "or success, found $(propertynames(res))",
    )
end

@doc raw"""
    _verified_inverse_upper_triangular(U)

Rigorous enclosure of ``U^{-1}`` for an upper-triangular interval matrix, by
back-substitution: column `j` solves ``Ux = e_j``, whose entries above `j`
vanish, so the work is ``O(n^3/6)`` and every operation is a single interval
divide or fused sum — no linear-system verification is needed, because
back-substitution is exact as a *formula* and interval arithmetic carries the
rounding.

Use this instead of [`_verified_inverse`](@ref) whenever the matrix is a
Cholesky factor, which is always the case here. The general Krawczyk route
costs one verified solve per column and is enormously more expensive at high
precision: at `n = 129` and 333 bits it takes 51.12 s against **0.37 s** for
this routine — a 138× difference — while returning the *identical* enclosure
(max radius 1.3959819931627471e-75 both ways, ``\|UV - I\| = 3.63\cdot10^{-74}``
both ways). It was the dominant cost of the whole BigFloat pipeline.
"""
function _verified_inverse_upper_triangular(U::AbstractMatrix{Interval{T}}) where {T}
    n = size(U, 1)
    V = zeros(Interval{T}, n, n)
    @inbounds for j = 1:n
        V[j, j] = 1 / U[j, j]
        for i = (j-1):-1:1
            s = zero(Interval{T})
            for k = (i+1):j
                s += U[i, k] * V[k, j]
            end
            V[i, j] = -s / U[i, i]
        end
    end
    return V
end

"""
    _verified_inverse(G::Matrix{Interval{T}}) where {T}

Verified inverse of a general interval matrix, by one Krawczyk-verified linear
solve per column. The Lebesgue Gram matrix is only mildly ill-conditioned
(cond ~ 1.3n measured), so this converges comfortably.

For a **triangular** matrix prefer
[`_verified_inverse_upper_triangular`](@ref), which is far cheaper and just as
tight.
"""
function _verified_inverse(G::Matrix{Interval{T}}) where {T}
    n = size(G, 1)
    GB = BallMatrix(G)
    X = zeros(Interval{T}, n, n)
    for j = 1:n
        c = zeros(T, n)
        c[j] = one(T)
        res = krawczyk_linear_system(GB, BallVector(c, zeros(T, n)))
        _verification_succeeded(res) ||
            error("Krawczyk verification failed for column $j of the Gram inverse")
        col = res.solution
        for i = 1:n
            X[i, j] = interval(T, interval(col[i]))
        end
    end
    return X
end

@doc raw"""
    l2_measure_conversion_bounds(B::Chebyshev; T = Float64) -> (c_leb, C_n)

The two constants relating the Lebesgue and arcsine ``L^2`` norms on the span
of this basis:

```math
\|f\|_{L^2(dx)} \le c_{\mathrm{leb}}\,\|f\|_{L^2(μ)},
\qquad
\|f\|_{L^2(μ)} \le C_n\,\|f\|_{L^2(dx)}.
```

The first is uniform and needs no linear algebra: ``dx/dμ = π\sqrt{x(1-x)}`` is
bounded by ``π/2``, so ``c_{\mathrm{leb}} = \sqrt{π/2}`` on all of ``L^2(μ)``.

The second cannot hold uniformly — ``dμ/dx`` blows up at the endpoints — and is
genuinely finite-dimensional:
``C_n^2 = λ_{\max}(G_μ^{1/2} G_L^{-1} G_μ^{1/2})``. It is evaluated sharply here,
from the verified inverse and the diagonal ``G_μ^{1/2}``. Bounding it instead by
``\|G_L^{-1}\|_2`` — valid since ``\|G_μ^{1/2}\| = 1``, and cheaper in that it
needs no inverse — costs a factor tending to ``\sqrt2``, the extremal direction
lying in the ``\tfrac12``-eigenspace of ``G_μ``. Measured growth of the sharp
constant is ``C_n \approx 0.75\sqrt{n}``.

A closed-form upper bound is [BialasCiezSroka2019; Theorem 1, eq. (10)](@cite), with
``q = 2``, ``α = 0``, ``β = -1/2``:
for ``p`` of degree ``\le d`` on ``[-1, 1]``,
``\int p^2 (1-t^2)^{-1/2}\,dt \le 2(2d+1)(1 + 1/(2d))^{2d} \int p^2\,dt``, which on
``[0, 1]`` with ``t = 2x - 1`` reads ``C_n \le \sqrt{(4/π)(2d+1)(1 + 1/(2d))^{2d}}``,
``d = n - 1`` the degree. The test suite checks the computed ``C_n`` against it.

Use these to carry a resolvent or spectral bound proved in ``L^2(μ)`` — where
Parseval makes it an ``\ell^2`` statement about the coefficient matrix — back to
the ``L^2(dx)`` setting the rest of the package works in.
"""
function l2_measure_conversion_bounds(B::Chebyshev; T = Float64)
    n = length(B)
    c_leb = sqrt(interval(T, π) / interval(T, 2))

    # C_n^2 = ||G_mu^{1/2} G_L^{-1} G_mu^{1/2}||_2, the middle factor verified
    # and the outer ones diagonal, so the product is cheap and the constant sharp.
    Ginv = _verified_inverse(_lebesgue_gram(n, T))
    s = gram_sqrt(B; T = T)
    return (sup(c_leb), sqrt_round(upper_bound_L2_opnorm(BallMatrix(s * Ginv * s)), RoundUp))
end

@doc raw"""
    gram_sqrt(B::Chebyshev; T = Float64)
    inv_gram_sqrt(B::Chebyshev; T = Float64)

The symmetric factors ``G^{1/2}`` and ``G^{-1/2}`` of the Chebyshev
[`gram_matrix`](@ref) — i.e. ``\operatorname{diag}(1, 1/\sqrt2, \dots)`` and
``\operatorname{diag}(1, \sqrt2, \dots)``.

These, not `G` itself, are what an ``\ell^2`` operator-norm estimator needs:
``\|Q\|_{L^2(μ)} = \|G^{1/2} Q G^{-1/2}\|_{\ell^2}``. Unlike `G`, the entries
are irrational, so the returned intervals are genuine (thin but not exact)
enclosures.
"""
function gram_sqrt(B::Chebyshev; T = Float64)
    n = length(B)
    d = fill(interval(T, 1) / sqrt(interval(T, 2)), n)
    d[1] = interval(T, 1)
    return LinearAlgebra.Diagonal(d)
end

function inv_gram_sqrt(B::Chebyshev; T = Float64)
    n = length(B)
    d = fill(sqrt(interval(T, 2)), n)
    d[1] = interval(T, 1)
    return LinearAlgebra.Diagonal(d)
end

# The docstring above covers both factors; attach it to this binding too, so
# that `[`inv_gram_sqrt`](@ref)` resolves.
@doc (@doc gram_sqrt) inv_gram_sqrt

@doc raw"""
    gram_restrict_to_average_zero(B::Chebyshev, BM::BallMatrix; T = Float64)

Restrict `BM` to the average-zero subspace by the Gram change of variables,
returning `(block, chol)` where `block` is an `(n-1) × (n-1)` `BallMatrix`.

Unlike [`restrict_to_average_zero`](@ref), which builds a certified Riesz
projector via a Schur decomposition, this uses the fact that in the
Gram-transformed coordinates the restriction *is* a plain submatrix.

Writing ``G`` for the Lebesgue Gram matrix ([`gram_matrix`](@ref) with
`measure = :lebesgue`) and ``G = U^{*}U`` for its Cholesky factor:

- ``T_0 = 1``, so the constant function is ``e_1`` and the integral covector is
  exactly ``v = G e_1`` — the first column of ``G``;
- ``U`` is upper triangular, hence ``U e_1 \parallel e_1`` and
  ``U^{-*} v = U_{11} e_1``, so average-zero ``\{v \cdot c = 0\}`` becomes
  ``\{y_1 = 0\}`` in the coordinates ``y = Uc``;
- the operator ``Q = L + e\,w`` preserves the integral, ``v^{*}Q = v^{*}``, and
  therefore ``\tilde A = U Q U^{-1}`` has first row exactly ``e_1^{*}``.

The restriction is then ``\tilde A[2:\mathrm{end}, 2:\mathrm{end}]`` — the same
shape as `restrict_to_average_zero(B::Fourier, …)`, of which this is the
special case ``G = I``. Because ``\|M\|_G = \|U M U^{-1}\|_2`` exactly, an
``\ell^2`` bound on the returned block *is* the ``L^2(dx)`` bound on the
average-zero subspace, with no condition-number penalty.

The input must be the full operator ``L + e\,w`` ([`operator_ballmatrix`](@ref)), for which
``v^*Q = v^*``; an `ArgumentError` is thrown when ``v^*`` is not contained in ``v^*BM``.
`U` is the Cholesky factor of the ball enclosing ``G`` ([`_gram_cholesky_ball`](@ref)), so the
induced norm is that of the exact ``G``. The second return value is `(G = U, certified = true)`.
"""
function gram_restrict_to_average_zero(
    B::Chebyshev,
    BM::BallMatrix;
    T = Float64,
    precision_bits::Integer = _default_chol_bits(T),
)
    n = length(B)
    size(BM, 1) == n ||
        throw(DimensionMismatch("operator is $(size(BM,1))×$(size(BM,2)), basis has $n"))

    # The precondition f BM = f, checked as containment: Q.L of a Chebyshev assembly is not
    # integral preserving, and its block is not the restriction.
    f = [as_interval(Float64, x) for x in vec(collect(integral_covector(B)))]
    fBM = BallMatrix(permutedims(f)) * BM
    all(j -> abs(mid(f[j]) - fBM.c[1, j]) <= fBM.r[1, j] + _rad_up(f[j]), 1:n) ||
        throw(ArgumentError("f·BM does not contain f: pass the full operator L + e w " *
                            "(operator_ballmatrix(Q)), not Q.L"))

    # G = U'U, U the Cholesky factor of the ball enclosing G (`_gram_cholesky_ball`); upper
    # triangular, so back-substitution gives its inverse.
    Ui, Uinv = _cheb_gram_factor(n, T; precision_bits)
    Ã = BallMatrix(Ui) * BM * BallMatrix(Uinv)
    return (BallMatrix(Ã.c[2:end, 2:end], Ã.r[2:end, 2:end]), (G = BallMatrix(Ui), certified = true))
end


###############################################################################
# Norm interface for the L² weak norms
#
# The T_m are orthogonal against the arcsine measure μ, so with c the coefficient vector
#
#     ||f||_{L²(μ)}² = c₀² + ½ Σ_{m≥1} cₘ²,                                 (*)
#
# i.e. ||c||_{ℓ²}/√2 ≤ ||f||_{L²(μ)} ≤ ||c||_{ℓ²}.  Every bound below follows
# from (*) alone, exactly as the Fourier ones follow from Parseval.
#
# Under `L2` (Lebesgue) each bound is the arcsine one composed with the conversion
# constants of `l2_measure_conversion_bounds`:
#
#     ||f||_{L²(dx)} ≤ √(π/2) ||f||_{L²(μ)},   ||f||_{L²(μ)} ≤ Cₙ ||f||_{L²(dx)},
#
# the first uniform (dx/dμ = π√(x(1-x)) ≤ π/2), the second finite-dimensional.
###############################################################################

# ||v||_{L²} ≤ S₁ ||v||_s + S₂ ||v||_{L¹}: ||v||_{L²} ≤ ||v||_∞ ≤ ||v||_{W^{1,1}}
# ≤ ||v||_{W^{k,1}} by Sobolev embedding on [0,1], for either measure.
weak_by_strong_and_aux_bound(B::Chebyshev{S,L2}) where {S} = (1.0, 0.0)

# ||v||_{L²} ≤ W₁ ||ĉ||_{ℓ¹} + W₂ ||ĉ||_{ℓ∞}
# Both measures are probability measures and |T_m| ≤ 1, so
# ||v||_{L²} ≤ ||v||_∞ ≤ ||ĉ||_{ℓ¹} directly — no conversion factor.
bound_weak_norm_from_linalg_norm(B::Chebyshev{S,L2}) where {S} = (1.0, 0.0)

# ||ĉ||_{ℓ¹} ≤ A ||v||_{L²}:  ||c||_{ℓ¹} ≤ √n ||c||_{ℓ²} ≤ √(2n) ||v||_{L²(μ)}
function bound_linalg_norm_L1_from_weak(B::Chebyshev{S,L2}) where {S}
    # ||c||_{ℓ¹} ≤ √n ||c||_{ℓ²} ≤ √(2n) ||v||_{L²(μ)} ≤ √(2n) Cₙ ||v||_{L²(dx)},
    # the last step by `l2_measure_conversion_bounds`.
    _, C_n = l2_measure_conversion_bounds(B)
    return sqrt_round(2.0 ⊗₊ Float64(length(B), RoundUp), RoundUp) ⊗₊ C_n
end

# ||ĉ||_{ℓ∞} ≤ A ||v||_{L²}:  ||c||_{ℓ∞} ≤ ||c||_{ℓ²} ≤ √2 ||v||_{L²(μ)}
function bound_linalg_norm_L∞_from_weak(B::Chebyshev{S,L2}) where {S}
    # ||c||_{ℓ∞} ≤ ||c||_{ℓ²} ≤ √2 ||v||_{L²(μ)} ≤ √2 Cₙ ||v||_{L²(dx)}.
    _, C_n = l2_measure_conversion_bounds(B)
    return sqrt_round(2.0, RoundUp) ⊗₊ C_n
end

@doc raw"""
    weak_projection_error(B::Chebyshev{S, L2})

``L^2`` projection error per unit of ``\|f^{(k)}\|_{L^1}``, ``k`` = `B.k`, the quantity
both strong norms of this basis control (``W^{k,1}``, and [`WeightedSobolev`](@ref) with
``a_k = 1``).

It is the ``C^0`` interpolation bound of `_cheb_projection_C0`, from
[Trefethen2019; Theorems 7.1 and 7.2 (7.5)](@cite)
([NisoliTaylorCrush2023; Theorems 3.12 and 3.13](@cite)), used at
``ν = k-1``: ``\|f^{(k)}\|_{L^1}`` is the variation of ``f^{(k-1)}``.  Moving from
``[0,1]`` to ``[-1,1]`` divides that variation by ``2^{ν}``, and for the interpolant the
bound is ``4V/(π ν\, n(n-1)\cdots(n+1-ν))`` with ``n`` the degree, `length(B) - 1`;
Theorem 3.13 of [NisoliTaylorCrush2023](@cite) states it with ``2V``, the constant of the
truncated series.

Both ``dx`` and ``dμ`` are *probability* measures on ``[0,1]``, so
``\|\cdot\|_{L^2} \le \|\cdot\|_∞`` with constant 1 and the same bound serves
either measure with no conversion factor. It is the quantity already computed by
[`aux_normalized_projection_error`](@ref).

!!! note "A sharper bound is available for the orthogonal projection"
    Applying Parseval to Theorem 3.12 directly gives
    ``\|f - \hat π_n f\|_{L^2(μ)} \le (V\sqrt2/(π\sqrt{2ν+1}))\,(n-ν)^{-(ν+1/2)}``,
    half a power better. That is a bound on the **orthogonal** projection
    ``\hat π_n`` only; transferring it to the interpolant costs an ``\ell^1``
    aliasing estimate which gives the half power straight back, so it is not
    used here.
"""
weak_projection_error(B::Chebyshev{S,L2}) where {S} =
    aux_normalized_projection_error(B)

@doc raw"""
    strong_weak_bound(B::Chebyshev{S, L2})

``\|v\|_{W^{k,1}} \le M \|v\|_{L^2}`` on the span of the basis, obtained by
composing the existing `C1` estimate with ``\|v\|_{C^1} \le M' \|v\|_{L^2}``,
where ``M'`` comes from ``\|v\|_∞ \le \|\hat c\|_{ℓ^1}`` and the Markov bound
``\|v'\|_∞ \le 2(n-1)^2 \|\hat c\|_{ℓ^1}`` already used by
[`bound_weak_norm_from_linalg_norm`](@ref).
"""
function strong_weak_bound(B::Chebyshev{S,L2}) where {S}
    B_c1 = Chebyshev(B.p, B.k, C1)
    W₁, _ = bound_weak_norm_from_linalg_norm(B_c1)      # ||v||_{C1} ≤ W₁ ||ĉ||_{ℓ¹}
    A = bound_linalg_norm_L1_from_weak(B)               # ||ĉ||_{ℓ¹} ≤ A ||v||_{L²}
    return strong_weak_bound(B_c1) ⊗₊ W₁ ⊗₊ A
end

###############################################################################
# Norm interface for the Bernstein-ellipse strong norm
#
# Trefethen, ATAP, Thm 8.1: f analytic in E_ρ with |f| ≤ M has Chebyshev
# coefficients |a_0| ≤ M, |a_k| ≤ 2Mρ^{-k}; Thm 8.2 (8.3): the *interpolant*
# through n+1 Chebyshev points then satisfies ||f - p_n||_∞ ≤ 4Mρ^{-n}/(ρ-1).
# The basis interpolates, so (8.3) is the relevant one.
###############################################################################

# Degree of the interpolant: length(B) points carry degree length(B) - 1.
_cheb_degree(B::Chebyshev) = Float64(length(B) - 1, RoundDown)

@doc raw"""
    weak_projection_error(B::Chebyshev{Eρ, L2})

``\|f - p_n\|_{L^2(dx)} \le 4ρ^{-n}/(ρ-1)`` on the unit ball of the
[`Eρ`](@ref) norm, from [Trefethen2019; Theorem 8.2 (8.3)](@cite) — the interpolation
form, since this basis interpolates at the Chebyshev points. `dx` is a
probability measure on ``[0,1]``, so the sup-norm bound carries to ``L^2`` with
constant 1.
"""
function _bernstein_projection_error(B::Chebyshev)
    ρ = B.strong.ρ
    ρ > 1 || return Inf
    n = _cheb_degree(B)
    return (4.0 ⊘₊ (ρ ⊖₋ 1.0)) ⊗₊ (ρ^(-n))
end
weak_projection_error(B::Chebyshev{Eρ,L2}) = _bernstein_projection_error(B)

aux_normalized_projection_error(B::Chebyshev{Eρ,L2}) = weak_projection_error(B)

# ||v||_{L²(dx)} ≤ ||v||_∞ ≤ ||v||_{E_ρ}, since [-1,1] ⊂ E_ρ.
weak_by_strong_and_aux_bound(B::Chebyshev{Eρ,L2}) = (1.0, 0.0)

@doc raw"""
    strong_weak_bound(B::Chebyshev{Eρ, L2})

``\|v\|_{E_ρ} \le M\,\|v\|_{L^2(dx)}`` on the span of the basis. On ``E_ρ`` one
has ``|T_k| \le (ρ^k + ρ^{-k})/2 \le ρ^k``, so
``\|v\|_{E_ρ} \le ρ^{n}\|\hat c\|_{ℓ^1}``, and
[`bound_linalg_norm_L1_from_weak`](@ref) supplies ``\|\hat c\|_{ℓ^1}`` in terms
of the weak norm.
"""
function strong_weak_bound(B::Chebyshev{Eρ,L2})
    ρ = B.strong.ρ
    n = _cheb_degree(B)
    return (ρ^n) ⊗₊ bound_linalg_norm_L1_from_weak(B)
end

###############################################################################
# Bernstein ellipses
###############################################################################

@doc raw"""
    bernstein_point(ρ, θ)

The point of the Bernstein ellipse ``∂E_ρ`` at parameter `θ ∈ [0,1]`, namely
``z = (w + w^{-1})/2`` with ``w = ρ\,e^{2πiθ}``, which expands to

```math
z = \frac{ρ + ρ^{-1}}{2}\cos 2πθ \;+\; i\,\frac{ρ - ρ^{-1}}{2}\sin 2πθ .
```

`ρ` and `θ` may be intervals, in which case the result encloses the
corresponding arc.
"""
function bernstein_point(ρ, θ)
    a = (ρ + 1 / ρ) / 2
    b = (ρ - 1 / ρ) / 2
    twoπθ = 2 * interval(π) * θ
    return complex(a * cos(twoπθ), b * sin(twoπθ))
end

@doc raw"""
    bernstein_parameter(z)

The parameter ``ρ ≥ 1`` of the Bernstein ellipse through the point `z`.

``E_ρ`` has foci ``\pm 1`` and major axis ``ρ + ρ^{-1}``, so the focal-distance
characterisation of the ellipse gives

```math
s := |z-1| + |z+1| = ρ + ρ^{-1},
\qquad
ρ = \frac{s + \sqrt{s^2-4}}{2}.
```

Working through `s` keeps everything real: no complex square root, and hence no
branch cut to worry about (the two Joukowski preimages ``w`` and ``w^{-1}`` of
`z` give the same answer by construction). `z` may be a complex interval, and
the result then encloses the parameters of all points it contains.
"""
function bernstein_parameter(z)
    s = _cabs(z - 1) + _cabs(z + 1)
    disc = s * s - 4
    # s ≥ 2 always; clip the rounding of s² - 4 at 0 for z on [-1,1], where ρ = 1.
    disc = intersect_interval(disc, interval(0, Inf))
    isempty_interval(disc) && (disc = interval(0, 0))
    return (s + sqrt(disc)) / 2
end

_cabs(z) = sqrt(real(z) * real(z) + imag(z) * imag(z))

@doc raw"""
    bernstein_expansion(f, ρ; n = 1024) -> ρ_image

Rigorous lower bound on

```math
\min_{z \in ∂E_ρ} \; \texttt{bernstein\_parameter}(f(z)) ,
```

obtained by covering the boundary parameter with `n` intervals, enclosing the
image of each arc under `f`, and taking the smallest enclosure. `f` must accept
a `Complex{Interval}`.

`f` maps ``E_ρ`` strictly outside itself — it *expands* the ellipse — exactly
when the returned value exceeds `ρ`; see [`expands_bernstein_ellipse`](@ref).
This is the Chebyshev analogue of enclosing the image of an annulus and reading
off its inner and outer radii, as done for the Fourier/analytic setting; an
ellipse needs only the one number because ``∂E_ρ`` is a single curve.

# Example

The Chebyshev polynomials are exactly the maps ``T_m(E_ρ) = E_{ρ^m}``, so
`bernstein_expansion(z -> 2z^2 - 1, ρ)` returns ``ρ^2``.
"""
function bernstein_expansion(f, ρ; n::Integer = 1024)
    ρi = ρ isa Interval ? ρ : interval(ρ)
    lo = Inf
    for j = 1:n
        θ = interval((j - 1) / n, j / n)
        val = bernstein_parameter(f(bernstein_point(ρi, θ)))
        lo = min(lo, inf(val))
    end
    return lo
end

@doc raw"""
    expands_bernstein_ellipse(f, ρ; n = 1024) -> (expands, ρ_image)

Whether `f` maps ``∂E_ρ`` strictly outside ``E_ρ``, together with the certified
image parameter from [`bernstein_expansion`](@ref).

For an interval map this is the analytic expansion condition behind an
[`Eρ`](@ref) Lasota–Yorke inequality: if the forward map expands the ellipse
then its inverse branches contract into it, so the transfer operator preserves
analyticity on ``E_ρ``.
"""
function expands_bernstein_ellipse(f, ρ; n::Integer = 1024)
    ρ_image = bernstein_expansion(f, ρ; n = n)
    return (ρ_image > sup(ρ isa Interval ? ρ : interval(ρ)), ρ_image)
end

@doc raw"""
    to_symmetric_interval(f)

Conjugate a map of ``[0,1]`` into a map of ``[-1,1]``, `t ↦ 2f((t+1)/2) - 1`.

Bernstein ellipses live around ``[-1,1]`` while the dynamics in this package
live on ``[0,1]``, so this is what to wrap a branch in before handing it to
[`bernstein_expansion`](@ref).
"""
to_symmetric_interval(f) = t -> 2 * f((t + 1) / 2) - 1

###############################################################################
# Norm interface for weak L²(μ) / auxiliary L¹(μ)
#
# Parseval: ||f||²_{L²(μ)} = b̂₀² + ½ Σ_{k≥1} b̂ₖ², so
# ||ĉ||_{ℓ²}/√2 ≤ ||f||_{L²(μ)} ≤ ||ĉ||_{ℓ²}.  Every constant below follows from
# that alone, exactly as the Fourier ones follow from Parseval on the circle --
# which is the point of measuring against μ rather than dx.
###############################################################################

# ||v||_{L¹(μ)} ≤ ||v||_{L²(μ)}: Cauchy-Schwarz, μ a probability measure.
aux_weak_bound(B::Chebyshev{S,L2μ}) where {S<:NormKind} = 1.0

# ||v||_{L²(μ)} ≤ ||v||_∞ ≤ ||v||_{W^{k,1}} by Sobolev embedding on [0,1].
weak_by_strong_and_aux_bound(B::Chebyshev{S,L2μ}) where {S} = (1.0, 0.0)
# ...and ≤ ||v||_{E_ρ}, since [-1,1] ⊂ E_ρ.
weak_by_strong_and_aux_bound(B::Chebyshev{Eρ,L2μ}) = (1.0, 0.0)

# ||v||_{L²(μ)} ≤ ||ĉ||_{ℓ²} ≤ ||ĉ||_{ℓ¹}
bound_weak_norm_from_linalg_norm(B::Chebyshev{S,L2μ}) where {S} = (1.0, 0.0)

# ||ĉ||_{ℓ¹} ≤ √n ||ĉ||_{ℓ²} ≤ √(2n) ||v||_{L²(μ)} — no conversion factor, this
# is where measuring against μ pays for itself.
bound_linalg_norm_L1_from_weak(B::Chebyshev{S,L2μ}) where {S} =
    sqrt_round(2.0 ⊗₊ Float64(length(B), RoundUp), RoundUp)

# ||ĉ||_{ℓ∞} ≤ ||ĉ||_{ℓ²} ≤ √2 ||v||_{L²(μ)}
bound_linalg_norm_L∞_from_weak(B::Chebyshev{S,L2μ}) where {S} = sqrt_round(2.0, RoundUp)

# μ is a probability measure, so ||·||_{L²(μ)} ≤ ||·||_∞ and the sup-norm
# projection bounds carry over unchanged.
weak_projection_error(B::Chebyshev{S,L2μ}) where {S} =
    aux_normalized_projection_error(B)
weak_projection_error(B::Chebyshev{Eρ,L2μ}) = _bernstein_projection_error(B)
aux_normalized_projection_error(B::Chebyshev{Eρ,L2μ}) = _bernstein_projection_error(B)

function strong_weak_bound(B::Chebyshev{S,L2μ}) where {S}
    B_c1 = Chebyshev(B.p, B.k, C1)
    W₁, _ = bound_weak_norm_from_linalg_norm(B_c1)
    return strong_weak_bound(B_c1) ⊗₊ W₁ ⊗₊ bound_linalg_norm_L1_from_weak(B)
end

function strong_weak_bound(B::Chebyshev{Eρ,L2μ})
    return (B.strong.ρ^_cheb_degree(B)) ⊗₊ bound_linalg_norm_L1_from_weak(B)
end

@doc raw"""
    invariant_measure_strong_norm_bound(B::Chebyshev{WeightedSobolev}, D; dfly_coefficients)

``B/(1-A)`` in the weighted seminorm the basis carries.  The default coefficients are
`dfly(B.strong, aux_norm(B), D)`, which certifies ``(A, B)`` for the basis's own weights;
coefficients stated in another norm throw ([`check_dfly_coefficients`](@ref)).
"""
function invariant_measure_strong_norm_bound(
    B::Chebyshev{WeightedSobolev},
    D::Dynamic;
    dfly_coefficients = basis_dfly(B, D),
)
    check_dfly_coefficients(B, D, dfly_coefficients)
    return _fixed_point_strong_bound(dfly_coefficients)
end

@doc raw"""
    invariant_measure_strong_norm_bound(B::Chebyshev{W{k,l}}, D; dfly_coefficients)

The classical DFLY bound ``\|h\|_s \le B/(1-A)`` on the invariant density, as
for `Ulam`, `Hat` and `Fourier`. The analytic (`Eρ`) strong norm is degenerate,
`B = 0`, and is handled separately in `DFLY/Analytic.jl`, where the bound is `A`.

Without this method `distance_from_invariant` fails with a `MethodError` on any
`W^{k,1}` Chebyshev basis.
"""
function invariant_measure_strong_norm_bound(
    B::Chebyshev{W{k,l}},
    D::Dynamic;
    dfly_coefficients = basis_dfly(B, D),
) where {k,l}
    check_dfly_coefficients(B, D, dfly_coefficients)
    return _fixed_point_strong_bound(dfly_coefficients)
end

@doc raw"""
    bound_weak_norm_abstract(B::Chebyshev, D; dfly_coefficients)

A priori bound on ``\|L\|_{L^2 \to L^2}``.

Cauchy–Schwarz against the measure ``\sum_k |g_k'|\,δ_{g_k(x)}`` gives
``|Lf|^2 \le (L\mathbf 1)(L|f|^2)``; integrating and using ``\int L|f|^2 =
\int|f|^2`` yields

```math
\|L\|_{L^2\to L^2} \;\le\; \Big(\sup_{[0,1]} L\mathbf 1\Big)^{1/2}
\;\le\; \Big(\sum_k \frac{1}{\min_{[X_1,X_2]}|T_k'|}\Big)^{1/2},
```

which is what we compute when the dynamic is available. For the Lanford map
this gives 1.0732 against a measured ``\|Q\|_{L^2} = 1.0716``.

The package-wide convention elsewhere (`Ulam`, `Hat`, `Fourier`) is `B + 1`
from the Lasota–Yorke coefficients. That is fine when `B > 0`, but it
**degenerates to exactly 1 for the analytic strong norms**, where `B = 0` by
construction — and 1 is not an upper bound for ``\|L\|_{L^2}`` unless
``\sup L\mathbf 1 \le 1``. Hence the direct computation here. Without a dynamic,
or when a branch derivative is not bounded away from zero on the cover, an error is
thrown (until 2026-11-30 both cases returned `B + 1`).
"""
function bound_weak_norm_abstract(
    B::Chebyshev,
    D = nothing;
    dfly_coefficients = basis_dfly(B, D),
    n::Integer = 1024,
)
    check_dfly_coefficients(B, D, dfly_coefficients)
    D === nothing && throw(ArgumentError(
        "bound_weak_norm_abstract(::Chebyshev, D) needs the dynamic D"))
    S = 0.0
    for br in branches(D)
        lo = Inf
        for j = 1:n
            x = br.X[1] + (br.X[2] - br.X[1]) * interval((j - 1) / n, j / n)
            lo = min(lo, inf(abs(derivative(br.f, x))))
        end
        isfinite(lo) && lo > 0 || throw(DomainError(lo,
            "|T'| is not bounded away from 0 on a branch; no bound on ‖L‖_{L²}"))
        S = S ⊕₊ (1.0 ⊘₊ lo)
    end
    return sqrt_round(S, RoundUp)
end

###############################################################################
# L² norms for the Chebyshev basis
#
# The basis is not L²(dx)-orthonormal, so neither the vector nor the operator
# norm is the plain ℓ² one: the Lebesgue Gram matrix has to enter. For vectors
# this is just the quadratic form; for operators it is the Cholesky
# conjugation ‖M‖_{L²} = ‖U M U⁻¹‖₂, exact rather than a cond(G) inflation.
###############################################################################

const _CHEB_CHOL_CACHE = Dict{Tuple{Int,DataType,Int},Any}()

# Cholesky factor U of the Lebesgue Gram matrix (G = U'U), cached by size.
@doc raw"""
    _cheb_gram_factor(n, T; precision_bits = _default_chol_bits(T))

Cholesky factor `U` of the Lebesgue Gram matrix and its verified inverse,
cached by `(n, T, precision_bits)`.

!!! warning "`precision_bits` must track `setprecision`"
    `BallArithmetic.verified_cholesky` defaults to `precision_bits = 256`
    *regardless* of the ambient `setprecision(BigFloat, ...)`. 256 bits is ~77
    decimal digits, so leaving it at the default silently caps the enclosure of
    `U` at ~1e-75 and, through it, every downstream quantity. In the
    mixed-precision diffusion run this pinned the Poisson residual at
    `‖r̃‖ ≈ 8.8e-77` whether the working precision was 333 or 800 bits — the
    residual simply refused to improve. We therefore pass the *current* BigFloat
    precision by default.
"""
_default_chol_bits(::Type{BigFloat}) = precision(BigFloat)
_default_chol_bits(::Type{T}) where {T} = 256

function _cheb_gram_factor(
    n::Integer,
    ::Type{T};
    precision_bits::Integer = _default_chol_bits(T),
) where {T}
    get!(_CHEB_CHOL_CACHE, (Int(n), T, Int(precision_bits))) do
        Ui = _gram_cholesky_ball(_lebesgue_gram(n, T); precision_bits)
        # Cholesky factor: upper triangular, so back-substitution suffices.
        (Ui, _verified_inverse_upper_triangular(Ui))
    end
end

@doc raw"""
    _gram_cholesky_ball(G::Matrix{Interval{T}}; precision_bits) -> Matrix{Interval{T}}

An interval matrix `U`, upper triangular, containing the Cholesky factor ``G = U^*U`` of every
symmetric matrix in the interval matrix `G`, in particular of the exact Gram matrix it encloses.
The factorisation is of the **ball**, not of its midpoint: the midpoint-radius form of `G` goes
to `BallArithmetic._rumpogita2024_cholesky`, the method behind `verified_cholesky` (Rump and
Ogita, *Verified Error Bounds for Matrix Decompositions*, SIAM J. Matrix Anal. Appl. **45**(4)
(2024), 2155-2183, doi 10.1137/24M165096X, Section 4), which carries the radii of its input
through the residual ``X_G^*ÃX_G - I`` for every ``Ã`` of the ball. `verified_cholesky` itself
takes a point matrix, which is why the internal routine is called. In BigFloat it runs at
`precision_bits`. Throws if the verification fails.
"""
function _gram_cholesky_ball(
    G::AbstractMatrix{Interval{T}};
    precision_bits::Integer = _default_chol_bits(T),
) where {T}
    n = size(G, 1)
    Gb = BallMatrix(G)
    f() = BallArithmetic._rumpogita2024_cholesky(Gb)
    r = T === BigFloat ? setprecision(f, BigFloat, Int(precision_bits)) : f()
    r === nothing && error("verified Cholesky of the ball enclosing the Gram matrix failed")
    U = r.G
    return Interval{T}[interval(T, interval(U[i, j])) for i = 1:n, j = 1:n]
end

@doc raw"""
    normbound(B::Chebyshev, ::Type{L2}, v)

``\|v\|_{L^2(dx)} = \sqrt{c^{*}G_L c}`` for the coefficient vector `c`, with
`G_L` the Lebesgue Gram matrix — the basis is not orthonormal, so this is not
`‖c‖_{ℓ²}`.
"""
function normbound(B::Chebyshev, ::Type{L2}, v)
    G = _lebesgue_gram(length(B), Float64)
    c = [as_interval(Float64, x) for x in v]
    return sup(sqrt(abs(sum(c[i] * G[i, j] * c[j] for i in eachindex(c), j in eachindex(c)))))
end

@doc raw"""
    opnormbound(B::Chebyshev, ::Type{L2}, M)

``\|M\|_{L^2(dx)} = \|U M U^{-1}\|_2`` with `G_L = U^{*}U`; exact, with no
condition-number penalty. See [`gram_restrict_to_average_zero`](@ref).

The conjugated matrix is measured with [`_l2_opnorm_ball`](@ref), which prefers
the verified-SVD enclosure over the cheap `min(Collatz, √(‖·‖₁‖·‖_∞))` bound.
"""
function opnormbound(B::Chebyshev, ::Type{L2}, M::AbstractMatrix)
    n = length(B)
    U, Uinv = _cheb_gram_factor(n, Float64)
    Mi = [as_interval(Float64, x) for x in M]
    P = BallMatrix(U) * BallMatrix(Mi) * BallMatrix(Uinv)
    return _l2_opnorm_ball(P)
end

@doc raw"""
    opnormbound(B::Chebyshev, ::Type{L2}, v::AbstractVector)

A column vector is the operator ``\mathbb R \to U_h``, ``t \mapsto t\,v``, whose
operator norm is just ``\|v\|_{L^2(dx)}``. This is the `Q.e` of a
[`NonIntegralPreservingDiscretizedOperator`](@ref).
"""
opnormbound(B::Chebyshev, N::Type{L2}, v::AbstractVector) = normbound(B, N, v)

@doc raw"""
    opnormbound(B::Chebyshev, ::Type{L2}, w::Adjoint)

A covector is the operator ``U_h \to \mathbb R``, ``c \mapsto w^{*}c``, whose
operator norm is the **dual** norm

```math
\|w\|_{*} = \sup_{c\neq 0}\frac{|w^{*}c|}{\|c\|_{L^2(dx)}}
          = \sqrt{w^{*}G_L^{-1}w} = \|U^{-*}w\|_2 ,
```

with ``G_L = U^{*}U``. Note the ``G_L^{-1}``: measuring a covector with `G_L`,
as if its entries were the coefficients of a function, is a different (and for
an ill-conditioned Gram matrix a very different) quantity. This is the `Q.w` of
a [`NonIntegralPreservingDiscretizedOperator`](@ref) — for Chebyshev that is
the integral covector, which is genuinely not `e₁`.
"""
function opnormbound(B::Chebyshev, ::Type{L2}, w::LinearAlgebra.Adjoint)
    n = length(B)
    _, Uinv = _cheb_gram_factor(n, Float64)
    wv = [as_interval(Float64, x) for x in vec(collect(w'))]
    # ‖U^{-*} w‖₂ = ‖(Uinv)' w‖₂
    y = BallMatrix(collect(transpose(Uinv))) * BallVector(wv)
    return upper_bound_norm(y, 2.0)
end

###############################################################################
# The ℓ² Bernstein norm, and the resolvent in it
#
# ‖f‖_{E_ρ} = Σ|b_k|ρ^k is a weighted ℓ¹ norm, which the verified SVD cannot
# reach. Its ℓ² companion
#
#     ‖f‖_{E_ρ^{(2)}} = (Σ |b_k|² ρ^{2k})^{1/2} = ‖D c‖₂,   D = diag(ρ^k),
#
# is a DIAGONAL reweighting, so every induced matrix norm is an SVD of a
# conjugated matrix — exactly like the Gram conjugation used for L²(dx). On the
# (n+1)-dimensional subspace the two are equivalent,
#
#     ‖f‖_{E_ρ^{(2)}} ≤ ‖f‖_{E_ρ} ≤ √(n+1) ‖f‖_{E_ρ^{(2)}},
#
# by Cauchy–Schwarz, so a certificate obtained in one transfers to the other at
# a cost of √(n+1). Since the resolvent certificate is on the ABSTRACT operator
# and hence reusable at any size, it is computed once at a small `n`, where that
# factor — and the conditioning of `D` — are both mild.
###############################################################################

@doc raw"""
    bernstein_l2_resolvent_bound(B::Chebyshev, block::BallMatrix, z = 1.0; T = Float64)

Rigorous bound on ``\|(zI - Q_N)^{-1}\|`` in the ``ℓ^2`` Bernstein norm, for
`block` the mean-zero restriction returned by
[`gram_restrict_to_average_zero`](@ref).

`block` lives in the Gram coordinates ``y = Uc``, so the Bernstein weight has to
be pulled back: a mean-zero vector is ``c = U^{-1}[0; y']`` and its norm is
``\|W y'\|_2`` with ``W = (D U^{-1})[:, 2:\mathrm{end}]``. Writing
``S = W^{*}W = R^{*}R`` for the Cholesky factor `R`, the induced norm is
``\|R\,M\,R^{-1}\|_2``, so the bound is the verified SVD of
``R (zI - Q_N) R^{-1}`` inverted.

!!! warning "Conditioning: use a small basis"
    `D = diag(ρ^k)` has condition number `ρ^n` — 5^64 ≈ 5e44 — so the
    conjugation amplifies any error in `Q_N` by that factor. With `Q_N`
    assembled in `Float64` the result is meaningless beyond `n ≈ 32`
    (at ρ=2.5, n=64 it returns 1.3e9 in place of 2.4, exactly `1e-16·2.5^64`).
    This is not a limitation in practice: the certificate is on `L`, so it is
    computed once at small `n` and reused.
"""
function bernstein_l2_resolvent_bound(
    B::Chebyshev{Eρ},
    block::BallMatrix,
    z::Real = 1.0;
    T = Float64,
)
    n = length(B)
    ρ = T(B.strong.ρ)
    U, _ = _cheb_gram_factor(n, T)
    Uinv = _verified_inverse_upper_triangular(U)
    Dw = Diagonal([T(ρ)^(k - 1) for k = 1:n])
    W = (Dw * mid.(Uinv))[:, 2:end]                  # n × (n-1)

    # As in `gram_restrict_to_average_zero`, the Cholesky is verified for the
    # MIDPOINT of the metric; `chol.residual_norm` reports the gap.
    S = T.(transpose(W) * W)
    chol = BallArithmetic.verified_cholesky(Float64, S;
                                            precision_bits = _default_chol_bits(T))
    _verification_succeeded(chol) ||
        error("verified Cholesky of the Bernstein metric failed")
    Rc = chol.G
    Ri = Interval{T}[
        interval(T, interval(Rc[i, j]))
        for i = 1:(n-1), j = 1:(n-1)
    ]
    Rinv = _verified_inverse_upper_triangular(Ri)

    M = BallMatrix(Ri) * (block - z * I) * BallMatrix(Rinv)
    return BallArithmetic.svd_bound_L2_opnorm_inverse(M)
end

@doc raw"""
    bernstein_l1_l2_equivalence(B::Chebyshev{Eρ}) -> √n

The constant in ``\|f\|_{E_ρ} \le \sqrt n\,\|f\|_{E_ρ^{(2)}}`` on the span of
the basis (Cauchy–Schwarz, `n` coefficients). The reverse inequality holds with
constant 1.
"""
bernstein_l1_l2_equivalence(B::Chebyshev{Eρ}) = sqrt_round(Float64(length(B)), RoundUp)
