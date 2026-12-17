# The Fourier scheme with strong W^{k,1} and weak W^{k-1,2}, the weighted norm
# ||f||_w^2 = sum_{r<k} w_r ||f^(r)||_2^2: the Galerkin matrix in the w-orthonormal basis, the
# projection bound, the resolvent of the Galerkin matrix on the mean-zero modes, and R_s by
# two_norm_resolvent_lift (Proposition B.1 of the Diffusion paper, arXiv:2612.09220). Moved from DiffusionExperiments,
# branch wk1-hk-trial, 29d6b1a (src/SobolevHk.jl, src/FourierTheorem.jl), to the signature of
# wk1_hk_constants in DFLY/Sobolev.jl.

export hk_conjugate, hk_projection_bound, wk1_hk_resolvent

@doc raw"""
    hk_conjugate(Q, k, w) -> Matrix

The matrix of ``Q_N`` in the orthonormal basis ``e_j/ω_j^{1/2}`` of ``(U_N, \langle\cdot,\cdot\rangle_w)``,
``ω_j = \sum_{r<k}w_r(2πj)^{2r}``: ``\tilde Q_{ij} = ω_i^{1/2}Q_{ij}ω_j^{-1/2}``, indexed ``-N:N``.
The Fourier basis is orthogonal for ``\langle\cdot,\cdot\rangle_w``, so the spectral norm of a matrix in
this basis is the operator norm in ``\|\cdot\|_w``, and ``Π_N`` is the orthogonal projection.
"""
function hk_conjugate(Q::AbstractMatrix{Complex{Interval{T}}}, k::Integer,
                      w::AbstractVector{<:Real}) where {T}
    n = size(Q, 1)
    N = (n - 1) ÷ 2
    twoπ = 2 * interval(T, π)
    sω = [sqrt(sum(interval(T, w[r+1]) * (twoπ * j)^(2r) for r in 0:k-1)) for j in -N:N]
    return [Q[a, b] * (sω[a] / sω[b]) for a in 1:n, b in 1:n]
end

@doc raw"""
    hk_projection_bound(N, k, w; T = BigFloat) -> Interval

``K_N \ge \sup\{\|f - Π_Nf\|_w : V(f) \le 1\}`` for the Fourier projection ``Π_N`` onto
``|j| \le N``, ``V(f) = \|f^{(k)}\|_{L^1}``, ``\|f\|_w^2 = \sum_{r<k}w_r\|f^{(r)}\|_{L^2}^2``. For ``j \ne 0``,
``k`` integrations by parts give ``|\hat f_j| \le V(f)/(2π|j|)^k``, and
``\|f - Π_Nf\|_w^2 = \sum_{|j|>N}\sum_{r<k}w_r(2πj)^{2r}|\hat f_j|^2``, so
```math
K_N^2 = \sum_{r<k}w_r(2π)^{-2(k-r)}\,2\sum_{j>N}j^{-2(k-r)}
\le \sum_{r<k}w_r(2π)^{-2(k-r)}\frac{2N^{1-2(k-r)}}{2(k-r)-1},
```
the tail bounded by the integral of the decreasing function ``x^{-2(k-r)}`` over ``[N, \infty)``.
"""
function hk_projection_bound(N::Integer, k::Integer, w::AbstractVector{<:Real}; T = BigFloat)
    twoπ = 2 * interval(T, π)
    Ni = interval(T, N)
    s = interval(T, 0)
    for r in 0:k-1
        q = 2(k - r)
        s += interval(T, w[r+1]) * twoπ^(-q) * 2 * Ni^(1 - q) / (q - 1)
    end
    return sqrt(s)
end

@doc raw"""
    _fourier_resolvent(Q) -> (RN, Rbar, minv, Δ)

``R_N \ge \|(I - Q)^{-1}\|_2`` on ``U_N^0 = \operatorname{span}\{e_j : j \ne 0\}`` for the
enclosure `Q` indexed by ``j = -N:N``: the verified SVD bound `minv` on the inverse of the
Float64 midpoint of ``I - Q`` (BallArithmetic), lifted to the enclosure by the Banach lemma with
``Δ \ge \|E\|_2`` for every ``E`` with ``|E_{jk}| \le D_{jk}``, ``D_{jk}`` the modulus of the distance
of the entry of the enclosure from that midpoint, rounded up: [`_l2_opnorm_ball`](@ref) of the ball
of centre zero and radius ``D``; and ``\bar R = \max\{1, R_N\}``.
"""
function _fourier_resolvent(Q::AbstractMatrix{Complex{Interval{T}}}) where {T}
    n = size(Q, 1)
    N = (n - 1) ÷ 2
    z = N + 1
    keep = [i for i = 1:n if i != z]
    pt(v) = [complex(interval(T, real(x)), interval(T, imag(x))) for x in v]
    M = LinearAlgebra.I - Q[keep, keep]
    Mf = ComplexF64.(map(x -> complex(mid(real(x)), mid(imag(x))), M))
    minv = BallArithmetic.svd_bound_L2_opnorm_inverse(BallArithmetic.BallMatrix(Mf))
    D = [sup(sqrt(interval(T, mag(real(x)))^2 + interval(T, mag(imag(x)))^2)) for x in (M .- pt(Mf))]
    Δ = interval(T, _l2_opnorm_ball(BallArithmetic.BallMatrix(zeros(Complex{T}, size(D)), D)))
    mi = interval(T, minv)
    sup(mi * Δ) < 1 || error("R_N not certified at N = $N")
    RN = mi / (1 - mi * Δ)
    return RN, max(interval(T, 1), RN), minv, Δ
end

@doc raw"""
    wk1_hk_resolvent(Q, p, k, w; periodic = true, onestep = true, λ = p[2, 2]) -> NamedTuple

``R_s \ge \|(I - L)^{-1}\|`` on the mean-zero functions of ``W^{k,1}``, ``\|f\|_s = \|f\|_w + V(f)``,
from [`two_norm_resolvent_lift`](@ref) (Proposition B.1 of the Diffusion paper, arXiv:2612.09220) with ``E_{s\to w} = 1``,
the constants of [`wk1_hk_constants`](@ref), ``\bar R = \max\{1, R_N\}``, ``R_N`` the resolvent at 1 of
[`hk_conjugate`](@ref) on ``j \ne 0``, and
``δ_N = K_N(\|L\|_{s\to s} + M_w) \ge \|L - Π_NLΠ_N\|_{s\to w}``: ``\|(I - Π_N)Lf\|_w \le K_NV(Lf)``,
``\|Π_NL(I - Π_N)f\|_w \le M_wK_NV(f)``, and ``\|L\|_{s\to s} \le \max\{A, M_w + B_w\}`` from
``\|Lf\|_w + V(Lf) \le (M_w + B_w)\|f\|_w + AV(f)``. The proof of the lift uses the Lasota–Yorke
inequality only as ``V(Lu) \le AV(u) + B\|u\|``, with ``\|u\|`` the weak norm. `Q` is the Galerkin
matrix of ``Π_NLΠ_N`` in the Fourier basis, indexed ``-N:N``, with entries in `Complex{Interval{T}}`.
"""
function wk1_hk_resolvent(Q::AbstractMatrix{Complex{Interval{T}}}, p::AbstractMatrix, k::Integer,
                          w::AbstractVector{<:Real}; periodic::Bool = true, onestep::Bool = true,
                          λ = p[2, 2]) where {T}
    N = (size(Q, 1) - 1) ÷ 2
    c = wk1_hk_constants(p, k, w; periodic = periodic, onestep = onestep, T = T, λ = λ)
    KN = hk_projection_bound(N, k, w; T = T)
    Ls = max(c.A, c.Mw + c.Bw)
    δN = KN * (Ls + c.Mw)
    RN, Rbar, minv, Δ = _fourier_resolvent(hk_conjugate(Q, k, w))
    lift = two_norm_resolvent_lift(c.A, c.Bw, Rbar, δN; E_sw = 1, T = T)
    return (N = N, k = k, A = c.A, Bw = c.Bw, Mw = c.Mw, C = c.C, KN = KN, δN = δN, RN = RN,
            minv = minv, Δ = Δ, DN = lift.D, Rs = lift.R)
end
