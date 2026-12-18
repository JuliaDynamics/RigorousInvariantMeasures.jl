###############################################################################
# The two routes of certify_spectral_gap_discretized (defined in Basis/Chebyshev.jl, where it was first
# written for the Chebyshev basis; its method is now generic in the basis): a dense route
# (Schur factorisation of the ball matrix, CertifScripts of CertifiedPseudospectra) and a
# matrix-free route (the splitting of CertifiedPseudospectra, arXiv:2610.30530).
#
# Both certify the spectral gap of the DISCRETIZED operator L + e w only, not of the transfer
# operator; the lift to the transfer operator is planned for the next release (docs/src/developer.md).
#
# The operator is Q = L + e w (operator_ballmatrix), not Q.L. The L² norm of the span of a basis
# that is not orthonormal is ‖c‖_G = (c*Gc)^{1/2}, G the Gram matrix; with any factor G = R*R,
# ‖A‖_G = ‖R A R⁻¹‖₂, so both routes certify the ℓ² resolvent of Â = R A R⁻¹, which is the L²
# resolvent of A. The factor is l2_gram_factor(B).
#
# checked: contour -- the contour is certified by CertifiedPseudospectra.CertifScripts
#   (run_certification, the successor of BallArithmetic's CertifScripts), called below.
# checked: arnoldi -- Arnoldi and the frame are CertifiedPseudospectra's eigendirections and
#   two_sided_frame (RigorousPseudospectra renamed), called below.
###############################################################################

import CertifiedPseudospectra
using CertifiedPseudospectra: LinOp, eigendirections, two_sided_frame, certify_split,
    certify_gap, certify_projector

export l2_gram_factor, operator_ballmatrix, conjugated_linop

const _eta_min = BallArithmetic.subnormal_min(Float64)

###############################################################################
# Factors of the Gram matrix
###############################################################################

"""
    GramFactor

A factor ``R`` of the ``L^2(dx)`` Gram matrix ``G = R^*R`` of a basis, carried as enclosures
of the exact ``R`` and ``R^{-1}``; see [`l2_gram_factor`](@ref).
"""
abstract type GramFactor end

"""
    DenseGramFactor(R, Rinv)

`R` an upper triangular interval matrix containing a factor of the exact Gram matrix,
``G = R^*R``, and `Rinv` an interval matrix containing the inverse of every matrix in `R`.
"""
struct DenseGramFactor{T} <: GramFactor
    R::Matrix{Interval{T}}
    Rinv::Matrix{Interval{T}}
end

@doc raw"""
    HatGramFactor(n)

The factor ``R = αI + βS`` of the Gram matrix of the hat basis on ``n \ge 3`` equispaced points
of the circle, ``(Sx)_i = x_{i+1 \bmod n}``. With ``h = 1/n`` the Gram matrix is
``G = \frac h6(4I + S + S^*)`` (``\int φ_i^2 = 2h/3``, ``\int φ_iφ_{i\pm1} = h/6``), and

```math
R^*R = (α^2 + β^2)I + αβ(S + S^*) = G
\quad\text{for}\quad
α = \sqrt{h/6}\,\frac{\sqrt6 + \sqrt2}2,\ β = \sqrt{h/6}\,\frac{\sqrt6 - \sqrt2}2,
```

since ``α^2 + β^2 = 4h/6`` and ``αβ = h/6``. ``R`` is circulant, hence normal, with eigenvalues
``α + βω``, ``ω^n = 1``: ``\|R\|_2 = α + β = \sqrt h`` and ``\|R^{-1}\|_2 \le 1/(α - β) =
\sqrt{3/h}``. Its inverse is ``R^{-1} = α^{-1}(I - cS)^{-1}`` with ``c = -β/α = \sqrt3 - 2``,
``|c| < 0.268``. `α`, `β`, `c` and `σ = 1/α` are stored as intervals.
"""
struct HatGramFactor <: GramFactor
    n::Int
    α::Interval{Float64}
    β::Interval{Float64}
    c::Interval{Float64}
    σ::Interval{Float64}
end

function HatGramFactor(n::Integer)
    n >= 3 || throw(ArgumentError("the hat Gram factor needs n ≥ 3, got $n"))
    s = sqrt(interval(1) / interval(6 * n))
    r6, r2 = sqrt(interval(6)), sqrt(interval(2))
    α = s * (r6 + r2) / interval(2)
    β = s * (r6 - r2) / interval(2)
    c = sqrt(interval(3)) - interval(2)
    return HatGramFactor(Int(n), α, β, c, interval(1) / α)
end

@doc raw"""
    l2_gram_factor(B::Basis) -> GramFactor or nothing

A factor of the ``L^2(dx)`` Gram matrix ``G_{ij} = \int φ_i φ_j\,dx`` of the basis, `nothing`
when the basis is orthonormal (``G = I``). Methods:

- `Fourier`: `nothing`, the functions ``e^{2πikx}`` being orthonormal on ``[0,1]``;
- `Chebyshev` with weak norm `L2`: a [`DenseGramFactor`](@ref) from the verified Cholesky
  factorisation of the ball enclosing the Lebesgue Gram matrix (`_cheb_gram_factor`); with weak
  norm `L2μ`, the diagonal factor [`gram_sqrt`](@ref) of the arcsine Gram matrix, so that the
  norm is that of ``L^2(μ)``;
- `Hat` on equispaced points: the circulant [`HatGramFactor`](@ref).

Other bases throw an `ArgumentError`.
"""
l2_gram_factor(B::Basis) =
    throw(ArgumentError("no L² Gram factor is implemented for a $(typeof(B))"))

l2_gram_factor(B::Fourier) = nothing

function l2_gram_factor(B::Chebyshev{S,L2}) where {S}
    U, Uinv = _cheb_gram_factor(length(B), Float64)
    return DenseGramFactor(U, Uinv)
end

l2_gram_factor(B::Chebyshev{S,L2μ}) where {S} =
    DenseGramFactor(Matrix(gram_sqrt(B)), Matrix(inv_gram_sqrt(B)))

function l2_gram_factor(B::Hat)
    n = length(B)
    p = B.p
    # the formula of HatGramFactor is for p = 0, 1/n, …, 1
    all(i -> in_interval(p[i], interval(i - 1) / interval(n)), eachindex(p)) ||
        throw(ArgumentError("the hat Gram factor needs equispaced points p = (0:n)/n"))
    return HatGramFactor(n)
end

# Interval matrices R and R⁻¹, for the dense route.
gram_dense(F::DenseGramFactor) = (F.R, F.Rinv)

function gram_dense(F::HatGramFactor)
    n = F.n
    R = zeros(Interval{Float64}, n, n)
    Rinv = zeros(Interval{Float64}, n, n)
    # (I - cS)⁻¹ = Σ_{k<n} c^k S^k / (1 - c^n), since S^n = I; (S^k)_{i, i+k mod n} = 1
    scale = F.σ / (interval(1) - F.c^n)
    for i = 1:n
        R[i, i] = F.α
        R[i, mod1(i + 1, n)] = F.β
        for k = 0:n-1
            Rinv[i, mod1(i + k, n)] = scale * F.c^k
        end
    end
    return R, Rinv
end

# Â = R A R⁻¹ as a ball matrix.
_conjugate(A::BallMatrix, ::Nothing) = A
function _conjugate(A::BallMatrix, F::GramFactor)
    R, Rinv = gram_dense(F)
    return BallMatrix(R) * A * BallMatrix(Rinv)
end

###############################################################################
# The rounding model of a composite matvec
###############################################################################

@doc raw"""
    _Stage

One factor ``X`` of a composite matvec, applied in floating point by `apply` (and ``X^*`` by
`adj`), with constants such that for every vector ``v``, real or complex,

```math
\|\mathrm{apply}(v) - Xv\|_2 \le η\|v\|_2 + ζ, \qquad \|X\|_2 \le \mathrm{nrm},
```

and the same for `adj` and ``X^*``, ``X`` being the exact factor (the true operator, the exact
Gram factor). ``η`` holds the rounding of the floating-point product and the distance from the
floating-point data to ``X``; ``ζ`` holds gradual underflow, which adds an absolute error of at
most half the smallest subnormal to each product and quotient (Higham, *Accuracy and Stability
of Numerical Algorithms*, 2nd ed., SIAM 2002, §2.1, (2.8)).
"""
struct _Stage{F,G}
    apply::F
    adj::G
    η::Float64
    ζ::Float64
    nrm::Float64
end

@doc raw"""
    _composite_rounding(stages) -> (E, Z)

For ``x \mapsto X_m\cdots X_1x`` computed as `stages[m].apply(⋯ stages[1].apply(x))`:
``\|\mathrm{fl}(X_m\cdots X_1x) - X_m\cdots X_1x\| \le E\|x\| + Z``. With ``v_j`` the computed
and ``t_j = X_jt_{j-1}`` the exact vectors, ``v_0 = t_0 = x``,

```math
v_j - t_j = \bigl(\mathrm{fl}(X_jv_{j-1}) - X_jv_{j-1}\bigr) + X_j(v_{j-1} - t_{j-1}),
```

so ``\|v_j - t_j\| \le η_j\|v_{j-1}\| + ζ_j + \mathrm{nrm}_j\|v_{j-1} - t_{j-1}\|`` and
``\|v_j\| \le (\mathrm{nrm}_j + η_j)\|v_{j-1}\| + ζ_j``; each bound is carried as a multiple of
``\|x\|`` plus a constant, rounded upward. For three factors ``A B C`` the multiple is
``\|A\|\|B\|η_C + \|A\|η_B(\|C\| + η_C) + η_A(\|B\| + η_B)(\|C\| + η_C)``.
"""
function _composite_rounding(stages)
    up, mu = BallArithmetic.add_up, BallArithmetic.mul_up
    er, ea = 0.0, 0.0      # ‖v_j − t_j‖ ≤ er‖x‖ + ea
    vr, va = 1.0, 0.0      # ‖v_j‖ ≤ vr‖x‖ + va
    for s in stages
        er, ea = up(mu(s.η, vr), mu(s.nrm, er)), up(up(mu(s.η, va), s.ζ), mu(s.nrm, ea))
        g = up(s.nrm, s.η)
        vr, va = mu(g, vr), up(mu(g, va), s.ζ)
    end
    return er, ea
end

_norm2_up(v::AbstractVector) = isempty(v) ? 0.0 : Float64(opnormbound(L2, collect(v)), RoundUp)
_l2_entrywise_up(M) = BallArithmetic.sqrt_up(BallArithmetic.mul_up(
    Float64(opnormbound(L1, M), RoundUp), Float64(opnormbound(Linf, M), RoundUp)))

# |fl(a) - a| for a ∈ x, where fl(a) = mid(x): the larger distance to an endpoint, rounded up;
# for a complex x, the sum of the bounds of the two parts
_rad_up(x::Interval) =
    max(BallArithmetic.sub_up(mid(x), inf(x)), BallArithmetic.sub_up(sup(x), mid(x)))
_rad_up(x::Complex{<:Interval}) = BallArithmetic.add_up(_rad_up(real(x)), _rad_up(imag(x)))
_mid(x::Interval) = mid(x)
_mid(x::Complex{<:Interval}) = complex(mid(real(x)), mid(imag(x)))

# midpoint and radius parts of the operator Q = L + e w; e and w are empty for an integral
# preserving operator
function _operator_parts(Q::DiscretizedOperator)
    L = Q.L
    if L isa SparseMatrixCSC
        nz = _ivl.(nonzeros(L))
        Lm = SparseMatrixCSC(L.m, L.n, copy(L.colptr), copy(L.rowval), _mid.(nz))
        Lr = SparseMatrixCSC(L.m, L.n, copy(L.colptr), copy(L.rowval), _rad_up.(nz))
    else
        Li = _ivl.(Matrix(L))
        Lm, Lr = _mid.(Li), _rad_up.(Li)
    end
    if Q isa NonIntegralPreservingDiscretizedOperator
        e = _ivl.(vec(collect(Q.e)))
        w = _ivl.(vec(collect(Q.w)))
    else
        e = w = Interval{Float64}[]
    end
    return Lm, Lr, _mid.(e), _rad_up.(e), _mid.(w), _rad_up.(w)
end

@doc raw"""
    _operator_stage(Q::DiscretizedOperator) -> _Stage

The operator ``A = L + e\,w`` applied as ``\mathrm{fl}(M_Lx + m_e(m_w\cdot x))``, ``M_L``,
``m_e``, ``m_w`` the midpoints, ``A`` any operator in the ball of `Q`.

Rounding (Higham, 2nd ed., §3.1, (3.4)-(3.5), inner products in any order, and §3.5): with at
most ``k`` nonzeros in each row and in each column of ``M_L`` and ``N`` the dimension,
``\mathrm{fl}(M_Lx) = (M_L + ΔL)x``, ``|ΔL| \le γ_k|M_L|``; ``s = \mathrm{fl}(m_w\cdot x) =
(m_w + Δw)x``, ``|Δw| \le γ_N|m_w|``; one rounding for ``m_e s`` and one for the sum, whence

```math
|\mathrm{fl}(Mx) - Mx| \le γ_{k+1}|M_L||x| + γ_{N+2}|m_e||m_w|^T|x|
```

componentwise, and in norm, with ``\|\,|M_L|\,\|_2 \le \sqrt{\|M_L\|_1\|M_L\|_\infty}``,
``ρ_M = γ_{k+1}\sqrt{\|M_L\|_1\|M_L\|_\infty} + γ_{N+2}\|m_e\|_2\|m_w\|_2``. For real data and a
complex ``x`` the computation splits into the real and imaginary parts of ``x``, each obeying the
bound, so the norm bound holds with the real ``γ``; for complex data the complex ``γ`` of
`gamma_bound` is used. The adjoint ``M_L^*x + \bar m_w(m_e^*x)`` has the same bound, ``k``
counting rows and columns.

Radius (Weyl's step): ``\|A - M\|_2 \le δ = \sqrt{\|\mathrm{rad}\,L\|_1\|\mathrm{rad}\,L\|_\infty}
+ \|m_e\|_2\|\mathrm{rad}\,w\|_2 + \|\mathrm{rad}\,e\|_2(\|m_w\|_2 + \|\mathrm{rad}\,w\|_2)``.

So ``η = ρ_M + δ``, ``\mathrm{nrm} = \sqrt{\|M_L\|_1\|M_L\|_\infty} + \|m_e\|_2\|m_w\|_2 + δ``,
and ``ζ = 2\sqrt N(k + 2)η_{\min} + 2\|m_e\|_2 N η_{\min}``, from at most ``k`` products in a
row of ``M_Lx``, one in ``m_es``, and ``N`` in ``s`` (whose error ``m_e`` multiplies), with
``η_{\min}`` the smallest subnormal and the factor 2 for the real and imaginary parts.
"""
function _operator_stage(Q::DiscretizedOperator)
    up, mu, sq = BallArithmetic.add_up, BallArithmetic.mul_up, BallArithmetic.sqrt_up
    Lm, Lr, em, er, wm, wr = _operator_parts(Q)
    N = size(Lm, 1)
    rank1 = !isempty(em)
    k = max(1, CertifiedPseudospectra._stencil_width(Lm))
    Tγ = eltype(Lm) <: Complex || eltype(em) <: Complex || eltype(wm) <: Complex ? ComplexF64 :
         Float64
    γ(m) = BallArithmetic.gamma_bound(m, Tγ)

    nL = _l2_entrywise_up(Lm)
    ne, nw = _norm2_up(em), _norm2_up(wm)
    ner, nwr = _norm2_up(er), _norm2_up(wr)
    ρM = mu(γ(k + 1), nL)
    δ = _l2_entrywise_up(Lr)
    if rank1
        ρM = up(ρM, mu(γ(N + 2), mu(ne, nw)))
        δ = up(up(δ, mu(ne, nwr)), mu(ner, up(nw, nwr)))
    end
    nrm = up(up(nL, rank1 ? mu(ne, nw) : 0.0), δ)
    ζ = mu(mu(2.0, sq(Float64(N))), mu(Float64(k + 2), _eta_min))
    rank1 && (ζ = up(ζ, mu(mu(2.0, ne), mu(Float64(N), _eta_min))))

    Lt = Lm isa SparseMatrixCSC ? sparse(adjoint(Lm)) : Matrix(adjoint(Lm))
    wc = conj.(wm)
    apply = rank1 ? (x -> Lm * x .+ em .* sum(wm .* x)) : (x -> Lm * x)
    adj = rank1 ? (x -> Lt * x .+ wc .* sum(conj.(em) .* x)) : (x -> Lt * x)
    return _Stage(apply, adj, up(ρM, δ), ζ, nrm)
end

@doc raw"""
    _gram_stages(F) -> (Rstage, Rinvstage)

The stages applying the Gram factor ``R`` and ``R^{-1}`` (and their adjoints).

For a [`DenseGramFactor`](@ref), with ``\tilde R`` the midpoint of the ball of `F.R` (upper
triangular, ``N`` the dimension), ``N_{\mathrm{inv}}`` an upper bound on the norm of the ball of
`F.Rinv`, which contains ``\tilde R^{-1}`` and the exact ``R^{-1}``:

- ``R``: ``\tilde Rx`` by inner products of length ``\le N``, so
  ``η = γ_N\sqrt{\|\tilde R\|_1\|\tilde R\|_\infty} + \sqrt{\|\mathrm{rad}\|_1\|\mathrm{rad}\|_\infty}``;
- ``R^{-1}``: back substitution with ``\tilde R``. By Higham, 2nd ed., Theorem 8.5,
  ``(\tilde R + ΔR)\hat y = x`` with ``|ΔR| \le γ_N|\tilde R|`` (in any order of evaluation), so
  with ``y = \tilde R^{-1}x``, ``\hat y - y = -\tilde R^{-1}ΔR\hat y`` and, for
  ``θ = γ_NN_{\mathrm{inv}}\sqrt{\|\tilde R\|_1\|\tilde R\|_\infty} < 1``,
  ``\|\hat y - y\| \le \frac{θ}{1-θ}N_{\mathrm{inv}}\|x\|``; the distance from
  ``\tilde R^{-1}`` to the exact inverse is at most twice the radius of `F.Rinv` in norm. With
  underflow the residual gains ``|d_i| \le (N + |\tilde r_{ii}|)η_{\min}``, which adds
  ``N_{\mathrm{inv}}\sqrt N(N + \max|\tilde r_{ii}|)η_{\min}/(1-θ)`` (twice, for the real and
  imaginary parts).

For a [`HatGramFactor`](@ref), ``\tilde α, \tilde β, \tilde c, \tilde σ`` the midpoints, ``r``
an upper bound on ``|c|``, ``u`` the unit roundoff:

- ``R``: ``\tilde αx_i + \tilde βx_{i+1}``, an inner product of length 2:
  ``η = γ_2(|\tilde α| + |\tilde β|) + |\tilde α - α| + |\tilde β - β|``, ``\mathrm{nrm} = α + β``;
- ``R^{-1} = σ(I - cS)^{-1}``: ``K`` Horner steps ``v_j = \mathrm{fl}(x + \mathrm{fl}(\tilde c
  Sv_{j-1}))``, ``v_0 = x``, then ``\mathrm{fl}(\tilde σv_K)``. The exact
  ``u_j = x + cSu_{j-1}`` gives ``u_K = \sum_{k\le K}c^kS^kx``, at distance at most
  ``r^{K+1}/(1-r)\|x\|`` from ``(I - cS)^{-1}x``. Each step commits
  ``\le u\|x\| + γ_2|\tilde c|\|v_{j-1}\| + 2\sqrt Nη_{\min}`` and
  ``v_j - u_j = (\text{that}) + (\tilde c - c)Sv_{j-1} + cS(v_{j-1} - u_{j-1})``, so
  ``E_j \le u + (γ_2|\tilde c| + |\tilde c - c|)V_{j-1} + rE_{j-1}`` with
  ``V_j \le 1/(1-r) + E_j`` (and the same recursion for the absolute parts); the last product
  adds ``(u|\tilde σ| + |\tilde σ - σ|)\|v_K\|``. ``\mathrm{nrm} = σ/(1 - r)``.
"""
function _gram_stages(F::DenseGramFactor)
    up, mu, sq = BallArithmetic.add_up, BallArithmetic.mul_up, BallArithmetic.sqrt_up
    Rb = BallMatrix(F.R)
    Rinvb = BallMatrix(F.Rinv)
    Rt = Matrix(Rb.c)
    istriu(Rt) || error("the Gram factor is not upper triangular")
    N = size(Rt, 1)
    γN = BallArithmetic.gamma_bound(N, Float64)
    nRabs = _l2_entrywise_up(Rt)
    nR = upper_bound_L2_opnorm(Rb)
    Ninv = upper_bound_L2_opnorm(Rinvb)

    ηR = up(mu(γN, nRabs), _l2_entrywise_up(Rb.r))
    ζR = mu(mu(2.0, sq(Float64(N))), mu(Float64(N), _eta_min))
    RU = UpperTriangular(Rt)
    Rstage = _Stage(x -> RU * x, x -> RU' * x, ηR, ζR, nR)

    θ = mu(mu(γN, Ninv), nRabs)
    θ < 1 || error("back substitution with the Gram factor: θ = $θ ≥ 1")
    omθ = BallArithmetic.sub_down(1.0, θ)
    ηinv = up(BallArithmetic.div_up(mu(θ, Ninv), omθ), mu(2.0, _l2_entrywise_up(Rinvb.r)))
    τ = maximum(abs, diag(Rt))
    ζinv = BallArithmetic.div_up(
        mu(mu(2.0, Ninv), mu(sq(Float64(N)), mu(up(Float64(N), τ), _eta_min))), omθ)
    Rinvstage = _Stage(x -> RU \ x, x -> RU' \ x, ηinv, ζinv, Ninv)
    return Rstage, Rinvstage
end

const _HAT_HORNER_STEPS = 40

function _gram_stages(F::HatGramFactor)
    up, mu, sq = BallArithmetic.add_up, BallArithmetic.mul_up, BallArithmetic.sqrt_up
    N = F.n
    u = BallArithmetic.unit_roundoff(Float64)
    γ2 = BallArithmetic.gamma_bound(2, Float64)
    sqN2 = mu(2.0, sq(Float64(N)))

    α̃, β̃, c̃, σ̃ = mid(F.α), mid(F.β), mid(F.c), mid(F.σ)
    ηR = up(up(mu(γ2, up(abs(α̃), abs(β̃))), _rad_up(F.α)), _rad_up(F.β))
    ζR = mu(sqN2, mu(2.0, _eta_min))
    Rstage = _Stage(x -> α̃ .* x .+ β̃ .* circshift(x, -1),
                    x -> α̃ .* x .+ β̃ .* circshift(x, 1), ηR, ζR, sup(F.α + F.β))

    K = _HAT_HORNER_STEPS
    r = sup(abs(F.c))
    r < 1 || error("the Neumann series of the hat Gram factor does not converge")
    omr = BallArithmetic.sub_down(1.0, r)
    loc = up(mu(γ2, abs(c̃)), _rad_up(F.c))
    ηstep = mu(sqN2, _eta_min)
    Er, Ea = 0.0, 0.0
    Vr, Va = 1.0, 0.0
    for _ = 1:K
        Er = up(up(u, mu(loc, Vr)), mu(r, Er))
        Ea = up(up(ηstep, mu(loc, Va)), mu(r, Ea))
        Vr = up(BallArithmetic.div_up(1.0, omr), Er)
        Va = Ea
    end
    trunc = BallArithmetic.div_up(BallArithmetic.pow_up(r, K + 1), omr)
    σ̄ = sup(abs(F.σ))
    last = up(mu(u, abs(σ̃)), _rad_up(F.σ))
    ηinv = up(mu(last, Vr), mu(σ̄, up(Er, trunc)))
    ζinv = up(up(mu(last, Va), mu(σ̄, Ea)), ηstep)
    horner(shift) = x -> begin
        v = copy(x)
        for _ = 1:K
            v = x .+ c̃ .* circshift(v, shift)
        end
        σ̃ .* v
    end
    Rinvstage = _Stage(horner(-1), horner(1), ηinv, ζinv, BallArithmetic.div_up(σ̄, omr))
    return Rstage, Rinvstage
end

@doc raw"""
    conjugated_linop(B::Basis, Q::DiscretizedOperator) -> (op, info)

The operator ``Â = RAR^{-1}`` of the ``L^2(dx)`` norm of the span of `B` (``A = L + e\,w`` any
operator in the ball of `Q`, ``R`` = [`l2_gram_factor`](@ref)`(B)`, the identity when that is
`nothing`), as a matrix-free `CertifiedPseudospectra.LinOp`.

[`_composite_rounding`](@ref) of the stages ``R^{-1}, A, R`` (and ``R^*, A^*, R^{-*}`` for the
adjoint) gives ``\|\mathrm{fl}(Ây) - Ây\| \le E\|y\| + Z`` for every ``y``. eq:roundA of
arXiv:2610.30530 (CertifiedPseudospectra `src/operator.jl`) asks for
``ε_A\|Â\|\|y\| + η_A``; `CertifiedPseudospectra.norm_lower` gives ``a_{\mathrm{lo}} \le
\|Â\|`` from one application, and ``ε_A = E/a_{\mathrm{lo}}`` (rounded up), ``η_A = Z``.
The certificate then holds for every operator in the ball of `Q`, the true one among them.
`info` holds `E`, `Z`, `a_lo`, `epsA`, `etaA`, the two maps and the Gram factor.
"""
function conjugated_linop(B::Basis, Q::DiscretizedOperator)
    n = size(Q.L, 1)
    Ast = _operator_stage(Q)
    F = l2_gram_factor(B)
    if F === nothing
        fwd, bwd = (Ast,), (Ast,)
        Amul, Aadj = Ast.apply, Ast.adj
    else
        Rs, Ris = _gram_stages(F)
        fwd = (Ris, Ast, Rs)
        bwd = (Rs, Ast, Ris)
        Amul = x -> Rs.apply(Ast.apply(Ris.apply(x)))
        Aadj = x -> Ris.adj(Ast.adj(Rs.adj(x)))
    end
    Ef, Zf = _composite_rounding(fwd)
    Eb, Zb = _composite_rounding(bwd)
    E, Z = max(Ef, Eb), max(Zf, Zb)
    # norm_lower sums the squares of the real entries of its output: a complex vector is passed
    # as its real and imaginary parts, which have the same 2-norm
    a_lo = CertifiedPseudospectra.norm_lower(x -> (y = Amul(x); vcat(real(y), imag(y))), n, E, Z)
    epsA = BallArithmetic.div_up(E, a_lo)
    op = LinOp(Amul, Aadj, n; epsA, etaA = Z)
    return op, (; E, Z, a_lo, epsA, etaA = Z, Amul, Aadj, gram = F)
end

###############################################################################
# The two routes
###############################################################################

# The radius of the contour from the Float64 estimate λ̃₂ of the second modulus and, when the
# lift is wanted, the DFLY contraction a: a free choice in (max(λ̃₂, a), 1).
function _contour_radius(λ̃₂, radius, a = nothing)
    ℓ = a === nothing ? λ̃₂ : max(λ̃₂, a)
    r = if radius === :geometric
        sqrt(ℓ)
    elseif radius === :arithmetic
        (ℓ + 1.0) / 2
    elseif radius isa Real
        Float64(radius)
    else
        throw(ArgumentError("radius must be :geometric, :arithmetic or a number, got $radius"))
    end
    ℓ < r < 1.0 || throw(ArgumentError(a === nothing ?
        "the radius $r of the contour is not in (λ̃₂, 1) = ($λ̃₂, 1)" :
        "the radius $r of the contour is not in (max(λ̃₂, a), 1) = ($ℓ, 1), λ̃₂ = $λ̃₂, a = $a"))
    return r
end

# A lower bound on min |z| over the closed polygon through `vertices`: the distance from 0 to a
# side is at least the distance to its line, |a × b|/|b − a|, rounded downward.
function _min_abs_polygon(vertices)
    m = Inf
    N = length(vertices)
    for i = 1:N
        p, q = vertices[i], vertices[mod1(i + 1, N)]
        px, py = interval(real(p)), interval(imag(p))
        qx, qy = interval(real(q)), interval(imag(q))
        m = min(m, inf(abs(px * qy - py * qx) / sqrt((qx - px)^2 + (qy - py)^2)))
    end
    return m
end

# The rate the lift needs |z| above: A for a pair or a triple, min_j α_j^{1/j} for the pairs of
# the iterates L^j, rounded upward.
_dfly_rate(c::DFLYCoefficients) = Float64(c.A, RoundUp)
_dfly_rate(c) = _is_pair(c) ? Float64(first(c), RoundUp) :
                minimum(BallArithmetic.root_up(Float64(first(p), RoundUp), j)
                        for (j, p) in enumerate(c))

function _second_modulus(eigenvalues)
    length(eigenvalues) >= 2 ||
        error("fewer than two eigenvalue estimates to place the contour")
    idx_1 = argmin(abs.(eigenvalues .- 1.0))
    return maximum(abs(eigenvalues[i]) for i in eachindex(eigenvalues) if i != idx_1), idx_1
end

function _spectral_gap_dense(B, Q; radius, samples, a = nothing)
    F = l2_gram_factor(B)
    Â = _conjugate(operator_ballmatrix(Q), F)

    schur_data = CertifScripts.compute_schur_and_error(Â)
    S = schur_data[1]
    λ̃₂, idx_1 = _second_modulus(diag(S.T))
    r = _contour_radius(λ̃₂, radius, a)
    circle = CertifScripts.CertificationCircle(0.0 + 0.0im, r; samples = samples)

    cert = CertifScripts.run_certification(Â, circle; schur_data = schur_data)
    M_inf = cert.resolvent_original
    isfinite(M_inf) || error("the resolvent bound on the contour is not finite: M_inf = $M_inf")

    # ρ ≥ max_{z ∈ Γ} |z| and ρ ≥ ℓ(Γ)/(2π). The maximum of |z| on a side is attained at an end;
    # every sample lies on Γ, so the maximum over the samples is the maximum over Γ.
    vertices = CertifScripts.points_on(circle)
    ρ = maximum(abs_or_mag(c.z) for c in cert.certification_log)
    ρ = max(ρ, maximum(abs_or_mag, vertices))
    Nv = length(vertices)
    sides = [begin
                 p, q = vertices[i], vertices[mod1(i + 1, Nv)]
                 dx = interval(real(q)) - interval(real(p))
                 dy = interval(imag(q)) - interval(imag(p))
                 sqrt(dx^2 + dy^2)
             end for i = 1:Nv]
    half_length = sup(sum(sides) / (2 * interval(π)))
    half_length <= ρ || error("ℓ(Γ)/(2π) = $half_length exceeds max |z| on Γ = $ρ")
    ρ < 1.0 || error("the contour does not lie in the unit disc: max |z| on Γ = $ρ")
    min_abs_z = _min_abs_polygon(vertices)
    a === nothing || min_abs_z > a ||
        error("min |z| on Γ ≥ $min_abs_z does not exceed the DFLY contraction a = $a")

    # Nisoli (2026), arXiv:2602.19435, Lemma 2.9, with ℓ(Γ)/(2π) ≤ ρ, rounded upward
    ε_K = Float64(cert.errT, RoundUp)
    α = ε_K ⊗₊ M_inf
    α < 1.0 || error("small-gain condition fails: α = ε_K · M_∞ = $α ≥ 1; δ_P is not certified")
    δ_P = ρ ⊗₊ (M_inf ⊗₊ M_inf) ⊗₊ ε_K ⊘₊ (1.0 ⊖₋ α)

    return (spectral_gap = 1.0 ⊖₋ ρ, ρ = ρ, min_abs_z = min_abs_z, M_inf = M_inf,
            projector_error = δ_P,
            second_largest_estimate = λ̃₂, route = :dense, gram = F,
            α = α, certification = cert, schur_data = schur_data, eigenvalue_index = idx_1)
end

function _spectral_gap_krylov(B, Q; radius, ks, Leig, order, a = nothing)
    op, info = conjugated_linop(B, Q)
    n = op.n
    _, θ = eigendirections(info.Amul, n, 0.0; L = Leig)
    λ̃₂, _ = _second_modulus(θ)
    r = _contour_radius(λ̃₂, radius, a)
    # the contour is the circle |z| = r itself; r > a is checked in _contour_radius

    Qf, _ = two_sided_frame(info.Amul, info.Aadj, n, r; ks, Leig, T = op.T)
    sc = certify_split(op, Qf; target = r, compression = :full, order)
    g = certify_gap(sc, r)
    g.certified || error("certify_gap did not certify one eigenvalue outside |z| = $r " *
                         "(count = $(g.count), circle ok = $(g.exterior.ok), " *
                         "‖G22‖ < $(sc.gbar))")
    # M_inf ≥ sup_{|z| = r} ‖(Â - zI)^{-1}‖₂: the reciprocal of the floor of the arc cover of the circle
    g.exterior.floor > 0 || error("the floor of the arc cover of |z| = $r is not positive")
    M_inf = 1.0 ⊘₊ g.exterior.floor
    # prop:projector on the isolation disc of the eigenvalue outside |z| = r (cor:agree), which
    # lies in {|z| > r}: its Riesz projector is that of the spectrum outside the circle
    (g.isolated && length(g.discs) == 1) ||
        error("certify_gap found no isolation disc for the eigenvalue outside |z| = $r")
    d = only(g.discs)
    p = certify_projector(sc, d.center, d.radius; check = d.check)
    p.ok || error("certify_projector failed on |z - $(d.center)| = $(d.radius)")

    return (spectral_gap = 1.0 ⊖₋ r, ρ = r, min_abs_z = r, M_inf = M_inf, projector_error = p.bound,
            second_largest_estimate = λ̃₂, route = :krylov, gram = info.gram,
            split = sc, gap = g, projector = p, linop = info)
end
