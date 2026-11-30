"""
Functions to estimate Q|_{U^0}. See our paper for details.
"""

using LinearAlgebra
using SparseArrays


export norms_of_powers,
    refine_norms_of_powers,
    norms_of_powers_dfly,
    norms_of_powers_trivial,
    norms_of_powers_from_coarser_grid,
    norms_of_powers_from_coarser_grid_recursive,
    norms_of_powers_resolvent

"""
Returns the maximum number of (structural) nonzeros in a row of A
"""
function max_nonzeros_per_row(A::SparseMatrixCSC)
    rows = rowvals(A)
    m, n = size(A)
    nonzeros_in_each_row = zeros(eltype(rows), m)
    for i in rows
        nonzeros_in_each_row[i] += 1
    end
    return maximum(nonzeros_in_each_row)
end

function max_nonzeros_per_row(A::Matrix)
    m, n = size(A)
    return n
end



"""
γₙ constants for floating point error estimation, as in [Higham, Accuracy and Stability of Numerical Algorithms]
"""
function gamma(T, n::Integer)
    u = eps(T)
    nu = u ⊗₊ T(n) #TODO: in theory, this should be rounded up/down. In practice, all integers up to 2^53 or so fit in Float64, so it won't be needed.
    return nu ⊘₊ (one(T) ⊖₋ nu)
end

# FastRounding supplies `⊗₊` and the rest for Float32 and Float64 only, so the
# method above cannot run at BigFloat. MPFR does honour `setrounding`, which
# Julia no longer supports for Float64, so the BigFloat case is written with the
# `setrounding ... do` blocks used throughout BallArithmetic. The numerator is
# rounded up and the denominator down, so that the quotient is an upper bound.
function gamma(::Type{BigFloat}, n::Integer)
    nu = setrounding(BigFloat, RoundUp) do
        eps(BigFloat) * BigFloat(n)
    end
    den = setrounding(BigFloat, RoundDown) do
        one(BigFloat) - nu
    end
    return setrounding(BigFloat, RoundUp) do
        nu / den
    end
end

using ProgressMeter
"""
Estimates the norms ||Q||, ||Q^2||, ... ||Q^m|| on U^0.

U is the matrix [ones(1,n-1); -I_(n-1,n-1)]. It is currently assumed that
f*U==0 (i.e., all elements of f are equal).

f must be an interval vector.

The following constants may be specified as keyword arguments:

normQ, normE, normv0, normEF, normIEF, normN

otherwise they are computed (which may be slower).

e and f must be specified in case is_integral_preserving==false
In case is_integral_preserving is true, they may be specified but they are then ignored.

Implementation note: currently we perform this computation one column at a time,
to be able to scale (slowly) to cases with large size; for moderate sizes, it would
indeed be better to do the computation all columns at the same time, in BLAS level 3.
"""
function norms_of_powers(
    B::Basis,
    N::Type{<:NormKind},
    m::Integer,
    Q::DiscretizedOperator,
    f::AbstractArray;
    normv0::Real = -1.0, #used as "missing" value
    normQ::Real = -1.0,
    normE::Real = -1.0,
    normEF::Real = -1.0,
    normIEF::Real = -1.0,
    normN::Real = -1.0,
)

    @assert eltype(f) <: Interval
    T = typeof(sup(zero(eltype(Q.L)))) # gets "Float64" from Q.L
    n = size(Q.L, 1)
    M = mid.(Q.L)
    R = radius.(Q.L)
    δ = opnormbound(B, N, R)
    γz = gamma(T, max_nonzeros_per_row(Q.L))
    γn = gamma(T, n + 3) # not n+2 like in the paper, because we wish to allow for f to be the result of rounding
    ϵ = zero(T)

    nrmM = opnormbound(B, N, M)

    # precompute norms
    if !is_integral_preserving(Q)
        if normE == -1.0
            normE = opnormbound(B, N, Q.e)
        end
        if normEF == -1.0
            normEF = opnormbound(B, N, Q.e * f)
        end
        if normIEF == -1.0
            normIEF = opnormbound(B, N, [Matrix(UniformScaling{Float64}(1), n, n) Q.e * f])
        end
        if normN == -1.0
            normN = opnormbound(B, N, Matrix(UniformScaling{Float64}(1), n, n) - Q.e * f)
        end
    end

    if normQ == -1.0
        if is_integral_preserving(Q)
            normQ = nrmM ⊕₊ δ
        else
            defect = opnormbound(B, N, Q.w)
            normQ = nrmM ⊕₊ δ ⊕₊ normE ⊗₊ defect
        end
    end

    # initialize normcachers
    normcachers = [NormCacher{N}(B, n) for j = 1:m]

    midf = map(mid, f)

    # main loop

    v = zeros(T, n)
    @showprogress enabled = SHOW_PROGRESS_BARS[] desc = "Computing norms of powers..." for v in AverageZero(B)
        if normv0 == -1.0
            nrmv = opnormbound(B, N, v)
        else
            nrmv = normv0
        end
        ϵ = 0.0
        nrmw = nrmv # we assume that initial vectors are already integral-preserving
        for k = 1:m
            w = M * v
            if is_integral_preserving(Q)
                v = w
                ϵ = (γz ⊗₊ nrmM ⊕₊ δ) ⊗₊ nrmv ⊕₊ normQ ⊗₊ ϵ
            else
                v = w - Q.e * (midf * w)  # TODO: we are currently assuming that f is not too large, to estimate the error (the result of only one floating point operation)
                new_nrmw = opnormbound(B, N, w)
                ϵ =
                    γn ⊗₊ normIEF ⊗₊ (new_nrmw ⊕₊ normEF ⊗₊ nrmw) ⊕₊
                    normN ⊗₊ (γz ⊗₊ nrmM ⊕₊ δ) ⊗₊ nrmv ⊕₊ normQ ⊗₊ ϵ
                nrmw = new_nrmw
            end
            nrmv = opnormbound(B, N, v)
            add_column!(normcachers[k], v, ϵ) #TODO: Could pass and reuse nrmv in the case of norm-1
        end
    end
    return map(get_norm, normcachers)
end

"""
Restrict a matrix to the average-zero subspace.
Default implementation: requires specialization per basis type.
"""
# restrict_to_average_zero(B, BM, f) is defined by each basis that supports it; a basis that
# does not is a MethodError (this used to be an @error stub returning nothing).
function restrict_to_average_zero end

"""
Estimates ||Q||, ||Q^2||, ... ||Q^m|| on U^0 using L2 norm via BallArithmetic.

Computes matrix powers as BallMatrices, which automatically track rounding errors.
Uses upper_bound_L2_opnorm for rigorous spectral norm bounds.
"""
function norms_of_powers(
    B::Basis,
    ::Type{L2},
    m::Integer,
    Q::DiscretizedOperator,
    f::AbstractArray;
    kwargs...,
)
    # Convert Q.L to BallMatrix (IntervalArithmeticExt handles Complex{Interval} → BallMatrix)
    BM = BallMatrix(Q.L)

    # Restrict to U^0 (average-zero subspace)
    BM_U0 = restrict_to_average_zero(B, BM, f)

    norms = Vector{Float64}(undef, m)
    BM_power = BM_U0
    for k = 1:m
        norms[k] = _l2_opnorm_ball(BM_power)
        if k < m
            BM_power = BM_power * BM_U0
        end
    end
    return norms
end

"""
    norms_of_powers(BM_U0::BallMatrix, ::Type{L2}, m)

Direct `L^2`-operator-norm-of-iterates loop on a `BallMatrix` that
the caller has already restricted to `U^0` (the average-zero
subspace).  Returns `norms[k] ≥ ‖BM_U0^k‖_{L²→L²}` for
`k = 1, …, m`, computed rigorously via interval matrix
multiplication and [`_l2_opnorm_ball`](@ref), which takes the best
of the verified SVD enclosure, the Collatz/Perron–Frobenius bound,
and the Hölder bound `√(‖A‖_1‖A‖_∞)` — the last two are what
`upper_bound_L2_opnorm` already minimises over, using the
radius-inflated `|c| + r`.

!!! note "Two earlier problems here"
    This loop used to take `min(upper_bound_L2_opnorm(A), holder)`
    with `holder = √(‖A.c‖_1‖A.c‖_∞)` computed from the **midpoints
    alone**.  That discards the radii, so the `min` could fall below
    the true norm — not a valid upper bound.  It was also redundant:
    `upper_bound_L2_opnorm` already includes a rigorous Hölder bound.
    Separately, both bounds are loose on these matrices (a factor
    8–9 at `n = 512`, e.g. `‖Q|_{U⁰}‖ ≈ 9.3` reported against a true
    value below 1), which the verified SVD removes.

This is the basis-free entry point used by callers (e.g.
`SelfConsistentExperiments.certify_contraction_iterate`) that
assemble `DT_N(u_N)|_{U_0}` outside the `DiscretizedOperator`
abstraction — for example the self-consistent linearisation with a
rank-one feedback correction, which is not a transfer operator
itself.  No `Basis` / `restrict_to_average_zero` step is performed:
the caller is responsible for ensuring `BM_U0` already represents
the operator on the average-zero subspace.

The coarse-fine refinement (`refine_norms_of_powers`) is not
applied here, since uniform DFLY constants on the discretisation
family are not assumed in the Fourier case.
"""
function norms_of_powers(BM_U0::BallMatrix, ::Type{L2}, m::Integer)
    norms = Vector{Float64}(undef, m)
    BM_power = BM_U0
    for k = 1:m
        norms[k] = _l2_opnorm_ball(BM_power)
        if k < m
            BM_power = BM_power * BM_U0
        end
    end
    return norms
end

"""
    norms_of_powers_resolvent(m, ρ, M_inf)

Compute power norm bounds via certified resolvent on a contour.
Returns `norms[k] ≥ ||Q^k|_{complement of eigenvalue 1}||₂`.

Uses the Cauchy integral bound:
  `||Q^k(I-P₁)|| ≤ ρ^{k+1} · M_∞`

where `ρ` is the radius of the certified contour (must satisfy max|λⱼ| < ρ < 1 for j≥2)
and `M_∞ = sup_{z∈Γ} ||(zI-Q)⁻¹||` is the certified resolvent bound from
`certify_spectral_gap_discretized`.
"""
function norms_of_powers_resolvent(m::Integer, ρ::Real, M_inf::Real)
    norms = Vector{Float64}(undef, m)
    ρf = Float64(ρ, RoundUp)
    M_f = Float64(M_inf, RoundUp)
    ρk = ρf  # will become ρ^{k+1} after first multiply
    for k = 1:m
        ρk = ρk ⊗₊ ρf  # ρ^{k+1} with upward rounding
        norms[k] = ρk ⊗₊ M_f
    end
    return norms
end

"""
Array of "trivial" bounds for the powers of a DiscretizedOperator (on the whole space)
coming from from ||Q^k|| ≤ ||Q||^k
"""
function norms_of_powers_trivial(normQ::Real, m::Integer)
    norms = fill(NaN, m)
    norms[1] = normQ
    for i = 2:m
        norms[i] = norms[i-1] ⊗₊ norms[1]
    end
    return norms
end

@doc raw"""
Arrays of bounds to ``||Q^k||_{w → s} = \sup_{||f||_w=1} ||Q^k f||_s``
and to ``||Q^k||_{w}``
coming theoretically from iterated DFLY inequalities (the "small matrix method").

Returns two arrays (strongs, norms) of length m:
strongs[k] bounds ``||Q^k f||_s``, norms[k] bounds ``||Q^k f||``)
"""
function norms_of_powers_dfly(
    Bas::Basis,
    D::Dynamic,
    m;
    dfly_coefficients = basis_dfly(Bas, D),
)
    check_dfly_coefficients(Bas, D, dfly_coefficients)
    A, B = dfly_coefficients
    Eh = aux_normalized_projection_error(Bas)
    M₁n = strong_weak_bound(Bas)
    M₂ = aux_weak_bound(Bas)
    S₁, S₂ = weak_by_strong_and_aux_bound(Bas)

    norms = fill(NaN, m)
    strongs = fill(NaN, m)

    v = Array{Float64}([M₁n; M₂])
    # We evaluate [S₁ S₂] * ([1 0; Eh 1]*[A B; 0 1])^k * [M₁n; M₂] (with correct rounding)
    for k = 1:m
        # invariant: v[1] bounds ||Q^kf||_s for ||f||_w=1
        # v[2] bounds |||Q^kf||| for ||f||_w=1
        v[1] = A ⊗₊ v[1] ⊕₊ B ⊗₊ v[2]
        v[2] = Eh ⊗₊ v[1] ⊕₊ v[2]
        strongs[k] = v[1]
        norms[k] = S₁ ⊗₊ v[1] ⊕₊ S₂ ⊗₊ v[2]
    end
    return strongs, norms
end


@doc raw"""
    norms_of_powers_from_coarser_grid_recursive(fine_basis::Ulam, coarse_basis::Ulam, D,
                                                coarse_norms, normQ; dfly_coefficients)

Bounds ``F_m ≥ \|Q_{h_F}^m|_{U^0}\|_{L^1}``, ``m = 1, …, `length(coarse_norms)```, for the
Ulam discretisation on `fine_basis`, from bounds ``C_m ≥ \|Q_h^m|_{U^0}\|`` on the coarser one,
by Theorem 4.5 of Galatolo, Monge, Nisoli, Poloni, Chaos Solitons Fractals 170 (2023) 113329,

```math
\|(Q_h^m - Q_{h_F}^m) f\| \le 2K_h \sum_{k=0}^{m-1} C_{m-1-k}
  \bigl(\|Q_{h_F}\|\,\|Q_{h_F}^k f\|_s + \|Q_{h_F}^{k+1} f\|_s\bigr), \qquad f ∈ U^0_{h_F},
```

as in [`norms_of_powers_from_coarser_grid`](@ref), except that the strong norms are bounded
on ``U^0`` with the weak norms already obtained, which bound the aux norm of the inequality
since ``\|f\|_{L^1} \le \|f\|`` ([`aux_weak_bound`](@ref) is 1 for Ulam): by the Lasota–Yorke
inequality of the Ulam discretisation (Remark 4.4 there, ``E_h = 0``), for ``1 ≤ j ≤ k``,

```math
\|Q_{h_F}^k f\|_s \le A^j \|Q_{h_F}^{k-j} f\|_s + B \sum_{i<j} A^i \, \|Q_{h_F}^{k-j} f\|,
```

so ``S_k := \min\bigl(\text{strongs}_k, \min_{1≤j≤k} (A^j S_{k-j} + B_j F_{k-j})\bigr)`` bounds
``\|Q_{h_F}^k f\|_s`` for ``\|f\| = 1``, ``f ∈ U^0``, with ``S_0`` the strong-weak bound of
`fine_basis` and ``F_0 = 1``; `strongs` are those of [`norms_of_powers_dfly`](@ref). Then
``F_m = \min\bigl(C_m + 2K_h \sum_{k<m} C_{m-1-k}(\|Q_{h_F}\| S_k + S_{k+1}),\ F_{m-1}\|Q_{h_F}\|\bigr)``;
``S_m`` needs ``F_0, …, F_{m-1}`` and ``F_m`` needs ``S_0, …, S_m``, so the two close.
With every ``S_k`` replaced by `strongs`, it is `norms_of_powers_from_coarser_grid`.
"""
function norms_of_powers_from_coarser_grid_recursive(
    fine_basis::Ulam,
    coarse_basis::Ulam,
    D::Dynamic,
    coarse_norms::Vector,
    normQ::Real;
    dfly_coefficients = basis_dfly(fine_basis, D),
)
    check_dfly_coefficients(fine_basis, D, dfly_coefficients)
    is_refinement(fine_basis, coarse_basis) ||
        throw(ArgumentError("the fine basis is not a refinement of the coarse basis"))
    mmax = length(coarse_norms)
    A, B = dfly_coefficients
    strongs, _ = norms_of_powers_dfly(fine_basis, D, mmax; dfly_coefficients = dfly_coefficients)
    Kh = weak_projection_error(coarse_basis)
    C(k) = k == 0 ? 1.0 : coarse_norms[k]

    S = fill(NaN, mmax + 1)                      # S[k+1] bounds ‖Q^k f‖_s on U⁰, ‖f‖ = 1
    F = fill(NaN, mmax + 1)                      # F[k+1] bounds ‖Q^k|_{U⁰}‖
    S[1] = Float64(strong_weak_bound(fine_basis), RoundUp)
    F[1] = 1.0
    Bj = zeros(mmax)                             # Bj[j] = B Σ_{i<j} A^i
    Apow = zeros(mmax)                           # Apow[j] = A^j
    acc, a = 0.0, 1.0
    for j = 1:mmax
        acc = acc ⊕₊ a
        Bj[j] = B ⊗₊ acc
        a = a ⊗₊ A
        Apow[j] = a
    end
    strongV(k) = begin
        s = strongs[k]
        for j = 1:k
            s = min(s, Apow[j] ⊗₊ S[k-j+1] ⊕₊ Bj[j] ⊗₊ F[k-j+1])
        end
        s
    end
    for m = 1:mmax
        S[m+1] = strongV(m)
        temp = 0.0
        for k = 0:m-1
            temp = temp ⊕₊ C(m - 1 - k) ⊗₊ (normQ ⊗₊ S[k+1] ⊕₊ S[k+2])
        end
        F[m+1] = min(coarse_norms[m] ⊕₊ 2.0 ⊗₊ Kh ⊗₊ temp, F[m] ⊗₊ normQ)
    end
    return F[2:end]
end

@doc raw"""
Compute better and/or more estimates of power norms using
the fact that ``||Q^{k+h}|| ≤ ||Q^k|| \cdot ||Q^h||``.
This uses multiplicativity, so it will not work for mixed norms,
e.g., ``||Q^k||_{s → w}``, or ``||M^k|_{U^0}||``
(unless M preserves ``U^0``, which is the case for ``Q|_{U^0}``).
"""
function refine_norms_of_powers(norms::Vector, m)
    better_norms = fill(NaN, m)
    better_norms[1] = norms[1]
    for k = 2:m
        better_norms[k] = minimum(better_norms[i] ⊗₊ better_norms[k-i] for i = 1:k-1)
        if k <= length(norms)
            better_norms[k] = min(better_norms[k], norms[k])
        end
    end
    return better_norms
end
refine_norms_of_powers(norms::Vector) = refine_norms_of_powers(norms, length(norms))

"""
Estimate norms of powers from those on a coarser grid (see paper for details)
"""
function norms_of_powers_from_coarser_grid(
    fine_basis::Basis,
    coarse_basis::Basis,
    D::Dynamic,
    coarse_norms::Vector,
    normQ::Real;
    dfly_coefficients = basis_dfly(fine_basis, D),
)
    check_dfly_coefficients(fine_basis, D, dfly_coefficients)
    is_refinement(fine_basis, coarse_basis) ||
        throw(ArgumentError("the fine basis is not a refinement of the coarse basis"))
    mmax = length(coarse_norms)
    fine_norms = fill(NaN, mmax)
    (strongs, norms) =
        norms_of_powers_dfly(fine_basis, D, mmax; dfly_coefficients = dfly_coefficients)

    # adds a 0th element to strongs
    strongs0(k::Integer) = k == 0 ? strong_weak_bound(fine_basis) : strongs[k]
    coarse_norms0(k::Integer) = k == 0 ? 1.0 : coarse_norms[k]

    Kh = weak_projection_error(coarse_basis)
    for m = 1:mmax
        temp = 0.0
        for k = 0:m-1
            temp =
                temp ⊕₊
                coarse_norms0(m - 1 - k) ⊗₊ (normQ ⊗₊ strongs0(k) ⊕₊ strongs0(k + 1))
        end
        fine_norms[m] = coarse_norms[m] ⊕₊ 2.0 ⊗₊ Kh ⊗₊ temp
    end
    return fine_norms
end

"""
Estimate ||I + Q + Q^2 + … || (infinite sum) using a list of computed norm bounds norms[k] ≥ ||Q^k||.

The geometric tail is summed from the last entry, so a bound is only obtained when
`norms[end] < 1` and every entry is finite.  When either fails the data do not bound
the sum and `Inf` is returned, which is a true upper bound and makes any enclosure
built from it fail visibly downstream; a finite value is never returned on data that
does not support one.
"""
function infinite_sum_norms(norms::Vector)
    m = length(norms)
    bad = findfirst(x -> !isfinite(x), norms)
    if bad !== nothing
        @error "infinite_sum_norms: norms[$bad] = $(norms[bad]) is not finite; " *
               "these bounds do not bound the sum, returning Inf"
        return Inf
    end
    if norms[m] >= 1
        @error "The last norm is >= 1: the bounds are not sufficient to show that the sum converges"
        return Inf
    end
    S = 1.0
    for k = 1:m-1
        S = S ⊕₊ norms[k]
    end
    S = S ⊘₊ (1.0 ⊖₋ norms[m])
    return S
end
