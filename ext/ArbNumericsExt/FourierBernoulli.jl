# assemble_bernoulli, documented with its lemma in src/FourierGalerkin.jl.

# E_k(ℓ) of the lemma, in Arb at the working precision of ArbComplex.
function _bernoulli_alias(k::Integer, ℓ::Integer, N::Integer)
    i = ArbComplex(0, 1)
    twoπ = 2 * ArbComplex(ArbReal(π))
    if k == 1
        ℓ == 0 && return -ArbComplex(1) / (2N)
        ω = exp(-twoπ * i * ℓ / N)
        return 1 / (N * (ω - 1)) + 1 / (twoπ * i * ℓ)
    end
    x = ArbComplex(ℓ) / N
    # ζ(k, a) = (-1)^k ψ^{(k-1)}(a) / (k-1)!
    ζ(a) = (-1)^k * ArbNumerics.polygamma(ArbComplex(k - 1), a) / factorial(big(k - 1))
    H = ζ(1 + x) + (-1)^k * ζ(1 - x)
    return -factorial(big(k)) / (twoπ * i * N)^k * H
end

# Coefficient n of the Taylor1 `t`, zero past its order.
_coef(t::Taylor1, n) = n <= get_order(t) ? t[n] : zero(t[0])

# λ with ‖f_j^{(R+1)}‖_{L¹} ≤ Σ_m λ[m] |j|^m: on each cell C, with α_k = 2π sup_C |τ_k|,
# sup_C |f_j^{(R+1)}| ≤ (R+1)! [t^{R+1}] exp(|j| A(t)), A(t) = Σ_k α_k t^k, whose coefficient of
# |j|^m is (R+1)!/m! [t^{R+1}] A(t)^m.
function _derivative_norm_poly(T, R::Integer, cells::Integer)
    twoπ = 2 * interval(Float64, π)
    λ = [interval(Float64, 0) for _ = 1:(R+1)]
    fR = interval(Float64, factorial(big(R + 1)))
    w = interval(Float64, 1) / cells                 # the width of each cell
    for c = 1:cells
        C = hull(interval(Float64, c - 1) / cells, interval(Float64, c) / cells)
        τ = T(Taylor1([C, one(C)], R + 1))
        all(k -> isbounded(_coef(τ, k)), 1:(R+1)) ||
            throw(DomainError(c, "unbounded jet of T on cell $c"))
        A = Taylor1(
            [
                k == 0 ? interval(Float64, 0) : twoπ * interval(Float64, mag(_coef(τ, k))) for k = 0:(R+1)
            ],
            R + 1,
        )
        Am = one(A)
        for m = 1:(R+1)
            Am = Am * A
            λ[m] += w * fR / interval(Float64, factorial(big(m))) * Am[R+1]
        end
    end
    return λ
end

function RigorousInvariantMeasures.assemble_bernoulli(
    B::RigorousInvariantMeasures.FourierAdjoint,
    T;
    R::Integer,
    cells::Integer = 1024,
    bits::Integer = 256,
)
    R >= 1 || throw(ArgumentError("need R ≥ 1, got R = $R"))
    K = Int(B.k)
    N = length(B.p)
    n = 2K + 1
    N >= n || throw(ArgumentError("need N ≥ 2K + 1, got N = $N, K = $K"))
    P = RigorousInvariantMeasures.assemble(B, T)
    P isa AbstractMatrix{Complex{Interval{Float64}}} ||
        throw(ArgumentError("assemble_bernoulli is implemented for Float64 bases"))
    P = Matrix(P)
    freq(i) = i <= K + 1 ? i - 1 : i - 1 - n

    # E[k, c] = E_k(ℓ) at the frequency ℓ = -κ of column c (P_{jκ} = f̂_j(-κ))
    old = workingprecision(ArbComplex)
    setworkingprecision(ArbComplex, bits = bits)
    E = try
        [_arb_to_interval(_bernoulli_alias(k, -freq(c), N), Float64) for k = 1:(R+1), c = 1:n]
    finally
        setworkingprecision(ArbComplex, bits = old)
    end

    λ = _derivative_norm_poly(T, R, cells)
    twoπ = 2 * interval(Float64, π)
    ρ = interval(Float64, K) / N
    tail = 2 / (twoπ * N)^(R + 1) * (1 / (1 - ρ)^(R + 1) + 1 / (R * (1 - ρ)^R))

    τ0 = T(Taylor1([interval(Float64, 0), interval(Float64, 1)], R))
    τ1 = T(Taylor1([interval(Float64, 1), interval(Float64, 1)], R))
    ε = zeros(Float64, n)
    Threads.@threads for row = 1:n
        j = freq(row)
        # jets of f_j = e^{-2πijT} at 0 and 1; c_r = d_r/(r+1)! = (f_1[r] - f_0[r])/(r+1)
        s0, c0 = sincos(-twoπ * j * τ0)
        s1, c1 = sincos(-twoπ * j * τ1)
        cr = [
            complex(_coef(c1, r) - _coef(c0, r), _coef(s1, r) - _coef(s0, r)) / (r + 1)
            for r = 0:R
        ]
        aj = interval(Float64, abs(j))
        Λ = sum(λ[m] * aj^m for m = 1:(R+1))
        e = sup(tail * Λ)
        isfinite(e) || throw(DomainError(j, "non-finite aliasing bound in row $row"))
        ε[row] = e
        ei = interval(Float64, -e, e)
        for c = 1:n
            corr = sum(cr[r+1] * E[r+1, c] for r = 0:R)
            P[row, c] = P[row, c] - corr + complex(ei, ei)
        end
    end
    return (P = P, ε = ε)
end
