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

# The trapezoidal sums f̃_{j,N}(-κ) of row j (row index `row`), each column `c` of frequency κ, in
# BigFloat interval arithmetic: samples f_j(m/N) = exp(-2πij τ_m) with τ_m ⊇ T(m/N), transformed by
# `interval_fft` (ball_fft of BallArithmetic at the current BigFloat precision); f̃_N(ℓ) is entry
# mod(ℓ, N) + 1 of the transform.
function _bernoulli_trapezoid_row(τ::Vector{Interval{BigFloat}}, j::Integer, cols, N::Integer)
    twoπj = 2 * interval(BigFloat, π) * j
    v = [complex(cos(twoπj * t), -sin(twoπj * t)) for t in τ]
    F = RigorousInvariantMeasures.interval_fft(v)
    return [F[mod(-κ, N)+1] for κ in cols]
end

function RigorousInvariantMeasures.assemble_bernoulli(
    B::RigorousInvariantMeasures.FourierAdjoint,
    T;
    R::Integer,
    cells::Integer = 1024,
    bits::Integer = 256,
    sample_bits::Union{Nothing,Integer} = nothing,
)
    R >= 1 || throw(ArgumentError("need R ≥ 1, got R = $R"))
    K = Int(B.k)
    N = length(B.p)
    n = 2K + 1
    N >= n || throw(ArgumentError("need N ≥ 2K + 1, got N = $N, K = $K"))
    sample_bits === nothing ||
        sample_bits >= 64 ||
        throw(ArgumentError("need sample_bits ≥ 64, got $sample_bits"))
    freq(i) = i <= K + 1 ? i - 1 : i - 1 - n
    λ = _derivative_norm_poly(T, R, cells)
    twoπ = 2 * interval(Float64, π)
    ρ = interval(Float64, K) / N
    tail = 2 / (twoπ * N)^(R + 1) * (1 / (1 - ρ)^(R + 1) + 1 / (R * (1 - ρ)^R))
    ε = zeros(Float64, n)
    for row = 1:n
        j = freq(row)
        aj = interval(Float64, abs(j))
        e = sup(tail * sum(λ[m] * aj^m for m = 1:(R+1)))
        isfinite(e) || throw(DomainError(j, "non-finite aliasing bound in row $row"))
        ε[row] = e
    end
    sample_bits === nothing && return (P = _bernoulli_float64(B, T, R, bits, ε, freq, n, N), ε = ε)
    return (P = _bernoulli_bigfloat(B, T, R, bits, sample_bits, ε, freq, n, N), ε = ε)
end

# E[k, c] = E_k(ℓ) at the frequency ℓ = -κ of column c (P_{jκ} = f̂_j(-κ)), as intervals of F.
function _bernoulli_alias_table(R, bits, freq, n, N, ::Type{F}) where {F}
    old = workingprecision(ArbComplex)
    setworkingprecision(ArbComplex, bits = bits)
    try
        return [_arb_to_interval(_bernoulli_alias(k, -freq(c), N), F) for k = 1:(R+1), c = 1:n]
    finally
        setworkingprecision(ArbComplex, bits = old)
    end
end

# c_r = d_r/(r+1)! = (f_1[r] - f_0[r])/(r+1), r = 0..R, from the jets of f_j = e^{-2πijT} at 0 and 1.
function _bernoulli_jumps(τ0, τ1, j, R, twoπ)
    s0, c0 = sincos(-twoπ * j * τ0)
    s1, c1 = sincos(-twoπ * j * τ1)
    return [
        complex(_coef(c1, r) - _coef(c0, r), _coef(s1, r) - _coef(s0, r)) / (r + 1) for r = 0:R
    ]
end

function _bernoulli_float64(B, T, R, bits, ε, freq, n, N)
    P = RigorousInvariantMeasures.assemble(B, T)
    P isa AbstractMatrix{Complex{Interval{Float64}}} ||
        throw(ArgumentError("assemble_bernoulli is implemented for Float64 bases"))
    P = Matrix(P)
    E = _bernoulli_alias_table(R, bits, freq, n, N, Float64)
    twoπ = 2 * interval(Float64, π)
    τ0 = T(Taylor1([interval(Float64, 0), interval(Float64, 1)], R))
    τ1 = T(Taylor1([interval(Float64, 1), interval(Float64, 1)], R))
    Threads.@threads for row = 1:n
        cr = _bernoulli_jumps(τ0, τ1, freq(row), R, twoπ)
        ei = interval(Float64, -ε[row], ε[row])
        for c = 1:n
            corr = sum(cr[r+1] * E[r+1, c] for r = 0:R)
            P[row, c] = P[row, c] - corr + complex(ei, ei)
        end
    end
    return P
end

# Every step in BigFloat interval arithmetic at `sample_bits` bits (samples, transform, jets and
# correction), each entry then rounded outward to an Interval{Float64}.
function _bernoulli_bigfloat(B, T, R, bits, sample_bits, ε, freq, n, N)
    ispow2(N) || throw(ArgumentError("need N a power of two, got N = $N"))
    P = Matrix{Complex{Interval{Float64}}}(undef, n, n)
    cols = [freq(c) for c = 1:n]
    setprecision(BigFloat, sample_bits) do
        E = _bernoulli_alias_table(R, bits, freq, n, N, BigFloat)
        twoπ = 2 * interval(BigFloat, π)
        τ = [T(interval(BigFloat, m) / N) for m = 0:(N-1)]
        all(isbounded, τ) || throw(DomainError(T, "unbounded enclosure of T at a sample"))
        τ0 = T(Taylor1([interval(BigFloat, 0), interval(BigFloat, 1)], R))
        τ1 = T(Taylor1([interval(BigFloat, 1), interval(BigFloat, 1)], R))
        # At K = 4096, N = 2^18 the threads deadlocked: one in mpfr_cos waiting for the write
        # lock of MPFR's π cache (mpfr_cache), shared by the threads, which MPFR takes to refill
        # the cache when a call needs more bits; the others waiting for a garbage collection.
        # Filling the cache here, at many more bits than sin and cos of the phases ask for,
        # leaves the threads only the read lock.
        setprecision(() -> BigFloat(π), BigFloat, 8 * sample_bits + 1024)
        Threads.@threads for row = 1:n
            precision(BigFloat) == sample_bits ||
                error("BigFloat precision $(precision(BigFloat)) in a thread, expected $sample_bits")
            j = freq(row)
            f̃ = _bernoulli_trapezoid_row(τ, j, cols, N)
            cr = _bernoulli_jumps(τ0, τ1, j, R, twoπ)
            ei = interval(BigFloat, -ε[row], ε[row])
            for c = 1:n
                corr = sum(cr[r+1] * E[r+1, c] for r = 0:R)
                z = f̃[c] - corr + complex(ei, ei)
                P[row, c] = complex(_to_float64(real(z)), _to_float64(imag(z)))
            end
        end
    end
    return P
end

# The smallest Interval{Float64} containing x: its ends rounded outward.
_to_float64(x::Interval{BigFloat}) =
    interval(Float64(inf(x), RoundDown), Float64(sup(x), RoundUp))
