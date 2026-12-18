using RigorousInvariantMeasures, IntervalArithmetic, Test
import ArbNumerics   # loads the extension; `using` would make `interval` ambiguous
using IntervalArithmetic: interval, mid, diam, isequal_interval

@testset "doubling_bessel_matrix" begin
    setprecision(BigFloat, 256) do
        K = 6
        Q = doubling_bessel_matrix(K)
        idx(j) = j + K + 1
        @test size(Q) == (2K + 1, 2K + 1)
        # the row j = 0 is the identity row, and Q_{-j,-k} = Q_{jk}
        @test all(isequal_interval(real(Q[idx(0), idx(k)]), interval(BigFloat, k == 0 ? 1 : 0)) for k = -K:K)
        @test all(isequal_interval(real(Q[idx(-j), idx(-k)]), real(Q[idx(j), idx(k)])) for j = -K:K, k = -K:K)
        # entries against the trapezoidal rule on 2^12 points, exponentially accurate for this
        # periodic analytic integrand: Q_{jk} = ∫_0^1 e^{2πiky} e^{-2πij(2y + sin(2πy)/10)} dy
        M = 4096
        quad(j, k) = sum(cis(2π * k * y - 2π * j * (2y + sin(2π * y) / 10)) for y in (0:M-1) ./ M) / M
        for (j, k) in ((1, 2), (1, 3), (2, 3), (2, 5), (-1, -1), (3, 6))
            q = quad(j, k)
            @test abs(imag(q)) < 1e-12
            @test abs(real(q) - Float64(mid(real(Q[idx(j), idx(k)])))) < 1e-12
            @test diam(real(Q[idx(j), idx(k)])) < 1e-60
        end
    end
end

using FFTW   # assemble(::FourierAdjoint, …), used by assemble_bernoulli
using IntervalArithmetic: issubset_interval, radius

@testset "assemble_bernoulli" begin
    idx(j, K) = j >= 0 ? j + 1 : 2K + 2 + j          # the layout [0:K; -K:-1]

    # T(y) = 3y/2 is not periodic, so every jump d_r is nonzero, E_1 included;
    # P_{jk} = ∫_0^1 e^{-2πi(3j/2 - k)y} dy = (1 - e^{-2πia})/(2πia), a = 3j/2 - k.
    K, N = 8, 64
    c = interval(3) / 2
    r = assemble_bernoulli(FourierAdjoint(K, N), y -> c * y; R = 6, cells = 64)
    P0 = assemble(FourierAdjoint(K, N), y -> c * y)
    exact(j, k) = (a = 3j // 2 - k; a == 0 ? 1.0 + 0im : (1 - cis(-2π * a)) / (2π * im * a))
    pad = interval(-1e-14, 1e-14)
    for j = (-K):K, k = (-K):K
        z, q = r.P[idx(j, K), idx(k, K)], exact(j, k)
        @test in_interval(real(q), real(z) + pad) && in_interval(imag(q), imag(z) + pad)
    end
    @test maximum(r.ε) < 1e-4
    # the uncorrected trapezoidal sums are off by 1.6e-2
    @test maximum(
        abs(mid(real(P0[idx(j, K), idx(k, K)])) - real(exact(j, k))) for
        j = (-K):K, k = (-K):K
    ) > 1e-2

    # T(y) = 2y + sin(2πy)/10 is periodic: against doubling_bessel_matrix, exact in Arb.
    K, N = 16, 256
    r = assemble_bernoulli(
        FourierAdjoint(K, N),
        y -> 2y + sin(2 * interval(π) * y) / 10;
        R = 8,
        cells = 256,
    )
    Q = setprecision(BigFloat, 256) do
        doubling_bessel_matrix(K)
    end
    for j = (-K):K, k = (-K):K
        z, q = r.P[idx(j, K), idx(k, K)], Q[j+K+1, k+K+1]
        @test issubset_interval(interval(Float64, real(q)), real(z))
        @test issubset_interval(interval(Float64, imag(q)), imag(z))
    end
    @test maximum(r.ε) < 2e-7

    # The plateau map at α = 2, T(y) = 2(1 + β)y(1 - y): two grids and orders give enclosures
    # that meet, and the radii are far below the N^{-2} aliasing bound (4.7e-6 at N = 1024K).
    K = 32
    β = interval(183) / 200
    Tp(y) = 2 * (1 + β) * y * (1 - y)
    r1 = assemble_bernoulli(FourierAdjoint(K, 64K), Tp; R = 12)
    r2 = assemble_bernoulli(FourierAdjoint(K, 16K), Tp; R = 20)
    @test all(
        !isdisjoint_interval(real(a), real(b)) && !isdisjoint_interval(imag(a), imag(b)) for
        (a, b) in zip(r1.P, r2.P)
    )
    @test maximum(radius(real(z)) for z in r1.P) < 1e-12

    # sample_bits: every step in BigFloat, rounded outward to Float64 at the end. With β a
    # Float64 point the samples are exact up to the BigFloat precision, and the radii fall to
    # the Float64 rounding of the entries, far below the ~1e-12 of the Float64 samples.
    Tf(y) = 2 * (1 + 0.915) * y * (1 - y)
    rf = assemble_bernoulli(FourierAdjoint(K, 64K), Tf; R = 12)
    rb = assemble_bernoulli(FourierAdjoint(K, 64K), Tf; R = 12, sample_bits = 128)
    @test rb.ε == rf.ε
    @test all(
        !isdisjoint_interval(real(a), real(b)) && !isdisjoint_interval(imag(a), imag(b)) for
        (a, b) in zip(rf.P, rb.P)
    )
    @test maximum(radius(real(z)) for z in rb.P) < 1e-15
    @test maximum(radius(real(z)) for z in rb.P) < maximum(radius(real(z)) for z in rf.P) / 100

    # ... and still contains the exact matrices of the two maps above.
    K, N = 8, 64
    r = assemble_bernoulli(FourierAdjoint(K, N), y -> c * y; R = 6, cells = 64, sample_bits = 128)
    for j = (-K):K, k = (-K):K
        z, q = r.P[idx(j, K), idx(k, K)], exact(j, k)
        @test in_interval(real(q), real(z) + pad) && in_interval(imag(q), imag(z) + pad)
    end
    K, N = 16, 256
    r = assemble_bernoulli(
        FourierAdjoint(K, N),
        y -> 2y + sin(2 * interval(π) * y) / 10;
        R = 8,
        cells = 256,
        sample_bits = 128,
    )
    Q = setprecision(BigFloat, 256) do
        doubling_bessel_matrix(K)
    end
    for j = (-K):K, k = (-K):K
        z, q = r.P[idx(j, K), idx(k, K)], Q[j+K+1, k+K+1]
        @test issubset_interval(interval(Float64, real(q)), real(z))
        @test issubset_interval(interval(Float64, imag(q)), imag(z))
    end
    K = 32

    @test_throws ArgumentError assemble_bernoulli(FourierAdjoint(K, 64K), Tp; R = 4, sample_bits = 53)
    @test_throws ArgumentError assemble_bernoulli(FourierAdjoint(K, 96K), Tp; R = 4, sample_bits = 128)
    @test_throws ArgumentError assemble_bernoulli(FourierAdjoint(K, 64K), Tp; R = 0)
    @test_throws ArgumentError assemble_bernoulli(FourierAdjoint(K, 32), Tp; R = 4)
end
