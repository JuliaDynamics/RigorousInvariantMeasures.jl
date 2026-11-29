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
