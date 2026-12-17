using Symbolics, RigorousInvariantMeasures, IntervalArithmetic, Test

const SFW = Base.get_extension(RigorousInvariantMeasures, :SymbolicsExt)
const CIB = Complex{Interval{BigFloat}}

# Galerkin matrix of the linear doubling map, indexed -N:N: Q_{jk} = ∫ e^{2πiky} e^{-4πijy} dy = δ_{k,2j}
function doubling_galerkin(N)
    Q = [complex(interval(BigFloat, 0), interval(BigFloat, 0)) for _ = 1:(2N+1), _ = 1:(2N+1)]
    for j = -N:N
        abs(2j) <= N && (Q[j+N+1, 2j+N+1] = complex(interval(BigFloat, 1), interval(BigFloat, 0)))
    end
    return Q
end

@testset "Fourier scheme, strong W^{k,1}, weak W^{k-1,2}" begin
    @testset "hk_projection_bound" begin
        # k = 1, w = [1]: K_N^2 = (2π)^{-2} 2/N
        K = hk_projection_bound(64, 1, [1.0])
        @test in_interval(sqrt(big(2) / 64) / (2 * big(π)), K)
        @test sup(hk_projection_bound(128, 2, [10.0, 1.0])) < inf(hk_projection_bound(64, 2, [10.0, 1.0]))
    end
    @testset "hk_conjugate" begin
        N, k, w = 4, 2, [3.0, 1.0]
        Q = [complex(interval(BigFloat, a == b ? 0.5 : 0.25), interval(BigFloat, 0)) for a = 1:(2N+1), b = 1:(2N+1)]
        Qc = hk_conjugate(Q, k, w)
        ω(j) = 3 + (2 * big(π) * j)^2
        @test all(in_interval(big(0.5), real(Qc[a, a])) for a = 1:(2N+1))
        @test in_interval(0.25 * sqrt(ω(2) / ω(-1)), real(Qc[2+N+1, -1+N+1]))
    end
    @testset "_fourier_resolvent" begin
        N = 5
        Q = [complex(interval(BigFloat, a == b ? 0.5 : 0), interval(BigFloat, 0)) for a = 1:(2N+1), b = 1:(2N+1)]
        RN, Rbar, minv, Δ = RigorousInvariantMeasures._fourier_resolvent(Q)
        # ||(I - Q)^{-1}||_2 = 2 on the modes j != 0; RN is an upper bound on it
        @test sup(RN) >= 2 && sup(RN) < 2.000001
        @test isequal_interval(Rbar, max(interval(BigFloat, 1), RN))
        # radius 1e-3 on the diagonal: ||E||_2 <= 1e-3 for every E in the ball, while the
        # Frobenius norm of the radii is 1e-3 * sqrt(2N); Δ is the former
        r = 1e-3
        Qr = [complex(a == b ? interval(0.5 - r, 0.5 + r) : interval(0.0), interval(0.0))
              for a = 1:(2N+1), b = 1:(2N+1)]
        RN, Rbar, minv, Δ = RigorousInvariantMeasures._fourier_resolvent(Qr)
        @test r <= sup(Δ) < r * (1 + 1e-12)
        @test sup(RN) >= 1 / (0.5 - r)
    end
    @testset "wk1_hk_resolvent on the linear doubling map" begin
        D = mod1_dynamic(x -> 2x)
        p = SFW.dfly_coefficient_matrix(D, 2)
        r = wk1_hk_resolvent(doubling_galerkin(16), p, 2, [100.0, 1.0])
        @test sup(r.A) == 0.25
        @test inf(r.DN) > 0
        @test r.Rs !== nothing && sup(r.Rs) < Inf
        @test_throws ArgumentError wk1_hk_resolvent(doubling_galerkin(16), p, 2, [1.0])
    end
end
