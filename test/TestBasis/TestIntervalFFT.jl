using RigorousInvariantMeasures
using IntervalArithmetic

# The exact transform of a vector of rationals, divided by N, enclosed at `bits` bits: the roots
# of unity are cospi and sinpi of an interval argument, so every step is outward rounded.
function _reference_dft(x::Vector{<:Rational}, bits)
    setprecision(BigFloat, bits) do
        N = length(x)
        [sum(interval(BigFloat, x[j+1]) *
             complex(IntervalArithmetic.cospi(t), -IntervalArithmetic.sinpi(t)) for (j, t) in
             ((j, interval(BigFloat, 2 * mod(j * k, N)) / N) for j = 0:N-1)) / N
         for k = 0:N-1]
    end
end

_contains(Y, Z) = all(issubset_interval(real(Z[k]), real(Y[k])) &&
                      issubset_interval(imag(Z[k]), imag(Y[k])) for k in eachindex(Y))

@testset "interval_fft against the exact transform" begin
    N = 64
    x = [((7 * j^2 + 3 * j + 1) % 101 - 50) // 37 for j = 0:N-1]

    # Float64: the reference at 256 bits lies inside the enclosure, which is tight
    Y = interval_fft(interval.(Float64.(x)) .+ 0im)
    x64 = Rational{BigInt}.(Float64.(x))               # the inputs the transform really saw
    Z = _reference_dft(x64, 256)
    @test _contains(Y, Z)
    @test maximum(radius(real(y)) for y in Y) < 1e-12

    # BigFloat at 256 bits, with no FFT package loaded: the reference at 1024 bits lies inside,
    # and the output is at the working precision.  The inputs are enclosures of the rationals,
    # so the reference is that of the rationals themselves.
    setprecision(BigFloat, 256) do
        xb = [interval(BigFloat, q) for q in x]
        Yb = interval_fft(xb)
        @test eltype(Yb) == Complex{Interval{BigFloat}}
        @test precision(mid(real(Yb[1]))) == 256
        @test _contains(Yb, _reference_dft(x, 1024))
        r = maximum(radius(real(y)) for y in Yb)
        @test r < 1e-70
        @test r > 1e-80
    end
    # inputs with a radius: every transform of a vector inside the input is enclosed
    v = [interval(q - 1 // 1000, q + 1 // 1000) for q in Float64.(x)]
    Yv = interval_fft(v)
    @test _contains(Yv, _reference_dft(Rational{BigInt}.(Float64.(x)), 256))
    @test _contains(Yv, _reference_dft(Rational{BigInt}.(Float64.(x)) .+ 1 // 2000, 256))

    @test_throws ArgumentError interval_fft(interval.(ones(12)) .+ 0im)
end

@testset "Arbitrary-precision interval_fft and assembly" begin
    setprecision(BigFloat, 256) do
        # FFT of the all-ones vector: N at the DC bin, 0 elsewhere.
        N = 8
        v = Complex{Interval{BigFloat}}[
            complex(interval(BigFloat, 1), interval(BigFloat, 0)) for _ = 1:N
        ]
        y = RigorousInvariantMeasures.interval_fft(v)
        @test in_interval(1, real(y[1]))
        @test all(in_interval(0, real(y[i])) for i = 2:N)
        # The point of the arbitrary-precision path: the enclosure is far
        # tighter than anything Float64 could give.
        @test radius(real(y[1])) < 1e-60

        # End-to-end arbitrary precision: with a BigFloat dynamic, the
        # preimage bisection, the frequency sweep and the FFT all stay in
        # BigFloat, so the assembled enclosure goes far below Float64 eps.
        # (This is what `unbounded_like` in Preimages.jl unblocked; the
        # placeholder used to be Interval{Float64} and pinned the whole
        # pipeline to double precision.)
        f(x) = 2 * x + interval(BigFloat, 1) / 2 * x * (1 - x)
        xb = (interval(BigFloat, 5) - sqrt(interval(BigFloat, 17))) / 2
        z, o = interval(BigFloat, 0), interval(BigFloat, 1)
        D = RigorousInvariantMeasures.PwMap(
            [x -> f(x), x -> f(x) - 1],
            [z, xb, o],
            [z o; z o];
            full_branch = true,
        )
        B = FourierAnalytic(8, 64, W{3,1}; T = BigFloat)

        cd = RigorousInvariantMeasures.Dual(B, D; ϵ = 1e-30, max_iter = 2000)
        @test cd.x[3] isa Interval{BigFloat}
        @test maximum(radius.(cd.x)) < 1e-28

        M = RigorousInvariantMeasures.assemble(B, D; ϵ = 1e-30, max_iter = 2000)
        @test eltype(M) == Complex{Interval{BigFloat}}
        @test size(M) == (17, 17)
        @test maximum(max(radius(real(w)), radius(imag(w))) for w in M) < 1e-28
    end
end

@testset "mod1_dynamic honours the T keyword" begin
    D64 = mod1_dynamic(x -> 2 * x + 0.5 * x * (1 - x))
    @test D64.branches[1].X[1] isa Interval{Float64}

    setprecision(BigFloat, 256) do
        # Coefficients must be written at the target precision: `T` sets the
        # endpoints and hence the preimage bisection, not the literals in `f`.
        Dbig = mod1_dynamic(
            x -> 2 * x + interval(BigFloat, 1) / 2 * x * (1 - x);
            T = BigFloat,
        )
        @test Dbig.branches[1].X[1] isa Interval{BigFloat}

        B = FourierAnalytic(8, 64, W{3,1}; T = BigFloat)
        M = RigorousInvariantMeasures.assemble(B, Dbig; ϵ = 1e-40, max_iter = 2000)
        @test eltype(M) == Complex{Interval{BigFloat}}
        @test maximum(max(radius(real(w)), radius(imag(w))) for w in M) < 1e-38
    end
end
