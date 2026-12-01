export BZ, Lorenz, FastLorenz

# The constants of BZ() as BigFloat intervals, from decimal expansions. A and C are the
# expansions the package has always used; both lie in the enclosures of `bz_constants`.
# B, until 2026-12-01 the interval between two expansions that did not contain the root of the
# orbit equation (they agree with it to 17 significant digits only), is the enclosure of b that
# `bz_constants()` certifies at 256 bits, with its ends rounded outward to 76 decimal places;
# test/TestBZConstants.jl checks that it contains the certified enclosure.
function bz_constants_stored()
    A = Interval{BigFloat}(BigFloat(
        "0.5060735690368223513195993710530479569801417368282037493809901142182256388277772"))
    B = interval(BigFloat,
        BigFloat("0.0232885283030703205447815804402391873566994364808885264612318273983102252818"),
        BigFloat("0.0232885283030703205447815804402391873566994364808885264612318273983102252819"))
    C = Interval{BigFloat}(BigFloat(
        "0.121205692738975111744666848150620569782497212127938371936404761693002104361654"))
    return (A = A, B = B, C = C)
end

"""
    BZ()

The three-branch model of the Belousov-Zhabotinsky reaction, as the `PwMap` with branches

```
T(x) = (A - (1/8 - x)^(1/3)) e^(-x) + B,            0 ≤ x ≤ 1/8,
T(x) = (A + (x - 1/8)^(1/3)) e^(-x) + B,          1/8 ≤ x ≤ 3/10,
T(x) = C (10 x e^(-10x/3))^19 + B,               3/10 ≤ x ≤ 1,
```

on the partition `0 < 1/8 < 3/10 < 1`. The three constants are enclosed from the decimal
expansions written in the source (`bz_constants_stored`), `A` and `C` as thin `BigFloat`
intervals rounded to `Float64` and `B` as an interval that contains the enclosure certified by
[`bz_constants`](@ref RigorousInvariantMeasures.bz_constants); the branch endpoints are
the images of the partition points under the branch they belong to, so that the map is built
from enclosures throughout.

The cube root is written with the rational exponent `1//3`: the Newton step for the preimages
takes the derivative through `Taylor1{Interval} ^ Interval`, where TaylorSeries truncates the
exponent to an integer and throws.
"""
function BZ()
    K = bz_constants_stored()
    BZA = Interval{Float64}(K.A)
    BZB = Interval{Float64}(K.B)
    BZC = Interval{Float64}(K.C)

    # The cube root carries a rational exponent, not the interval one it used to have: the Newton
    # step for the preimages takes the derivative through `Taylor1{Interval} ^ Interval`, where
    # TaylorSeries truncates the exponent to an integer and throws. Writing it as exp(log(u)/3)
    # also works and is tighter by a factor of two on thin arguments, at 1e-16 against Ulam radii of
    # 1e-11, but returns the empty interval at u = 0, which is the branch point x = 1/8.
    T_left_leq_1_8(x) = (BZA - (interval(1.0) / 8 - x)^(1//3)) * exp(-x) + BZB
    T_left_geq_1_8(x) = (BZA + (x - interval(1.0) / 8)^(1//3)) * exp(-x) + BZB
    T_right(x) = BZC * (10x * exp(-interval(10) / 3 * x))^(19) + BZB

    return PwMap(
        [T_left_leq_1_8, T_left_geq_1_8, T_right],
        [interval(0), interval(1) / 8, interval(3) / 10, interval(1)],
        [
            T_left_leq_1_8(interval(0)) T_left_leq_1_8(interval(1) / 8)
            T_left_geq_1_8(interval(1) / 8) T_left_geq_1_8(interval(3) / 10)
            T_right(interval(3) / 10) T_right(interval(1))
        ],
    )
end

@doc raw"""
    bz_constants(; precision = 256, radius = big"1e-50") -> (A, C, b, certified)

Enclosures, in `Interval{BigFloat}` at `precision` bits, of the three constants of [`BZ`](@ref):

- ``A = u^{-2/3}/3 - u^{1/3}``, ``u = 3/10 - 1/8``, which makes the left branch flat at
  ``x = 3/10``, where the right branch is flat (``\frac{d}{dx}\,10x e^{-10x/3} = 0`` there);
- ``C = (A + u^{1/3}) e^{-3/10} / (3/e)^{19}``, which makes the map continuous at ``3/10``;
- ``b`` such that the orbit of the critical point ``3/10`` lands, after five steps, on a fixed
  point: ``(b, x_1, …, x_5)`` solves ``x_1 = T_b(3/10)``, ``x_{i+1} = T_b(x_i)``,
  ``T_b(x_5) = x_5``.

`b` is the first component of the Krawczyk operator ``K`` on the box ``V`` of the given `radius`
around an approximate solution (Newton steps on midpoints, not rigorous, only choose the centre);
`certified` is whether ``K \subset \operatorname{int} V``, in which case the box holds exactly one
solution and it lies in ``K``. The derivatives of ``T_b`` are taken with TaylorSeries.
"""
function bz_constants(; precision = 256, radius = big"1e-50")
    setprecision(BigFloat, precision) do
        I(x) = interval(BigFloat, x)
        x0, e8 = I(3) / 10, I(1) / 8
        u = x0 - e8
        A = u^(-2 // 3) / 3 - u^(1 // 3)
        C = (A + u^(1 // 3)) * exp(-x0) / (I(3) * exp(-I(1)))^19
        T1(x, b) = (A - (e8 - x)^(1 // 3)) * exp(-x) + b
        T2(x, b) = (A + (x - e8)^(1 // 3)) * exp(-x) + b
        T3(x, b) = C * (10x * exp(-I(10) / 3 * x))^19 + b
        function T(x, b)
            c = x isa Taylor1 ? x[0] : x
            sup(c) <= inf(e8) && return T1(x, b)
            inf(c) >= sup(e8) && sup(c) <= inf(x0) && return T2(x, b)
            inf(c) >= inf(x0) && return T3(x, b)
            throw(DomainError(c, "the point straddles a branch point of the BZ map"))
        end
        dT(x, b) = TaylorSeries.differentiate(T(Taylor1([x, one(x)], 1), b))[0]
        F(v) = [T(x0, v[1]) - v[2]; [T(v[i], v[1]) - v[i+1] for i = 2:5]; T(v[6], v[1]) - v[6]]
        function J(v)
            M = zeros(eltype(v), 6, 6)
            M[:, 1] .= one(v[1])
            for i = 1:5
                M[i, i+1] = -one(v[1])
            end
            for i = 2:6
                M[i, i] += dT(v[i], v[1])
            end
            M[6, 6] -= one(v[1])
            return M
        end
        v = [big"0.0232885283030703"]
        let x = T(x0, I(v[1]))
            for _ = 1:5
                push!(v, mid(x))
                x = T(x, I(v[1]))
            end
        end
        for _ = 1:6
            v = v .- mid.(J(I.(v))) \ mid.(F(I.(v)))
        end
        m = I.(v)
        Y = I.(inv(mid.(J(m))))
        V = [interval(c - radius, c + radius) for c in v]
        Id = I.(Matrix{BigFloat}(LinearAlgebra.I, 6, 6))
        K = m .- Y * F(m) .+ (Id .- Y * J(V)) * (V .- m)
        return (A = A, C = C, b = K[1], certified = all(isinterior.(K, V)))
    end
end

"""
    Lorenz(θ = 109 / 64, α = 51 / 64)

The one-dimensional map induced on the unstable direction by the geometric
Lorenz flow, with the two branches `θ(1/2-x)^α` and `1-θ(x-1/2)^α`.
"""
Lorenz(θ = 109 / 64, α = 51 / 64) = PwMap(
    [x -> θ * (0.5 - x)^α, x -> 1 - θ * (x - 0.5)^α],
    [@interval(0), @interval(0.5), @interval(1)],
    [
        θ*(interval(0.5))^α interval(0.0)
        interval(1.0) 1-θ*(interval(0.5))^α
    ],
)

"""
    fastpow(x, α)

The power `x^α` evaluated as `exp(α log x)`, which on an interval argument is
cheaper than the interval power and returns a decorated interval rather than the
`_NG` of `^`; the branch at `x = 0` is there because `log` of the thin zero is
`-∞` and `exp(α · -∞)` comes back as the empty interval, so the identity at zero
has to be supplied.
"""
fastpow(x, α) = iszero(x) ? x : exp(α * log(x))

"""
    FastLorenz(θ = 109 / 64, α = 51 / 64)

`Lorenz` with the two branches evaluated through `fastpow`
instead of the interval power. The endpoint matrix is the same and still uses
`^`, since it is computed once.
"""
FastLorenz(θ = 109 / 64, α = 51 / 64) = PwMap(
    [x -> θ * fastpow(0.5 - x, α), x -> 1 - θ * fastpow(x - 0.5, α)],
    [@interval(0), @interval(0.5), @interval(1)],
    [
        θ*(interval(0.5))^α interval(0.0)
        interval(1.0) 1-θ*(interval(0.5))^α
    ],
)
