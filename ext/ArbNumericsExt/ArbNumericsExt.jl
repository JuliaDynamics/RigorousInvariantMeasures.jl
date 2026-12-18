module ArbNumericsExt

# doubling_bessel_matrix, documented in src/FourierGalerkin.jl. Moved from DiffusionExperiments
# (7383d6d: src/Systems.jl doubling_bessel_matrix, src/FourierNoise.jl _arb_to_interval).

import RigorousInvariantMeasures: doubling_bessel_matrix
using RigorousInvariantMeasures: RigorousInvariantMeasures
using ArbNumerics: ArbNumerics, ArbReal, ArbComplex, setworkingprecision, workingprecision
using IntervalArithmetic: Interval, interval, inf, sup, mag, hull, isbounded
using TaylorSeries: Taylor1, get_order

# The ball of `x` as an interval of `T`. The midpoint and the radius are converted to
# BigFloat by rounding to nearest, which moves each by at most half an ulp of the result;
# the radius is widened by one ulp of each, so the interval contains the ball whatever
# Arb's precision is.
function _arb_to_interval(x::ArbReal, ::Type{T}) where {T}
    m = BigFloat(ArbNumerics.midpoint(x))
    r = BigFloat(ArbNumerics.radius(x))
    w = interval(BigFloat, r) + interval(BigFloat, eps(m)) + interval(BigFloat, eps(r))
    return interval(T, m) + interval(T, -sup(w), sup(w))
end
_arb_to_interval(z::ArbComplex, ::Type{T}) where {T} =
    complex(_arb_to_interval(real(z), T), _arb_to_interval(imag(z), T))

function doubling_bessel_matrix(K::Integer; T = BigFloat)
    setworkingprecision(ArbReal, bits = precision(BigFloat))
    n = 2K + 1
    Q = Matrix{Complex{Interval{T}}}(undef, n, n)
    zero_ = interval(T, 0)
    Threads.@threads for j = 0:K
        x = ArbReal(π) * j / 5
        for k = -K:K
            q = j == 0 ? (k == 0 ? interval(T, 1) : zero_) :
                _arb_to_interval(ArbNumerics.besselj(ArbReal(k - 2j), x), T)
            Q[j+K+1, k+K+1] = complex(q, zero_)
            Q[-j+K+1, -k+K+1] = complex(q, zero_)
        end
    end
    return Q
end

include("FourierBernoulli.jl")

end
