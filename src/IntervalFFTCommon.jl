using IntervalArithmetic
# Selective import: a bare `using BallArithmetic` would shadow
# IntervalArithmetic's `sup` inside this module.
using BallArithmetic: BallVector, ball_fft

export interval_fft

@doc raw"""
    interval_fft(v::AbstractVector{Complex{Interval{T}}})
    interval_fft(v::AbstractVector{Interval{T}})

An enclosure of the discrete Fourier transform of every vector in `v`, divided by its length
`N`, ``y_k = N^{-1} \sum_j v_j e^{-2\pi i jk/N}``, at the working precision of `T`
(`Float64`, or `BigFloat` at the current precision). `N` must be a power of two.

The vector of intervals is converted to a ball vector containing it (`BallVector` of
BallArithmetic's interval extension, which takes the disk around each rectangle), transformed
by `BallArithmetic.ball_fft` with its default method `:brisebarreetal2023`, and converted back
by `interval` of the same extension, which takes the rectangle around each disk with the lower
ends rounded down and the upper ends rounded up. The division by `N` is in interval arithmetic.

The enclosure is that of `ball_fft`: the radix-2 algorithm of Fig. 1 of Brisebarre, Muller and
Picot (ARITH 2023), with the roots of unity rounded to nearest, and the radius
``\sqrt 2\, b_n \|X\|_{\infty\perp} + \|r\|_1`` built from their equation (4). The algorithm and
the bound are BallArithmetic's and are generic in the float type, so no FFT package is needed.
"""
function interval_fft(v::AbstractVector{Complex{Interval{T}}}) where {T <: AbstractFloat}
    N = length(v)
    y = ball_fft(BallVector(v))
    return [interval(y[k]) / N for k = 1:N]
end

interval_fft(v::AbstractVector{Interval{T}}) where {T <: AbstractFloat} =
    interval_fft(complex.(v, zero(eltype(v))))
