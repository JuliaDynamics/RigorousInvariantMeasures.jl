# Fourier Galerkin matrices: exact ones of specific maps, and the trapezoidal assembly corrected by
# Bernoulli polynomials. The implementations are in the ArbNumerics extension (ext/ArbNumericsExt):
# load it with `using ArbNumerics`. Moved from DiffusionExperiments
# (7383d6d: src/Systems.jl, src/FourierNoise.jl).

export doubling_bessel_matrix

@doc raw"""
    doubling_bessel_matrix(K; T = BigFloat) -> Matrix{Complex{Interval{T}}}

The Galerkin matrix ``Q_{jk} = \int_0^1 e^{2πiky}e^{-2πijT(y)}\,dy``, ``|j|, |k| \le K``, index
``j + K + 1``, of the perturbed doubling map ``T(y) = 2y + \tfrac1{10}\sin 2πy``, exactly: with
``e^{-2πijT(y)} = e^{-4πijy}e^{-i(πj/5)\sin 2πy}`` and the Jacobi–Anger expansion
``e^{-iz\sin θ} = \sum_nJ_n(z)e^{-inθ}``, the integral keeps only ``n = k - 2j``, so
``Q_{jk} = J_{k-2j}(πj/5)``, a real number. Each entry is Arb's ball for the Bessel function at
the current `BigFloat` precision, converted to an `Interval{T}` that contains the ball, and
``Q_{-j,-k} = Q_{jk}`` since ``J_{-n}(-x) = J_n(x)``. There is no sampling and no aliasing.
Defined in the ArbNumerics extension: load it with `using ArbNumerics`.
"""
function doubling_bessel_matrix end

export assemble_bernoulli

@doc raw"""
    assemble_bernoulli(B::FourierAdjoint, T; R, cells = 1024, bits = 256, sample_bits = nothing)
        -> (P = P, ε = ε)

An enclosure of the Galerkin matrix ``P_{jk} = \int_0^1 e^{2πiky}e^{-2πijT(y)}\,dy``,
``|j|, |k| \le K = `` `B.k`, in the layout ``[0:K; -K:-1]`` of `assemble(B, T)`, for a function
``T`` of class ``C^{R+1}`` on ``[0, 1]`` that need not be periodic: the trapezoidal sums of
`assemble(B, T)` on the ``N`` = `length(B.p)` points ``m/N``, corrected by the periodised Bernoulli
polynomials that carry the jumps of the derivatives of ``f_j = e^{-2πijT}`` at ``0 \equiv 1``, plus
the aliasing of what is left. `ε[i]` is the bound added to every entry of row `i`.

**Lemma.** Let ``f \in C^{R+1}[0,1]``, ``R \ge 1``, ``d_r = f^{(r)}(1) - f^{(r)}(0)``,
``\hat f(\ell) = \int_0^1 f(y)e^{-2πi\ell y}\,dy``, ``\tilde f_N(\ell) = N^{-1}\sum_{m=0}^{N-1}f(m/N)e^{-2πi\ell m/N}``,
and ``B_k`` the Bernoulli polynomials on ``[0, 1)`` (``B_1(y) = y - \tfrac12``). For ``|\ell| \le K < N/2``,
```math
\Bigl|\hat f(\ell) - \tilde f_N(\ell) + \sum_{r=0}^{R}\frac{d_r}{(r+1)!}E_{r+1}(\ell)\Bigr|
\le \frac{2\|f^{(R+1)}\|_{L^1}}{(2πN)^{R+1}}\Bigl(\frac{1}{(1-ρ)^{R+1}} + \frac{1}{R(1-ρ)^{R}}\Bigr),
\qquad ρ = K/N,
```
where ``E_k(\ell) = N^{-1}\sum_m B_k(m/N)e^{-2πi\ell m/N} - \hat B_k(\ell)`` is the trapezoidal error of ``B_k``:
``E_1(0) = -1/(2N)``, ``E_1(\ell) = 1/(N(e^{-2πi\ell/N} - 1)) + 1/(2πi\ell)`` for ``\ell \ne 0``, and for ``k \ge 2``
```math
E_k(\ell) = -\frac{k!}{(2πiN)^k}\bigl(ζ(k, 1 + x) + (-1)^kζ(k, 1 - x)\bigr), \qquad x = \ell/N,
```
with ``ζ(k, a) = (-1)^kψ^{(k-1)}(a)/(k-1)!`` the Hurwitz zeta function.

*Proof.* Integrating by parts ``r + 1`` times, ``\hat f(n) = -\sum_{r=0}^{R}d_r(2πin)^{-r-1} + (2πin)^{-R-1}\widehat{f^{(R+1)}}(n)``
for ``n \ne 0``. The periodisation of ``B_k`` has ``\hat B_k(n) = -k!(2πin)^{-k}`` for ``n \ne 0`` and
``\hat B_k(0) = 0``, so ``s = \sum_{r=0}^{R}d_rB_{r+1}/(r+1)!`` has the same jump terms, and
``g = f - s`` is ``C^R`` on the circle (its value at ``0`` is ``f(0) - s(0)``, with ``s`` taken on ``[0, 1)``),
with ``|\hat g(n)| \le \|f^{(R+1)}\|_{L^1}(2π|n|)^{-R-1}`` for ``n \ne 0``. The Fourier series of ``g`` converges
absolutely, so by Poisson summation ``\tilde g_N(\ell) = \sum_q\hat g(\ell + qN)``. Since
``\hat f = \hat g + \hat s`` and ``\tilde f_N = \tilde g_N + \tilde s_N``,
``\hat f(\ell) - \tilde f_N(\ell) + \sum_r d_rE_{r+1}(\ell)/(r+1)! = -\sum_{q \ne 0}\hat g(\ell + qN)``, and
``|\ell + qN| \ge N(|q| - ρ)`` with ``\sum_{q \ge 1}(q - ρ)^{-R-1} \le (1-ρ)^{-R-1} + \int_1^∞(t - ρ)^{-R-1}dt``
gives the bound. For ``k \ge 2``, ``E_k(\ell) = \sum_{q \ne 0}\hat B_k(\ell + qN)``, which is the formula above; for
``k = 1`` the sum ``\sum_{m=0}^{N-1}mω^m = N/(ω - 1)``, ``ω = e^{-2πi\ell/N} \ne 1``, gives ``E_1``. ``\square``

The correction is formed from ``E_k`` directly rather than from the trapezoidal sums of ``B_k``: the
``d_r`` grow like ``(2π|j|\max|T'|)^r`` and ``E_k`` is of size ``N^{-k}``, so their products are small, while
``s`` itself is not.

**Implementation.** `assemble(B, T)` gives ``\tilde f_{j,N}(-k)`` for every row (its
rounding enclosed; it needs `using FFTW`). The jets of ``f_j`` at ``0`` and ``1`` to order ``R`` are
`TaylorSeries` jets of `T` in interval arithmetic, so `T` must accept `Interval{Float64}` and
`Taylor1{Interval{Float64}}` arguments. ``E_k`` is evaluated in Arb (`ArbNumerics.polygamma`) at
`bits` bits and converted to an enclosing interval. For the norm: on each of `cells` equal
cells ``C`` the jet of `T` over ``C`` to order ``R + 1`` encloses ``τ_k(y) = T^{(k)}(y)/k!``, ``y \in C``; since
``f_j(y + t) = f_j(y)\exp(-2πij\sum_{k \ge 1}τ_k(y)t^k)`` and the exponential has nonnegative Taylor
coefficients, ``|f_j^{(n)}(y)| \le n![t^n]\exp(2π|j|\sum_k\sup_C|τ_k|\,t^k)``, and
``\|f_j^{(R+1)}\|_{L^1} \le \sum_C|C|\sup_C|f_j^{(R+1)}|``, a polynomial in ``|j|`` with nonnegative coefficients
formed once. The bound ``ε_j`` of the lemma is added to each entry of row ``j`` as the square
``[-ε_j, ε_j] + i[-ε_j, ε_j]``.

**Precision of the samples.** With `sample_bits = nothing` the trapezoidal sums are those of
`assemble(B, T)` in `Float64`, where the phase ``2πjT(m/N)`` of each sample carries a rounding
error of order ``|j|`` ulps, and the correction is formed in `Float64` intervals. With
`sample_bits = p` (``p \ge 64``) every step is in `BigFloat` interval arithmetic at ``p`` bits: the
samples ``e^{-2πijτ_m}`` with ``τ_m \ni T(m/N)``, their transform by [`interval_fft`](@ref) (so
``N`` must be a power of two), the jets, ``E_k`` and the correction; each entry is then rounded
outward to an `Interval{Float64}`. `T` must then also accept `Interval{BigFloat}` and
`Taylor1{Interval{BigFloat}}` arguments, and its constants enter with the enclosures they have
there (a `Float64` constant is a point, an `Interval{Float64}` keeps its radius).

Defined in the ArbNumerics extension: load it with `using ArbNumerics`, and `using FFTW` for
`assemble`. Throws if ``R < 1``, if ``N < 2K + 1``, if a cell jet is unbounded, and with
`sample_bits` if ``p < 64`` or ``N`` is not a power of two.
"""
function assemble_bernoulli end
