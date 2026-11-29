# Exact Fourier Galerkin matrices of specific maps. The implementations are in the ArbNumerics
# extension (ext/ArbNumericsExt): load it with `using ArbNumerics`. Moved from DiffusionExperiments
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
