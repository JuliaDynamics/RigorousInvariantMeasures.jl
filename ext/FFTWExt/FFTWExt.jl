"""
    FFTWExt

Triggered by `using FFTW`. Provides the FFT-based assembly methods for the
Fourier and Chebyshev bases. Without this extension loaded, the basis
types are still constructible and most introspection methods (`length`,
`getindex`, `weak_norm`, …) work, but `assemble(B, D)` calls — and any
pipeline that goes through them — raise a `MethodError`.

The enclosing transform these methods call, `interval_fft`, is in the package and does not use
FFTW; no code in this extension calls FFTW.
"""
module FFTWExt

using RigorousInvariantMeasures
using IntervalArithmetic
using FastRounding
using FFTW

import RigorousInvariantMeasures: assemble, assemble_common, opnormbound, L2, W,
    Fourier, FourierAdjoint, FourierAnalytic, Chebyshev, Dynamic,
    NormKind, Observable, ProjectedFunction,
    interval_fft

include("Fourier.jl")
include("FourierObservables.jl")
include("Chebyshev.jl")

end  # module FFTWExt
