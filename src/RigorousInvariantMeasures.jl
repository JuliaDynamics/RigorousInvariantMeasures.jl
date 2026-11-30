module RigorousInvariantMeasures

import IntervalArithmetic: Interval, mid, radius, @interval
using IntervalArithmetic: setdisplay
# Suppress IA 1.0 decoration suffixes (_com, _trv_NG, …) from interval display.
# The NG flag is raised for scalar * Interval (e.g. 2*x) because IA 1.0 does not
# recognise plain Julia scalar multiplication as directed-rounding-safe; this is a
# known conservatism that is being discussed upstream.  The numerical enclosures are
# still correct; we suppress the cosmetic noise until IA resolves the issue.
#
# `setdisplay` mutates global state in IntervalArithmetic. When run at the top level
# of this module the call happens during precompilation but is not replayed when
# the cached module is loaded — so doctests (and any other downstream user)
# would see the decorated form. Calling it from `__init__` runs the side effect
# every time the module is brought into a fresh session.
function __init__()
    setdisplay(:infsup; decorations = false, ng_flag = false)
    SHOW_PROGRESS_BARS[] = _progress_bars_default()
end
using BallArithmetic: BallMatrix, BallVector, upper_bound_L2_opnorm, upper_bound_norm,
    compute_spectral_projector_schur, SchurSpectralProjectorResult,
    krawczyk_linear_system, svd_bound_L2_opnorm_inverse
using CertifiedPseudospectra.CertifScripts: CertifScripts
import BallArithmetic

@doc raw"""
    show_progress_bars!(flag::Bool) -> flag

Turn the package's progress bars on or off for the rest of the session.

When the package is loaded the bars are on if `ENV["PROGRESS_BARS"]` is set to a true
value (`1`, `true`, `yes`, `on`), off if it is set to a false one (`0`, `false`, `no`,
`off`), and otherwise on exactly when the
session is interactive (`isinteractive()`): a REPL or a notebook shows them, and a script
run as `julia script.jl`, for instance over ssh, does not.  The flag is read when the
package is loaded, not when it is precompiled.
"""
function show_progress_bars!(flag::Bool)
    SHOW_PROGRESS_BARS[] = flag
    return flag
end
export show_progress_bars!

using ProgressMeter: @showprogress
# set at load time by __init__ from _progress_bars_default()
const SHOW_PROGRESS_BARS = Ref(false)
function _progress_bars_default()
    v = lowercase(strip(get(ENV, "PROGRESS_BARS", "")))
    v in ("1", "true", "yes", "on") && return true
    v in ("0", "false", "no", "off") && return false
    return isinteractive()
end

include("RoundedArithmetic.jl")
include("Norms.jl")
include("differentiation_interface.jl")

include("Contractors.jl")

include("AbstractDynamicDefinition.jl")
export Dynamic, endpoints, nbranches, branch, max_inverse_derivative, max_distortion

include("Basis/BasisDefinition.jl")
export opnormbound, weak_norm, strong_norm, aux_norm, integral_covector
include("Observables.jl")
include("NormBounds.jl")
include("NormCacher.jl")


include("GenericAssembler.jl")
export DiscretizedOperator,
    IntegralPreservingDiscretizedOperator, NonIntegralPreservingDiscretizedOperator

include("GenericEstimate.jl")
export invariant_vector, finepowernormbounds, powernormbounds, distance_from_invariant
export distance_from_invariant_residual

include("PwDynamic.jl")
export PwMap, mod1_dynamic
include("DFLY/Interface.jl")
include("DFLY/BV.jl")
include("DFLY/Lipschitz.jl")
include("DFLY/Sobolev.jl")
include("SobolevFourier.jl")
include("FourierGalerkin.jl")

include("Basis/UlamBasis.jl")
export Ulam
include("Basis/CircleHatBasis.jl")
export Hat
include("Basis/IntervalHatBasis.jl")
export HatNP

include("pitrig.jl")
include("NormsOfPowers.jl")

include("Preimages.jl")
include("TransferJets.jl")
include("HermiteSplines.jl")
include("CellTaylorModels.jl")
include("IntervalFFTCommon.jl")
include("Basis/Fourier/FourierIndex.jl")
export Fourier, FourierAnalytic, FourierAdjoint
include("EllipseGeometry.jl")
include("AnnulusGeometry.jl")
export EllipseGeometry, EllipseCompatibility, certify_compatibility
include("Basis/Chebyshev.jl")
export Chebyshev, certify_spectral_gap_discretized
export gram_matrix, inv_gram_matrix, gram_sqrt, inv_gram_sqrt
export l2_measure_conversion_bounds, gram_restrict_to_average_zero
export bernstein_point, bernstein_parameter, bernstein_expansion,
    expands_bernstein_ellipse, to_symmetric_interval

include("DFLY/Analytic.jl")

include("Basis/Legendre.jl")
export Legendre, legendre_basis, change_of_basis_matrices, change_of_basis,
    galerkin_matrix,
    galerkin_matrix_from_chebyshev, l2_resolvent_bound_average_zero,
    l2_transfer_norm_bound, legendre_C_M, legendre_tau_M, legendre_l2_tail,
    legendre_l2_tail_geometric, legendre_dfly, legendre_dfly_smallest_M, legendre_galerkin_defect,
    legendre_dfly_l1, legendre_dfly_l1_smallest_M

include("SpectralCertification.jl")
include("SpectralGap.jl")
# Renamed 2026-11-30: it certifies the discretized operator only, with no lift to the transfer
# operator through the Lasota-Yorke inequality (for that see strong_resolvent_lift).
@deprecate certify_spectral_gap(B, Q; kwargs...) certify_spectral_gap_discretized(B, Q; kwargs...)


include("precompile.jl")

export NormKind, L1, L2, L1μ, L2μ, Linf, Lipschitz, TotalVariation, VarInterval,
    VarCircle, C1, W, WeightedSobolev, Aη, Eρ, Cω, DFLYCoefficients, dfly_triple, strong_kind,
    aux_kind

export PwMap,
    Basis,
    assemble,
    preim,
    Hat,
    Ulam,
    norms_of_powers,
    sinpi,
    cospi,
    dfly,
    distance_from_invariant,
    mod1_dynamic,
    is_refinement

import IntervalArithmetic: Interval, @interval, @biginterval, midradius
using IntervalArithmetic
export Interval

include("Basis/C2Basis.jl")
export C2Basis

# Plot data shared by PlotsExt and MakieExt; plotbasis is implemented by MakieExt.
include("PlotData.jl")
export plotbasis, plotbasis!



include("ConvergenceRatesOriginal.jl")
export convergencerateabstract



# a special example, the induced map for the LSV map
include("InducedLSV.jl")
export ApproxInducedLSV
include("PwMapInducedLSV.jl")

include("NoiseKernel.jl")
export UniformNoiseUlam

include("UniformNoiseUlam.jl")
export UniformKernelUlamPeriodic, UniformKernelUlamReflecting, UniformKernelUlam
export UlamProjectedUniformKernel, UlamProjectedUniformKernelPeriodic, UlamProjectedUniformKernelReflecting

# Function stub for plotting extension
"""
    plot_noisy_system(D::PwMap, K::UniformKernelUlam, w, L; n_samples=1000, n_points=500)

Plot a 3-panel visualization of a dynamical system with uniform noise.
Requires `using Plots` to load the extension that implements this function.

See the PlotsExt extension for full documentation.
"""
function plot_noisy_system end
export plot_noisy_system

# include("NoiseKernel2.jl")
# export UniformNoiseUlam2

include("NormsOfPowersNoise.jl")
export powernormboundsnoise,
    finepowernormboundsnoise,
    abstractpowernormboundsnoise,
    invariant_vector_noise,
    distance_from_invariant_noise,
    norms_of_powers_noise,
    norms_of_powers_sequence_noise

include("NoiseSpecializedEstimate.jl")
export noise_error_aposteriori,
    noise_error_apriori,
    prepare_Wnorm_estimate,
    prepare_derivative_bounds,
    total_variation



#include("Lorenz2DUlam.jl")


#include("SkewProductMapDefinition.jl")
#include("Basis/BasisUlam2DSkewProduct.jl")

include("sample_dynamics.jl")




end
