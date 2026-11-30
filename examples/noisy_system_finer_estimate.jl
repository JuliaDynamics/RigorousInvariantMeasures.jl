# # A noisy map: the generic bound and the a posteriori bound
#
# For the map ``T(x) = 4x + \sin(8\pi x)/100 \bmod 1`` with additive uniform noise of width
# ``\xi`` and reflecting boundary, discretized as ``\pi N_\xi \pi`` on the Ulam basis
# (`UlamProjectedUniformKernelReflecting`), this example computes two certified bounds on the
# ``L^1`` distance between the computed density and the stationary density: the generic one,
# `distance_from_invariant` on the `NoisyOperator`, and the a posteriori one,
# `noise_error_aposteriori`, which uses the computed density. The a posteriori bound is written
# for the operator ``\pi N_\xi \pi`` of Galatolo, Monge, Nisoli, Nonlinearity 33 (2020) 4237.
#
#     julia --project=examples examples/noisy_system_finer_estimate.jl

using RigorousInvariantMeasures
using IntervalArithmetic

# ## The noisy operator

D = mod1_dynamic(x -> 4x + RigorousInvariantMeasures.sinpi(8x) / 100)
K_size = 512
B = Ulam(K_size)
ξ = 33 // K_size          # the support of the noise: 33 cells
NK = UlamProjectedUniformKernelReflecting(B, ξ)
Q = DiscretizedOperator(B, D)
QK = NoisyOperator(Q, NK)

# ## The generic bound
#
# The norms of the powers of `QK` on the space of average zero, the fixed point by 30 steps of
# the power iteration, and the certified distance.

norms = powernormbounds(B, QK)
w = invariant_vector(B, QK; iter = 30)
generic_error = distance_from_invariant(B, QK, w, norms)
println("generic bound: ‖f - f*‖₁ ≤ $generic_error")

# ## The a posteriori bound
#
# It needs, for one ``n``, ``\alpha \ge \|L_\delta^n|_V\| < 1`` and
# ``\Sigma \ge \sum_{i<n} \|L_\delta^i|_V\|`` (the 0th being 1); the first ``n`` with a bound
# below 1 is taken. The residual ``\|N_\xi Q w - w\|_1`` is certified (interval arithmetic,
# upward-rounded norm).

n = findfirst(<(1), norms)
n === nothing && error("no bound on the norms of the powers is below 1")
α = norms[n]
sumCi = foldl(RigorousInvariantMeasures.:⊕₊, norms[1:n-1]; init = 1.0)
residual = RigorousInvariantMeasures.residualbound(B, L1, QK, w)

prep1 = prepare_Wnorm_estimate(D, B)
prep2 = prepare_derivative_bounds(D, B)
L1err, apriori_err, Linf_est = noise_error_aposteriori(prep1, prep2, w, residual, B, NK, α, sumCi)

println("a posteriori bound: ‖f - f*‖₁ ≤ $L1err")
println("a priori bound:     ‖f - f*‖₁ ≤ $apriori_err")
println("n = $n, α = $α, Σ = $sumCi, residual = $residual, max L∞ estimate = $(maximum(Linf_est))")
