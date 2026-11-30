# Example: Comparing generic vs finer noise error estimates
#
# This example demonstrates the full workflow for computing both the
# standard DFLY-based error bound (distance_from_invariant on a NoisyOperator) and
# the finer a posteriori bound (noise_error_aposteriori) for a noisy
# dynamical system, then compares them. The a posteriori bound is written for the
# operator π N_ξ π of Galatolo, Monge, Nisoli (Nonlinearity 33 (2020) 4237), so the
# kernel is UlamProjectedUniformKernel.

using RigorousInvariantMeasures
using IntervalArithmetic

# ── 1. Define the dynamics ──────────────────────────────────────────

# A perturbed 4x map on [0,1]
D = mod1_dynamic(x -> 4x + RigorousInvariantMeasures.sinpi(8x) / 100)
println("Dynamic: 4x + sin(8πx)/100  mod 1")
println("  $(nbranches(D)) branches")

# ── 2. Assemble operator + noise kernel ─────────────────────────────

K_size = 512
B = Ulam(K_size)
ξ = 33 // K_size        # support of the uniform noise: 33 bins
NK = UlamProjectedUniformKernelReflecting(B, ξ)

noise_size_rel = Float64(ξ)
println("Partition size: $K_size")
println("Noise relative size: $noise_size_rel")

Q = DiscretizedOperator(B, D)
QK = NoisyOperator(Q, NK)
println("Operator assembled.")

# ── 3. Compute invariant measure via power iteration ────────────────

w = invariant_vector(B, QK; iter=30)
println("Invariant vector computed (power iteration, 30 steps).")
println("  sum(w)/K = $(sum(w)/K_size)  (should be ≈ 1)")

# ── 4. Compute norms of powers ──────────────────────────────────────

println("\nComputing norms of powers...")
norms = powernormbounds(B, QK)
println("  $(length(norms)) norms computed")
println("  last norm: $(norms[end])")

# ── 5. Generic DFLY error bound ─────────────────────────────────────

generic_error = distance_from_invariant(B, QK, w, norms)
println("\n── Generic DFLY error bound ──")
println("  ||f - f*||₁ ≤ $generic_error")

# ── 6. Finer a posteriori error bound ──────────────────────────────

println("\nPreparing finer estimate...")

# The a posteriori bound needs, for one n, α ≥ ‖L_δⁿ|_V‖ < 1 and
# sumCi ≥ Σ_{i<n} ‖L_δⁱ|_V‖ (the 0th being 1): the first n with a bound below 1
n = findfirst(<(1), norms)
n === nothing && error("no bound on the norms of the powers is below 1")
α = norms[n]
sumCi = foldl(RigorousInvariantMeasures.:⊕₊, norms[1:n-1]; init = 1.0)

# The residual ‖N_ξ Q w - w‖₁, certified (interval arithmetic, upward-rounded norm)
numeric_error = RigorousInvariantMeasures.residualbound(B, L1, QK, w)

# Preimage data for the finer estimate
println("  Computing preimage data...")
prep1 = prepare_Wnorm_estimate(D, B)
println("  Computing derivative bounds...")
prep2 = prepare_derivative_bounds(D, B)

# The a posteriori estimate
println("  Computing a posteriori bound...")
L1err, apriori_err, Linf_est = noise_error_aposteriori(
    prep1, prep2, w, numeric_error, B, NK, α, sumCi,
)

println("\n── A posteriori finer error bound ──")
println("  ||f - f*||₁ ≤ $L1err  (finer)")
println("  ||f - f*||₁ ≤ $apriori_err  (a priori)")

# ── 7. Compare the two bounds ──────────────────────────────────────

println("\n── Comparison ──")
println("  Generic DFLY bound:       $generic_error")
println("  A posteriori finer bound: $L1err")
if L1err < generic_error
    ratio = generic_error / L1err
    println("  Improvement factor:       $(round(ratio, digits=2))x tighter")
else
    println("  (Finer bound is not tighter in this case)")
end

println("\n  Max L∞ estimate: $(maximum(Linf_est))")
println("  Numeric error:   $numeric_error")
println("  α (contraction): $α")
println("  Σ Cᵢ:            $sumCi")
