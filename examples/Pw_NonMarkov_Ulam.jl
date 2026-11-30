# # The pieces of the norm bounds, on a nonlinear non-Markov map
#
# The map is the nonlinear modification of ``17x/5 \bmod 1`` of [GalatoloEtAl2023](@cite),
# §9.2. This example builds the bounds on ``\|Q^k|_{U_0}\|`` from their three sources, as
# `powernormbounds` does internally: the trivial bound ``\|Q\|^k``, the bounds computed from
# the matrix, and those from the Lasota-Yorke inequality; their minimum is extended to more
# powers by ``C_{i+j} \le C_i C_j``. The same is then done on a finer partition, with the
# computed bounds replaced by the two-grid bounds from the coarse ones.
#
#     julia --project=examples examples/Pw_NonMarkov_Ulam.jl

using RigorousInvariantMeasures
using IntervalArithmetic
using Plots

D = PwMap(
    [
        x -> 17 * x / 5,
        x -> (34 * ((17 * x - 5) / 17) / 25 + 3) * ((17 * x - 5) / 17),
        x -> (34 * ((17 * x - 10) / 17) / 25 + 3) * ((17 * x - 10) / 17),
        x -> 17 * ((17 * x - 15) / 17) / 5,
    ],
    [interval(0), interval(5) / 17, interval(10) / 17, interval(15) / 17, interval(1)],
    [
        interval(0) interval(1)
        interval(0) interval(1)
        interval(0) interval(1)
        interval(0) interval(0.4)
    ],
)

m, m_extend = 30, 100

# The coarse partition.

B = Ulam(1024)
Q = DiscretizedOperator(B, D)
normQ = opnormbound(B, weak_norm(B), Q)
trivial_norms = norms_of_powers_trivial(normQ, m)
computed_norms = norms_of_powers(B, weak_norm(B), m, Q, integral_covector(B))
_, dfly_norms = norms_of_powers_dfly(B, D, m)
norms = refine_norms_of_powers(min.(trivial_norms, computed_norms, dfly_norms), m_extend)

w = invariant_vector(B, Q)
error = distance_from_invariant(B, D, Q, w, norms)

# The fine partition.

B_fine = Ulam(2^15)
Q_fine = DiscretizedOperator(B_fine, D)
normQ_fine = opnormbound(B_fine, weak_norm(B_fine), Q_fine)
trivial_norms_fine = norms_of_powers_trivial(normQ_fine, m_extend)
twogrid_norms_fine = norms_of_powers_from_coarser_grid(B_fine, B, D, norms, normQ_fine)
_, dfly_norms_fine = norms_of_powers_dfly(B_fine, D, m_extend)
norms_fine = refine_norms_of_powers(min.(trivial_norms_fine, twogrid_norms_fine, dfly_norms_fine), m_extend)

w_fine = invariant_vector(B_fine, Q_fine)
error_fine = distance_from_invariant(B_fine, D, Q_fine, w_fine, norms_fine)
println("n = $(length(B)): L¹ error ≤ $error;  n = $(length(B_fine)): L¹ error ≤ $error_fine")

p1 = plot(1:m, [trivial_norms computed_norms dfly_norms]; yscale = :log10,
          label = ["‖Q‖^k" "computed" "Lasota-Yorke"], title = "bounds on ‖Q^k|U₀‖, n = 1024",
          xlabel = "k")
p2 = plot(B_fine, w_fine; title = "n = $(length(B_fine))")
plot!(p2, B_fine, error_fine, w_fine)
plot(p1, p2; layout = (1, 2), size = (900, 320))
