# # The induced Liverani-Saussol-Vaienti map
#
# The Liverani-Saussol-Vaienti map ``x \mapsto x(1 + (2x)^\alpha)`` on ``[0, 1/2]``,
# ``2x - 1`` on ``[1/2, 1]``, has a neutral fixed point at ``0``. Its first return map to
# ``[1/2, 1]`` is uniformly expanding with countably many branches. The package approximates
# it by its first ``k`` branches and a linear last one, rescaled to ``[0, 1]``
# (`RescaledApproxInducedLSV`, in `src/PwMapInducedLSV.jl`); this is the map studied here,
# with ``\alpha = 1/2`` and ``k = 15``. The bounds below are for that approximation, not for the
# return map itself.
#
#     julia --project=examples examples/Induced_LSV.jl

using RigorousInvariantMeasures
using IntervalArithmetic
using Plots

D = RigorousInvariantMeasures.RescaledApproxInducedLSV(0.5, 15)

# The coarse partition: norms of the powers of ``Q`` on the space of average zero, the
# computed fixed point and the certified ``L^1`` distance from the invariant density of ``Q``'s
# limit.

B = Ulam(128)
Q = DiscretizedOperator(B, D)
norms = powernormbounds(B, D; Q = Q)
w = invariant_vector(B, Q)
error = distance_from_invariant(B, D, Q, w, norms)

# The fine partition, with the norms carried from the coarse one.

B_fine = Ulam(1024)
Q_fine = DiscretizedOperator(B_fine, D)
norms_fine = finepowernormbounds(B, B_fine, D, norms;
                                 normQ_fine = opnormbound(B_fine, weak_norm(B_fine), Q_fine))
w_fine = invariant_vector(B_fine, Q_fine)
error_fine = distance_from_invariant(B_fine, D, Q_fine, w_fine, norms_fine)
println("n = $(length(B)): L¹ error ≤ $error;  n = $(length(B_fine)): L¹ error ≤ $error_fine")

p1 = plot(B, w; title = "n = $(length(B))")
plot!(p1, B, error, w)
p2 = plot(B_fine, w_fine; title = "n = $(length(B_fine))")
plot!(p2, B_fine, error_fine, w_fine)
plot(p1, p2; layout = (1, 2), size = (800, 300))
