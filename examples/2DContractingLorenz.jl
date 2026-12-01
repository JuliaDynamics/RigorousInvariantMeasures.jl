# # The one-dimensional map of the contracting Lorenz flow
#
# The map
#
# ```math
# T(x) = 1 - \alpha (1/2 - x)^s \ \text{on}\ [0, 1/2], \qquad T(x) = \alpha (x - 1/2)^s \ \text{on}\ [1/2, 1],
# ```
#
# with ``\alpha = 6`` and ``s = 3``, has derivative ``0`` at ``x = 1/2``: it is not expanding,
# so no Lasota-Yorke inequality is available and nothing below is certified. The Ulam matrix
# is assembled with interval preimages as for any `PwMap`, and the plot shows the midpoint of
# a floating-point fixed point of it.
#
#     julia --project=examples examples/2DContractingLorenz.jl

using RigorousInvariantMeasures
using IntervalArithmetic
using Plots

ContractingLorenz1D(; α, s) =
    PwMap([x -> -α * (0.5 - x)^s + 1, x -> α * (x - 0.5)^s], [0, 0.5, 1])

D = ContractingLorenz1D(; α = 6.0, s = 3.0)
B = Ulam(1024)
Q = DiscretizedOperator(B, D)

# `invariant_vector` (Arpack) does not converge on this matrix, so the fixed point is
# approached by the power iteration on the midpoint of `Q`, normalised to integral 1.

M = mid(Q).L
w = ones(length(B))
for _ in 1:500
    global w = M * w
    w ./= sum(w) / length(B)
end

plot(plot(D; title = "T", legend = false), plot(B, w; title = "fixed point of Q, n = 1024");
     layout = (1, 2), size = (800, 300))
