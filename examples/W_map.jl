# # The W map
#
# A family of piecewise linear maps of `[0, 1]` with four branches, shaped like a W: the two outer
# branches are full, with slope ``\mp 4``, and the two inner ones have slope ``\pm(2 + ε)`` and
# meet at ``x = 1/2``, where the map takes the value ``1/2 + ε/4``. The inner branches are not
# full, so the Lasota-Yorke constants are those of a map with non-full branches.
#
#     julia --project=examples examples/W_map.jl

using RigorousInvariantMeasures
using IntervalArithmetic
using Plots

Wmap(ε) = PwMap([x -> 1 - 4x,
              x -> (2 + ε) * (x - 1 / 4),
              x -> 1 / 2 + ε / 4 - (2 + ε) * (x - 1 / 2),
              x -> 4 * (x - 3 / 4)],
             [0, 1 / 4, 1 / 2, 3 / 4, 1])

E1, E2 = Wmap(0.1), Wmap(0.11)
B = Ulam(1024)

# The a priori bound on the variation of the invariant density, from the Lasota-Yorke
# inequality of each map:

dfly(VarInterval, L1, E1), dfly(VarInterval, L1, E2)

#-

RigorousInvariantMeasures.invariant_measure_strong_norm_bound(B, E1),
RigorousInvariantMeasures.invariant_measure_strong_norm_bound(B, E2)

# The two discretized operators, and an upper bound for the ``L^1`` norm of the difference of
# their matrices:

Q1 = DiscretizedOperator(B, E1)
Q2 = DiscretizedOperator(B, E2)
opnormbound(B, L1, Q1.L - Q2.L)

# The certified bound for ``W(0.11)``: the norms of the powers of `Q2`, the approximate
# density and the ``L^1`` distance from the invariant density.

norms = powernormbounds(B, E2; Q = Q2)
w = invariant_vector(B, Q2)
error = distance_from_invariant(B, E2, Q2, w, norms)
@show length(norms) error

#-

p1 = plot(E2; title = "Wmap(0.11)", legend = false)
p2 = plot(B, w; title = "density, L¹ error ≤ $(round(error; sigdigits = 3))")
plot!(p2, B, error, w)
plot(p1, p2; layout = (1, 2), size = (900, 350))
