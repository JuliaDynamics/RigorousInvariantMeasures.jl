# # The Belousov-Zhabotinsky map
#
# `BZ()` is the three-branch model of the Belousov-Zhabotinsky reaction, built from interval
# enclosures of its constants (see its docstring). This example assembles its Ulam matrix on
# 1024 cells, which needs the interval preimages of the partition under each branch, and
# draws the map.
#
#     julia --project=examples examples/BZMap.jl

using RigorousInvariantMeasures
using IntervalArithmetic
using Plots

D = BZ()
B = Ulam(2^10)
t = @elapsed Q = DiscretizedOperator(B, D)
println("Ulam matrix of BZ() on $(length(B)) cells assembled in $(round(t; digits = 2)) s")

plot(D; title = "BZ()", legend = false)

# ## The constants of the map
#
# The constants ``A``, ``C`` and ``B`` of `BZ()` are recomputed by
# `RigorousInvariantMeasures.bz_constants`, in interval arithmetic in `BigFloat`, with TaylorSeries
# for the derivatives:
#
# - ``A`` makes the left branch flat at ``x = 3/10``, where the right branch is flat
#   (``\frac{d}{dx}\,10x e^{-10x/3} = 0`` there): with ``u = 3/10 - 1/8 = 7/40``,
#   ``A = u^{-2/3}/3 - u^{1/3}``;
# - ``C`` makes the map continuous at ``3/10``: ``C = (A + u^{1/3}) e^{-3/10} / (3/e)^{19}``;
# - ``B`` makes the orbit of the critical point ``3/10`` land, after five steps, on a fixed point:
#   the unknowns ``(b, x_1, …, x_5)`` solve ``x_1 = T_b(3/10)``, ``x_{i+1} = T_b(x_i)``,
#   ``T_b(x_5) = x_5``, and the Krawczyk operator on a box of radius ``10^{-50}`` around an
#   approximate solution, if it maps the box into its interior, proves that the box holds exactly
#   one solution.

r = RigorousInvariantMeasures.bz_constants()
s = RigorousInvariantMeasures.bz_constants_stored()
println("Krawczyk: K ⊂ interior of the box: ", r.certified)
setprecision(BigFloat, 256) do
    for (name, x) in (("A", r.A), ("C", r.C), ("b", r.b))
        println(name, " ∈ [", inf(x), ",\n      ", sup(x), "]")
    end
end
println("the B of BZ() contains b: ", issubset_interval(r.b, s.B))
