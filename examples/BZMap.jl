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
