# # Lasota-Yorke inequalities for the variation, side by side
#
# Each map below is given to every inequality of the package for ``\mathrm{Var}(Lf) \le
# A\,\mathrm{Var}(f) + B\,\|f\|_{L^1}`` that applies to it:
#
# - `dfly(VarInterval, L1, D)`, which chooses by itself between the full-branch pair, the
#   one-branch pair, Eslami-Góra for non-full maps and `dfly_inf_der` for infinite derivatives;
# - `_dfly_eslami_gora(D)`, called directly, for maps with two or more branches not all full;
# - `dfly_inf_der(VarInterval, L1, D)`, called directly, for maps with an infinite derivative at
#   a branch end;
# - `dfly_rychlik(VarInterval, L1, D)`, after Rychlik, for each number ``m`` of pieces per branch.
#
# Where a routine throws, its message is printed. The quantity ``B/(1 - A)`` is the a priori
# bound on the variation of the invariant density, the number the error estimates use.
#
#     julia --project=examples examples/dfly_comparison.jl

using RigorousInvariantMeasures, IntervalArithmetic
using RigorousInvariantMeasures: _dfly_eslami_gora, dfly_inf_der, has_infinite_derivative_at_endpoints,
    is_full_branch, branches
import RigorousInvariantMeasures: inverse_derivative

# ## The maps
#
# The drill map at ``\Lambda = 3`` [BoyarskyGora1997](@cite), with ``1/T'`` in closed form on its two
# branches (both vanish at the square-root singularities ``x = 0`` and ``x = 1/4``), restricted to
# its invariant interval ``J = [5/4 - \sqrt{3/2}, 3/4]``; neither it nor its second iterate
# satisfies an inequality with ``A < 1``, and its fourth iterate is the one compared.

struct DrillL <: Function end
struct DrillR <: Function end
(::DrillL)(y) = y + 1 - interval(3) / 2 * sqrt(8y / 3)
(::DrillR)(z) = z + interval(1) / 2 - interval(3) / 2 * sqrt((4z - 1) / 3)
inverse_derivative(::DrillL, y) = -sqrt(2y) / (sqrt(interval(3)) - sqrt(2y))
inverse_derivative(::DrillR, z) = (r = sqrt((4z - 1) / 3); -r / (1 - r))
drill = PwMap([DrillL(), DrillR()], [interval(0), interval(1) / 4, interval(1)])
a, b = interval(5) / 4 - sqrt(interval(3) / 2), interval(3) / 4
J = rescale(drill, a, b; y_endpoints = [(DrillL()(a) - a) / (b - a) interval(0); interval(1) interval(0)])
J4 = (((J ∘ J) ∘ J) ∘ J).E

Wmap(ε) = PwMap([x -> 1 - 4x, x -> (2 + ε) * (x - 1 / 4), x -> 1 / 2 + ε / 4 - (2 + ε) * (x - 1 / 2),
                 x -> 4 * (x - 3 / 4)], [0, 1 / 4, 1 / 2, 3 / 4, 1])

maps = [
    ("Lanford, 2x + x(1-x)/2 mod 1", mod1_dynamic(x -> 2x + x * (1 - x) / 2), nothing),
    ("2x + sin(2πx)/10 mod 1", mod1_dynamic(x -> 2x + RigorousInvariantMeasures.sinpi(2x) / 10), nothing),
    ("W map, ε = 0.11", Wmap(0.11), nothing),
    ("BZ()", BZ(), nothing),
    ("Lorenz()", Lorenz(), nothing),
    ("drill, Λ = 3, T⁴ on J", J4, J),
]

# ## The table

row(c) = c isa Exception ? "throws " * replace(sprint(showerror, c), r"\s*\n\s*" => " ") :
         string("A = ", round(c.A; sigdigits = 5), ", B = ", round(c.B; sigdigits = 5),
                ", B/(1-A) = ", c.A < 1 ? round(c.B / (1 - c.A); sigdigits = 5) : "∞")
attempt(f) = try
    f()
catch e
    e
end

for (name, D, base) in maps
    println("\n", name, ": ", length(branches(D)), " branches, full: ", is_full_branch(D),
            ", infinite derivative at a branch end: ", has_infinite_derivative_at_endpoints(D))
    println("  dfly(VarInterval, L1, D)  ", row(attempt(() -> dfly(VarInterval, L1, D))))
    if !is_full_branch(D) && length(branches(D)) >= 2
        println("  Eslami-Góra               ", row(attempt(() -> _dfly_eslami_gora(D))))
    end
    if has_infinite_derivative_at_endpoints(D)
        println("  dfly_inf_der              ", row(attempt(() -> dfly_inf_der(VarInterval, L1, D))))
    end
    bs = base === nothing ? D : base
    for m in (10, 20, 40, 80)
        println("  Rychlik, m = $(lpad(m, 2))          ",
                row(attempt(() -> dfly_rychlik(VarInterval, L1, D; base = bs, pieces = (m,)))))
    end
end
