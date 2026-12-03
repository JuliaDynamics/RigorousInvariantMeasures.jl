# Lasota-Yorke inequalities for the variation, side by side

```@raw html
<!-- source: examples/dfly_comparison.jl sha256: f8f762c6fa78008f6a530d11ee3535281c899bebcfaa44b28c59ada244ee8546 -->
```
!!! info "Rendered output"
    Run on nighthawk on 2026-12-01 10:13 UTC, in 62.4 s, with Julia 1.13.3, 1 Julia threads and 64 BLAS threads, at commit 7fde82b of the repository. Source: [`examples/dfly_comparison.jl`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/blob/7fde82b1024f279453253b7a84b6be4cb8a6f295/examples/dfly_comparison.jl), SHA-256 `f8f762c6fa78008f6a530d11ee3535281c899bebcfaa44b28c59ada244ee8546`.


Each map below is given to every inequality of the package for ``\mathrm{Var}(Lf) \le
A\,\mathrm{Var}(f) + B\,\|f\|_{L^1}`` that applies to it:

- `dfly(VarInterval, L1, D)`, which chooses by itself between the full-branch pair, the
  one-branch pair, Eslami-Góra for non-full maps and `dfly_inf_der` for infinite derivatives;
- `_dfly_eslami_gora(D)`, called directly, for maps with two or more branches not all full;
- `dfly_inf_der(VarInterval, L1, D)`, called directly, for maps with an infinite derivative at
  a branch end;
- `dfly_rychlik(VarInterval, L1, D)`, after Rychlik, for each number ``m`` of pieces per branch.

Where a routine throws, its message is printed. The quantity ``B/(1 - A)`` is the a priori
bound on the variation of the invariant density, the number the error estimates use.

    julia --project=examples examples/dfly_comparison.jl

````julia
using RigorousInvariantMeasures, IntervalArithmetic
using RigorousInvariantMeasures: _dfly_eslami_gora, dfly_inf_der, has_infinite_derivative_at_endpoints,
    is_full_branch, branches
import RigorousInvariantMeasures: inverse_derivative
````

## The maps

The drill map at ``\Lambda = 3`` [BoyarskyGora1997](@cite), with ``1/T'`` in closed form on its two
branches (both vanish at the square-root singularities ``x = 0`` and ``x = 1/4``), restricted to
its invariant interval ``J = [5/4 - \sqrt{3/2}, 3/4]``; neither it nor its second iterate
satisfies an inequality with ``A < 1``, and its fourth iterate is the one compared.

````julia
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
````

````
6-element Vector{Tuple{String, RigorousInvariantMeasures.PwMap{RigorousInvariantMeasures.OnInterval}, Any}}:
 ("Lanford, 2x + x(1-x)/2 mod 1", Piecewise-defined dynamic with 2 branches, nothing)
 ("2x + sin(2πx)/10 mod 1", Piecewise-defined dynamic with 2 branches, nothing)
 ("W map, ε = 0.11", Piecewise-defined dynamic with 4 branches, nothing)
 ("BZ()", Piecewise-defined dynamic with 3 branches, nothing)
 ("Lorenz()", Piecewise-defined dynamic with 2 branches, nothing)
 ("drill, Λ = 3, T⁴ on J", Piecewise-defined dynamic with 16 branches, Piecewise-defined dynamic with 2 branches)
````

## The table

````julia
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
````

````

Lanford, 2x + x(1-x)/2 mod 1: 2 branches, full: true, infinite derivative at a branch end: false
  dfly(VarInterval, L1, D)  A = 0.66667, B = 0.44444, B/(1-A) = 1.3333
  Rychlik, m = 10          A = 0.69072, B = 0.42841, B/(1-A) = 1.3852
  Rychlik, m = 20          A = 0.67892, B = 0.43628, B/(1-A) = 1.3588
  Rychlik, m = 40          A = 0.67285, B = 0.44032, B/(1-A) = 1.3459
  Rychlik, m = 80          A = 0.66977, B = 0.44237, B/(1-A) = 1.3396

2x + sin(2πx)/10 mod 1: 2 branches, full: true, infinite derivative at a branch end: false
  dfly(VarInterval, L1, D)  A = 0.72903, B = 1.2096, B/(1-A) = 4.464
  Rychlik, m = 10          A = 0.79387, B = 1.1896, B/(1-A) = 5.7712
  Rychlik, m = 20          A = 0.7591, B = 1.2026, B/(1-A) = 4.9919
  Rychlik, m = 40          A = 0.74408, B = 1.2038, B/(1-A) = 4.7039
  Rychlik, m = 80          A = 0.73656, B = 1.2047, B/(1-A) = 4.5729

W map, ε = 0.11: 4 branches, full: false, infinite derivative at a branch end: false
  dfly(VarInterval, L1, D)  A = 0.94787, B = 3.7915, B/(1-A) = 72.727
  Eslami-Góra               A = 0.94787, B = 3.7915, B/(1-A) = 72.727
  Rychlik, m = 10          throws DomainError with (10,): the Rychlik constant A is not below 1 for any number of pieces; try an iterate
  Rychlik, m = 20          throws DomainError with (20,): the Rychlik constant A is not below 1 for any number of pieces; try an iterate
  Rychlik, m = 40          throws DomainError with (40,): the Rychlik constant A is not below 1 for any number of pieces; try an iterate
  Rychlik, m = 80          throws DomainError with (80,): the Rychlik constant A is not below 1 for any number of pieces; try an iterate

BZ(): 3 branches, full: false, infinite derivative at a branch end: true
  dfly(VarInterval, L1, D)  A = Inf, B = Inf, B/(1-A) = ∞
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
  Eslami-Góra               throws DomainError with NaN: a branch is not expanding: no DFLY inequality
  dfly_inf_der              A = Inf, B = Inf, B/(1-A) = ∞
  Rychlik, m = 10          throws DomainError with [0.125, 0.125]: 1/T' cannot be evaluated at a branch end (the default inverse_derivative differentiates the branch, which fails where T' is infinite); define inverse_derivative for the branch in closed form
  Rychlik, m = 20          throws DomainError with [0.125, 0.125]: 1/T' cannot be evaluated at a branch end (the default inverse_derivative differentiates the branch, which fails where T' is infinite); define inverse_derivative for the branch in closed form
  Rychlik, m = 40          throws DomainError with [0.125, 0.125]: 1/T' cannot be evaluated at a branch end (the default inverse_derivative differentiates the branch, which fails where T' is infinite); define inverse_derivative for the branch in closed form
  Rychlik, m = 80          throws DomainError with [0.125, 0.125]: 1/T' cannot be evaluated at a branch end (the default inverse_derivative differentiates the branch, which fails where T' is infinite); define inverse_derivative for the branch in closed form

Lorenz(): 2 branches, full: false, infinite derivative at a branch end: true
  dfly(VarInterval, L1, D)  A = Inf, B = Inf, B/(1-A) = ∞
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
  Eslami-Góra               throws DomainError with NaN: a branch is not expanding: no DFLY inequality
  dfly_inf_der              A = Inf, B = Inf, B/(1-A) = ∞
  Rychlik, m = 10          throws DomainError with [0.5, 0.5]: 1/T' cannot be evaluated at a branch end (the default inverse_derivative differentiates the branch, which fails where T' is infinite); define inverse_derivative for the branch in closed form
  Rychlik, m = 20          throws DomainError with [0.5, 0.5]: 1/T' cannot be evaluated at a branch end (the default inverse_derivative differentiates the branch, which fails where T' is infinite); define inverse_derivative for the branch in closed form
  Rychlik, m = 40          throws DomainError with [0.5, 0.5]: 1/T' cannot be evaluated at a branch end (the default inverse_derivative differentiates the branch, which fails where T' is infinite); define inverse_derivative for the branch in closed form
  Rychlik, m = 80          throws DomainError with [0.5, 0.5]: 1/T' cannot be evaluated at a branch end (the default inverse_derivative differentiates the branch, which fails where T' is infinite); define inverse_derivative for the branch in closed form

drill, Λ = 3, T⁴ on J: 16 branches, full: false, infinite derivative at a branch end: true
  dfly(VarInterval, L1, D)  A = Inf, B = Inf, B/(1-A) = ∞
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
┌ Warning: ill-formed interval [a, b] with a = Inf, b = Inf and decoration d = com. NaI is returned
└ @ IntervalArithmetic ~/.julia/packages/IntervalArithmetic/s1hSL/src/intervals/construction.jl:462
  Eslami-Góra               throws DomainError with NaN: a branch is not expanding: no DFLY inequality
  dfly_inf_der              A = Inf, B = Inf, B/(1-A) = ∞
  Rychlik, m = 10          throws DomainError with (10,): the Rychlik constant A is not below 1 for any number of pieces; try an iterate
  Rychlik, m = 20          A = 0.9667, B = 75.978, B/(1-A) = 2281.5
  Rychlik, m = 40          A = 0.9023, B = 141.17, B/(1-A) = 1444.9
  Rychlik, m = 80          A = 0.87134, B = 271.75, B/(1-A) = 2112.2

````

