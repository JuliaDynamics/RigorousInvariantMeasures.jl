# The drill map

```@raw html
<!-- source: examples/drill_map.jl sha256: 519f324d298c35c5246a29eb69b3339b54ff3cf5b6a9fc69fc7a4f037ac96126 -->
```
!!! info "Rendered output"
    Run on nighthawk on 2026-12-01 10:14 UTC, in 559.3 s, with Julia 1.13.3, 1 Julia threads and 64 BLAS threads, at commit 7fde82b of the repository. Source: [`examples/drill_map.jl`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/blob/7fde82b1024f279453253b7a84b6be4cb8a6f295/examples/drill_map.jl), SHA-256 `519f324d298c35c5246a29eb69b3339b54ff3cf5b6a9fc69fc7a4f037ac96126`.


The map of the impacts of a rotary drill [BoyarskyGora1997; Section 13.3](@cite), after Lasota
and Rusek: with ``\alpha = \Lambda/(\Lambda - 1)`` and, for ``k = 1, \dots, [\Lambda]``,

```math
T(x) = x + \alpha\Bigl(k - \sqrt{k^2 - \tfrac{k}{\alpha}(k + 1 - 2x)}\Bigr) - k
\quad\text{on the branch where the square root of index } k \text{ is real.}
```

At ``\Lambda = 3`` (``\alpha = 3/2``) the branches are ``[0, 1/4]`` (``k = 2``) and ``[1/4, 1]``
(``k = 1``), the square roots vanish at ``0`` and ``1/4``, where ``T' = -\infty``, and
``T'(1) = 0``. Written out,

```math
T(y) = y + 1 - \tfrac32\sqrt{8y/3}\ \text{on}\ [0, 1/4], \qquad
T(z) = z + \tfrac12 - \tfrac32\sqrt{(4z - 1)/3}\ \text{on}\ [1/4, 1],
```

and ``1/T'`` has the closed forms ``-\sqrt{2y}/(\sqrt3 - \sqrt{2y})`` and ``-\sqrt w/(1 - \sqrt w)``,
``w = (4z - 1)/3``, which vanish at the singular points.

    julia --project=examples examples/drill_map.jl

````julia
using RigorousInvariantMeasures, IntervalArithmetic
import RigorousInvariantMeasures: inverse_derivative
using Plots

struct DrillL <: Function end
struct DrillR <: Function end
(::DrillL)(y) = y + 1 - interval(3) / 2 * sqrt(8y / 3)
(::DrillR)(z) = z + interval(1) / 2 - interval(3) / 2 * sqrt((4z - 1) / 3)
inverse_derivative(::DrillL, y) = -sqrt(2y) / (sqrt(interval(3)) - sqrt(2y))
inverse_derivative(::DrillR, z) = (r = sqrt((4z - 1) / 3); -r / (1 - r))
T = PwMap([DrillL(), DrillR()], [interval(0), interval(1) / 4, interval(1)])
````

````
Piecewise-defined dynamic with 2 branches
````

## The invariant interval

``T(1/4)`` is ``a = 5/4 - \sqrt{3/2}`` from the left branch and ``3/4`` from the right one, and
``T(3/4) = a``, so ``J = [a, 3/4]`` is invariant; it avoids the critical point ``x = 1``. `rescale`
conjugates the restriction of ``T`` to ``J`` to a map of ``[0, 1]``, with the images of the branch
ends that are ends of ``J`` written exactly.

````julia
a, b = interval(5) / 4 - sqrt(interval(3) / 2), interval(3) / 4
J = rescale(T, a, b; y_endpoints = [(DrillL()(a) - a) / (b - a) interval(0); interval(1) interval(0)])
````

````
Piecewise-defined dynamic with 2 branches
````

## Which iterate satisfies a Lasota-Yorke inequality

``T`` is not expanding on ``J``: ``T'(3/4) = 1 - 1/\sqrt{2/3}``. On ``T^2`` the end ``3/4`` of ``J``
hangs (its image ``T^2(3/4) = T(a)`` is inside ``J``) and ``1/|(T^2)'(3/4)|`` is counted twice.
`dfly_rychlik` [BoyarskyGora1997; Lemma 5.4.3](@cite) needs only ``1/|T'|`` and its variation,
with the closed forms above, so the infinite derivatives do no harm; it gives ``A < 1`` first for
``T^4``.

````julia
dT(x) = sup(x) <= 0.25 ? -1 / inverse_derivative(DrillL(), x) : -1 / inverse_derivative(DrillR(), x)
println("T'(3/4) ∈ ", -dT(b))
println("(T²)'(3/4) ∈ ", dT(DrillR()(b)) * dT(b))

J2 = (J ∘ J).E
J4 = ((J2 ∘ J) ∘ J).E
for (name, D) in (("T", J), ("T²", J2), ("T⁴", J4))
    r = try
        dfly_rychlik(VarInterval, L1, D; base = J)
    catch e
        sprint(showerror, e)
    end
    println(name, ": ", r)
end
c4 = dfly_rychlik(VarInterval, L1, J4; base = J)
````

````
DFLYCoefficients(RigorousInvariantMeasures.VarInterval <- RigorousInvariantMeasures.L1: A = 0.9023031501603022, B = 141.16672431436243)
````

## The invariant density on ``J``

The Ulam discretization is assembled for the transfer operator ``L_{T^4}`` of ``T^4``: as a composed
dynamic, ``T^4`` is discretized with the preimages of ``T`` taken four times, which avoids the
square-root singularities that stop the preimages of the composed branches. The pair above is a
one-step inequality for ``L_{T^4}``, so the error bound of [GalatoloEtAl2023; Theorem 3.4](@cite)
applies to ``L_{T^4}`` as to any operator: with ``\mathrm{Var}(u) \le B/(1 - A)``
[GalatoloEtAl2023; Corollary 2.6](@cite), the projection error of the Ulam basis and the norms of
the powers of its discretization.

````julia
T4 = ((J ∘ J) ∘ J) ∘ J
B = Ulam(2^16)
Q = DiscretizedOperator(B, T4)
norms = powernormbounds(B, T4; Q = Q)
w = invariant_vector(B, Q)
err = distance_from_invariant(B, T4, Q, w, norms; dfly_coefficients = c4)
println("Var(u) ≤ ", c4.B / (1 - c4.A), ";  L¹ error of the computed density ≤ ", err)
````

````
Var(u) ≤ 1444.9465315001505;  L¹ error of the computed density ≤ 0.26905508623549773

````

## Why the density certified is the one of ``T``

The bound above is for the fixed point of ``L_{T^4}``; four steps show that it is the invariant
density ``h`` of ``T``.

1. The method of [GalatoloEtAl2015; Theorem 2](@cite) (`convergencerateabstract`), fed with the pair
   of ``T^4`` and the norms of the powers of its discretization, gives
   ``\|L_{T^4}^n f\|_{L^1} \le c_n\,\|f\|_{BV}`` for every ``f`` of bounded variation on ``J`` with
   ``\int f = 0``, where ``c_n`` is printed below and is ``< 1`` at the printed ``n``. So
   ``L_{T^4}`` has at most one fixed probability density of bounded variation on ``J``: the
   difference of two would be such an ``f`` with ``L_{T^4}^n f = f``.
2. ``h`` is that fixed point; ``L_T h \ge 0``, ``\int L_T h = 1`` and
   ``L_{T^4}L_T h = L_T L_{T^4} h = L_T h``.
3. ``L_T h`` has bounded variation: the inequality of `dfly_rychlik` holds for ``T`` itself with a
   constant ``A_1 \ge 1``, ``\mathrm{Var}(L_T f) \le A_1\mathrm{Var}(f) + B_1\|f\|_{L^1}``, with ``A_1``
   and ``B_1`` printed below.
4. So ``L_T h`` is a fixed probability density of ``L_{T^4}`` of bounded variation, and by 1 it is
   ``h``: the density certified is ``T``-invariant.

The same certificate excludes any cyclic behaviour of ``T`` in ``BV(J)``. Since
``c_n \to 0`` (the bound of [GalatoloEtAl2015; Theorem 2](@cite) decays geometrically),
no ``v \ne 0`` of bounded variation with ``\int v = 0`` has ``L_{T^4}v = \mu v`` with ``|\mu| = 1``:
``\|v\|_{L^1} = \|L_{T^4}^n v\|_{L^1} \le c_n\|v\|_{BV} \to 0``. If ``L_T v = \lambda v`` with
``|\lambda| = 1``, ``\lambda \ne 1`` and ``v`` of bounded variation, then ``\int v = \lambda\int v``
gives ``\int v = 0``, and ``L_{T^4}v = \lambda^4 v`` with ``|\lambda^4| = 1``, which was just
excluded, whatever the order of ``\lambda``.

Step 1 is what needs the certified contraction on all of ``J``: for a map made of two copies of
the doubling map that exchanges the two halves of the interval, the second iterate has two
invariant densities, one on each half, and neither is invariant for the map.

````julia
ext = RigorousInvariantMeasures.refine_norms_of_powers(norms, 3000)
contraction, _ = RigorousInvariantMeasures.convergencerateabstract(B, T4, ext; dfly_coefficients = c4)
n = findfirst(<(1), contraction)
println("c_n = ", contraction[n], " at n = ", n, ";  c_500 = ", contraction[500], ",  c_1000 = ", contraction[1000])
A1, B1 = minimum(RigorousInvariantMeasures._rychlik_pairs(J; pieces = (10, 20, 40, 80, 160)))
println("Var(L_T f) ≤ ", A1, " Var(f) + ", B1, " ‖f‖_{L¹}")
````

````
c_n = 0.7007451033016738 at n = 119;  c_500 = 8.323495888593426e-16,  c_1000 = 1.9786104469263485e-35
Var(L_T f) ≤ 4.603312987503611 Var(f) + 79.36651512208104 ‖f‖_{L¹}

````

````julia
plot(B, w; title = "density on J (rescaled), L¹ error ≤ $(round(err; sigdigits = 3))", legend = false)
````
![](drill_map-11.png)

