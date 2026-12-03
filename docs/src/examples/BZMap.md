# The Belousov-Zhabotinsky map

```@raw html
<!-- source: examples/BZMap.jl sha256: cc0774c2938032b973f325948cae1f37401127697fcd72e98db5200db24f2f59 -->
```
!!! info "Rendered output"
    Run on nighthawk on 2026-12-01 10:33 UTC, in 3.3 s, with Julia 1.13.3, 1 Julia threads and 64 BLAS threads, at commit 7fde82b of the repository. Source: [`examples/BZMap.jl`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/blob/7fde82b1024f279453253b7a84b6be4cb8a6f295/examples/BZMap.jl), SHA-256 `cc0774c2938032b973f325948cae1f37401127697fcd72e98db5200db24f2f59`.


`BZ()` is the three-branch model of the Belousov-Zhabotinsky reaction, built from interval
enclosures of its constants (see its docstring). This example assembles its Ulam matrix on
1024 cells, which needs the interval preimages of the partition under each branch, and
draws the map.

    julia --project=examples examples/BZMap.jl

````julia
using RigorousInvariantMeasures
using IntervalArithmetic
using Plots

D = BZ()
B = Ulam(2^10)
t = @elapsed Q = DiscretizedOperator(B, D)
println("Ulam matrix of BZ() on $(length(B)) cells assembled in $(round(t; digits = 2)) s")

plot(D; title = "BZ()", legend = false)
````
![](BZMap-2.svg)

## The constants of the map

The constants ``A``, ``C`` and ``B`` of `BZ()` are recomputed by
`RigorousInvariantMeasures.bz_constants`, in interval arithmetic in `BigFloat`, with TaylorSeries
for the derivatives:

- ``A`` makes the left branch flat at ``x = 3/10``, where the right branch is flat
  (``\frac{d}{dx}\,10x e^{-10x/3} = 0`` there): with ``u = 3/10 - 1/8 = 7/40``,
  ``A = u^{-2/3}/3 - u^{1/3}``;
- ``C`` makes the map continuous at ``3/10``: ``C = (A + u^{1/3}) e^{-3/10} / (3/e)^{19}``;
- ``B`` makes the orbit of the critical point ``3/10`` land, after five steps, on a fixed point:
  the unknowns ``(b, x_1, …, x_5)`` solve ``x_1 = T_b(3/10)``, ``x_{i+1} = T_b(x_i)``,
  ``T_b(x_5) = x_5``, and the Krawczyk operator on a box of radius ``10^{-50}`` around an
  approximate solution, if it maps the box into its interior, proves that the box holds exactly
  one solution.

````julia
r = RigorousInvariantMeasures.bz_constants()
s = RigorousInvariantMeasures.bz_constants_stored()
println("Krawczyk: K ⊂ interior of the box: ", r.certified)
setprecision(BigFloat, 256) do
    for (name, x) in (("A", r.A), ("C", r.C), ("b", r.b))
        println(name, " ∈ [", inf(x), ",\n      ", sup(x), "]")
    end
end
println("the B of BZ() contains b: ", issubset_interval(r.b, s.B))
````

````
[ Info: Fast multiplication is only supported for `Union{Float16,Float32,Float64}`, using the slow version
[ Info: Fast multiplication is only supported for `Union{Float16,Float32,Float64}`, using the slow version
[ Info: Fast multiplication is only supported for `Union{Float16,Float32,Float64}`, using the slow version
Krawczyk: K ⊂ interior of the box: true
A ∈ [0.5060735690368223513195993710530479569801417368282037493809901142182256388277168,
      0.506073569036822351319599371053047956980141736828203749380990114218225638827829]
C ∈ [0.1212056927389751117446668481506205697824972121279383719364047616930021043616184,
      0.1212056927389751117446668481506205697824972121279383719364047616930021043617015]
b ∈ [0.02328852830307032054478158044023918735669943648088852646123182739831022528181368,
      0.0232885283030703205447815804402391873566994364808885264612318273983102252818825]
the B of BZ() contains b: true

````

