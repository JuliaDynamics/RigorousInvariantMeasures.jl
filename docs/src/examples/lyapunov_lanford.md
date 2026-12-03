# The Lyapunov exponent of the Lanford map

```@raw html
<!-- source: examples/lyapunov_lanford.jl sha256: 24fa95244bb5ceded9701b416066fbc2cd2250b5f05895f328108d79a3e84a88 -->
```
!!! info "Rendered output"
    Run on nighthawk on 2026-12-01 10:13 UTC, in 3.4 s, with Julia 1.13.3, 1 Julia threads and 64 BLAS threads, at commit 7fde82b of the repository. Source: [`examples/lyapunov_lanford.jl`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/blob/7fde82b1024f279453253b7a84b6be4cb8a6f295/examples/lyapunov_lanford.jl), SHA-256 `24fa95244bb5ceded9701b416066fbc2cd2250b5f05895f328108d79a3e84a88`.


For the Lanford map ``T(x) = 2x + x(1-x)/2 \bmod 1`` the Lyapunov exponent is
``\int \log|T'|\, d\mu``, ``\mu`` the absolutely continuous invariant measure. The density is
approximated on a fine Ulam partition with a certified ``L^1`` error, the observable
``\log|T'|`` is projected on the same partition with a certified error
(`discretizationlogder`, in the TaylorModels extension), and `integrateobservable` encloses
the integral.

[GalatoloEtAl2023](@cite) obtain an enclosure of diameter about ``10^{-5}`` with ``2^{11}``
and ``2^{25}`` cells; the sizes here are smaller, and the enclosure wider.

    julia --project=examples examples/lyapunov_lanford.jl

````julia
using RigorousInvariantMeasures
using IntervalArithmetic
using TaylorModels
const TMExt = Base.get_extension(RigorousInvariantMeasures, :TaylorModelsExt)

D = mod1_dynamic(x -> 2 * x + 0.5 * x * (1 - x))

B = Ulam(2^10)
Q = DiscretizedOperator(B, D)
norms = powernormbounds(B, D; Q = Q)

B_fine = Ulam(2^16)
Q_fine = DiscretizedOperator(B_fine, D)
norms_fine = finepowernormbounds(B, B_fine, D, norms;
                                 normQ_fine = opnormbound(B_fine, weak_norm(B_fine), Q_fine))
w_fine = invariant_vector(B_fine, Q_fine)
error_fine = distance_from_invariant(B_fine, D, Q_fine, w_fine, norms_fine)

ϕ = TMExt.discretizationlogder(B_fine, D; degree = 3)
lyap = integrateobservable(B_fine, ϕ, w_fine, error_fine)
println("L¹ error of the density ≤ $error_fine")
println("Lyapunov exponent ∈ $lyap, diameter $(diam(lyap))")
````

````
L¹ error of the density ≤ 0.001505145248300234
Lyapunov exponent ∈ [0.656282, 0.659041], diameter 0.002758301286002074

````

