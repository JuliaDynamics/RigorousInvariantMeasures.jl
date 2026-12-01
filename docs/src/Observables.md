# Observables

Observables projected on a basis, and their rigorous integration against a computed
invariant density: `integrateobservable(B, ϕ, w, error)` encloses the integral of the
discretized observable `ϕ` against the density, from the computed density `w` and the bound
`error` that [`distance_from_invariant`](@ref) returns for it, as in the example below.
The Lyapunov exponent ``\int \log|T'|\,f\,dx`` is the case ``ϕ = \log|T'|``, projected on the
Ulam basis by `discretizationlogder` of the TaylorModels extension; see the example
[The Lyapunov exponent of the Lanford map](generated/lyapunov_lanford.md).

```@autodocs
Modules = [Base, 
            RigorousInvariantMeasures]
Pages = ["Observables.jl"]
```