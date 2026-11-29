# Computing norms of powers

One of the main tools in our computer aided proofs is an estimate, in the weak norm, of the
distance between the invariant density ``f`` of the transfer operator ``L`` and the
invariant density ``f_\delta`` of the discretized operator ``L_\delta``. In one norm, with
``\|L_\delta^N|_{U_0}\| \leq 1/2`` and ``\|L_\delta^i\| \leq C_i``, Theorem 3.1 of
[GalatoloNisoli2014](@cite) gives ``\|f_\delta - f\| \leq 2\|L_\delta f - L f\| \sum_{i<N} C_i``.
The form used here has a weak and a strong norm.
Denote by ``U_0`` the space of functions of average zero. Since ``L`` and ``L_\delta`` preserve
the integral, ``f - f_\delta`` and ``(L - L_\delta) f`` are in ``U_0``, and
``(I - L_\delta)(f - f_\delta) = (L - L_\delta) f``; hence

```math
\|f - f_\delta\|_w \leq \Big(\sum_{i=0}^{\infty} \|L_\delta^i|_{U_0}\|_w\Big)\, \|L - L_\delta\|_{s\to w}\, \|f\|_s .
```

The routines on this page compute upper bounds on ``\|L_\delta^i|_{U_0}\|_w`` for
``i = 1, \ldots, n``; the infinite sum is then bounded from these by
[`infinite_sum_norms`](@ref RigorousInvariantMeasures.infinite_sum_norms), which sums the
geometric tail from the last bound and requires it to be smaller than ``1``.

```@autodocs
Modules = [Base, 
            RigorousInvariantMeasures]
Pages = ["NormsOfPowers.jl"]
```

The methods for systems with noise are the following
```@autodocs
Modules = [Base, 
            RigorousInvariantMeasures]
Pages = ["NormsOfPowersNoise.jl"]
```

## Convergence rates of the abstract operator

```@autodocs
Modules = [Base, 
            RigorousInvariantMeasures]
Pages = ["ConvergenceRatesOriginal.jl"]
```

## Spectral certification

Certified spectral bounds for the discretized operator, and the coarse-fine
resolvent estimates built on top of them.

```@autodocs
Modules = [Base, 
            RigorousInvariantMeasures]
Pages = ["SpectralCertification.jl"]
```