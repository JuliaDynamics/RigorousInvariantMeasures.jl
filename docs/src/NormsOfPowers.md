# Norms of powers

Upper bounds on the norms of the powers of the discretized operator on the space of average
zero; see [Background](background.md) for how they enter the error bound.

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

The spectral gap of the discretized operator (`certify_spectral_gap_discretized` is documented
with the Chebyshev basis):

```@autodocs
Modules = [Base, 
            RigorousInvariantMeasures]
Pages = ["SpectralGap.jl"]
```
