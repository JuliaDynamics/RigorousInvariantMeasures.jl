# The Fourier scheme in W^{k,1}

```@meta
CurrentModule = RigorousInvariantMeasures
```

Strong space ``W^{k,1}`` with the seminorm ``V(f) = \|f^{(k)}\|_{L^1}``, weak space ``W^{k-1,2}`` with
``\|f\|_w^2 = \sum_{r<k}w_r\|f^{(r)}\|_{L^2}^2``, the Fourier Galerkin matrix in the
``\|\cdot\|_w``-orthonormal basis, and the strong resolvent at 1 on the mean-zero functions.

## The weighted operators and their constants

```@autodocs
Modules = [RigorousInvariantMeasures]
Pages = ["WeightedOperators.jl"]
```

## The Fourier scheme

```@autodocs
Modules = [RigorousInvariantMeasures]
Pages = ["SobolevFourier.jl"]
```

## Exact Galerkin matrices

In the `ArbNumerics` extension: load it with `using ArbNumerics`.

```@autodocs
Modules = [RigorousInvariantMeasures]
Pages = ["FourierGalerkin.jl"]
```
