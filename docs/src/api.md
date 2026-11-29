# Library

Contractors, preimages, differentiation, trigonometric functions on intervals and the enclosed FFT, used by the rest of the package.

```@meta
CurrentModule = RigorousInvariantMeasures
```

## Contractors
These are interval contractors implemented here; in the future they may be substituted by established libraries, as [IntervalRootFinding.jl](https://github.com/JuliaIntervals/IntervalRootFinding.jl).
```@autodocs
Modules = [Base, 
            RigorousInvariantMeasures]
Pages = ["Contractors.jl"]
```

## Preimages
Optimized methods to compute preimages of ``1`` dimensional maps.

```@autodocs
Modules = [Base, 
            RigorousInvariantMeasures]
Pages = ["Preimages.jl"]
```

## Differentiation interface
```@autodocs
Modules = [Base, 
            RigorousInvariantMeasures]
Pages = ["differentiation_interface.jl"]
```

## Rigorously enclosed FFT

The transform and its error bound are `BallArithmetic.ball_fft`, the radix-2 algorithm and the
a priori bound of Brisebarre, Muller and Picot (ARITH 2023), generic in the float type. This
package converts the intervals to balls and back and divides by `N`.

```@autodocs
Modules = [Base, 
            RigorousInvariantMeasures]
Pages = ["IntervalFFTCommon.jl"]
```

## Trigonometric functions of ``\pi x``

```@autodocs
Modules = [RigorousInvariantMeasures]
Pages = ["pitrig.jl"]
```
