# Transfer operators at a point and matrix-free

## The transfer operator at a point and on an interval

```@meta
CurrentModule = RigorousInvariantMeasures
```

Jets of ``Lf`` at a point or uniformly on an interval, and Taylor models of ``Lf`` on an
interval (the latter in the `TaylorModels` extension: load it with `using TaylorModels`).

```@autodocs
Modules = [RigorousInvariantMeasures]
Pages = ["TransferJets.jl"]
```

## Matrix-free transfer and Koopman operators


The transfer operators ``L_k f = \sum_\tau f(\tau)|\tau'|^k`` and the Koopman operator
``f \mapsto f\circ T`` of a full-branch circle map, applied without assembling a matrix, on two
representations of a function on the circle: periodic Hermite splines given by their nodal jets,
and one Taylor model per cell of a uniform mesh (the latter in the `TaylorModels` extension: load
it with `using TaylorModels`).

### Hermite splines

```@autodocs
Modules = [RigorousInvariantMeasures]
Pages = ["HermiteSplines.jl"]
```

### Cell Taylor models

```@autodocs
Modules = [RigorousInvariantMeasures]
Pages = ["CellTaylorModels.jl"]
```
