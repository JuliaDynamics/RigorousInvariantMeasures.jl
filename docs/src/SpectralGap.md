# The spectral gap of the discretized operator

`certify_spectral_gap_discretized` certifies the spectral gap of the discretized operator
``L + e\,w`` only, in the ``L^2(dx)`` norm of the span of the basis, by a dense route or a
matrix-free one; see [A Bestiary of Banach Spaces](@ref) for the lift to the transfer operator.

```@docs
RigorousInvariantMeasures.l2_gram_factor
RigorousInvariantMeasures.GramFactor
RigorousInvariantMeasures.DenseGramFactor
RigorousInvariantMeasures.HatGramFactor
RigorousInvariantMeasures.conjugated_linop
RigorousInvariantMeasures._Stage
RigorousInvariantMeasures._composite_rounding
RigorousInvariantMeasures._operator_stage
RigorousInvariantMeasures._gram_stages
```
