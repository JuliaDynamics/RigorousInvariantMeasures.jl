# The Ulam basis

The Ulam basis is the space of functions constant on the intervals of a partition of
``[0, 1]``; its weak norm is ``L^1`` and its strong norm is the total variation.

## The dynamic and the basis

```julia
using RigorousInvariantMeasures
D = mod1_dynamic(x -> 4x + 0.01RigorousInvariantMeasures.sinpi(8x))
B = Ulam(1024)
```

The dynamic `D` is ``f(x) = 4x + 0.01\sin(8\pi x)`` reduced modulo 1 (see
[Define a dynamic](dynamics.md)), and `B` is the Ulam basis on a partition of ``[0, 1]`` into
1024 intervals of equal length. The term ``\sin(8\pi x)`` is written as
`RigorousInvariantMeasures.sinpi(8x)` so that ``f(1) = 4`` exactly; the name is qualified
because `Base` also exports `sinpi`.

## The discretized operator

```julia
Q = DiscretizedOperator(B, D)
```

`Q` is the discretized transfer operator, a matrix of intervals; for the Ulam basis it
preserves the integral (see [`DiscretizedOperator`](@ref)).

## Norms of powers

```julia
norms = powernormbounds(B, D; Q = Q)
```

[`powernormbounds`](@ref) returns a vector with `norms[k]` an upper bound for
``\|Q^k|_{U^0}\|_{L^1}``, the ``L^1`` norm of the ``k``-th power of `Q` restricted to the
vectors of average zero.

## The approximate density and the error

```julia
w = invariant_vector(B, Q)
error = distance_from_invariant(B, D, Q, w, norms)
```

[`invariant_vector`](@ref) computes a non-rigorous approximation `w` of the fixed point of
`Q`, normalised to integral one; it is a vector of floating-point numbers, the coefficients of
the density on the 1024 intervals. [`distance_from_invariant`](@ref) returns a floating-point
number `error`, an upper bound for the ``L^1`` distance between the density with
coefficients `w` and the density of the absolutely continuous invariant measure of `D`. With
Plots loaded, `plot(B, w)` draws the density and `plot!(B, error, w)` the error (see
[Plotting and appearance](appearance.md)).

## The coarse-fine scheme

The norms of powers are the expensive step. The coarse-fine scheme computes them on a coarse
partition and carries them to a fine one with [`finepowernormbounds`](@ref)
[GalatoloEtAl2023](@cite), so that on the fine partition only the operator, its norm and the
fixed point are computed:

```julia
B_fine = Ulam(2^16)
Q_fine = DiscretizedOperator(B_fine, D)
normQ_fine = opnormbound(B_fine, weak_norm(B_fine), Q_fine)
norms_fine = finepowernormbounds(B, B_fine, D, norms; normQ_fine = normQ_fine)
w_fine = invariant_vector(B_fine, Q_fine)
error_fine = distance_from_invariant(B_fine, D, Q_fine, w_fine, norms_fine)
```

`finepowernormbounds` raises an error where the two-grid bound does not contract on the pair
of grids; its docstring says that a finer coarse grid is what changes that. The example
[The two-grid estimate on four maps](generated/two_grid.md) runs this on four maps.

## Further

- [Maps with noise](noise.md): the same steps for a map with additive noise, on the Ulam
  basis.
- [Observables and Lyapunov exponents](Observables.md).
