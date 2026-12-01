# Maps with noise

For a map ``T`` with additive uniform noise, the discretized operator is the transfer operator
``Q`` of ``T`` followed by a noise kernel ``K`` on the same Ulam basis. Two kernels are
available, each with a periodic (circle) and a reflecting (interval) boundary condition:

- [`UniformKernelUlam`](@ref), the flat window of ``2l+1`` cells:
  `UniformKernelUlamPeriodic(B, l)`, `UniformKernelUlamReflecting(B, l)`;
- [`UlamProjectedUniformKernel`](@ref), the operator ``\pi N_\xi \pi`` for the uniform
  density of width ``\xi`` of [GalatoloEtAl2020](@cite):
  `UlamProjectedUniformKernelPeriodic(B, ξ)`, `UlamProjectedUniformKernelReflecting(B, ξ)`,
  with `ξ` given as a rational such as `33//512`.

The pair forms a [`NoisyOperator`](@ref), on which [`powernormbounds`](@ref),
[`finepowernormbounds`](@ref), [`invariant_vector`](@ref), `residualbound` and
[`distance_from_invariant`](@ref) dispatch:

```julia
using RigorousInvariantMeasures
D = mod1_dynamic(x -> 4x + RigorousInvariantMeasures.sinpi(8x) / 100)
B = Ulam(512)
K = UlamProjectedUniformKernelReflecting(B, 33 // 512)
QK = NoisyOperator(DiscretizedOperator(B, D), K)
norms = powernormbounds(B, QK)
w = invariant_vector(B, QK; iter = 30)
distance_from_invariant(B, QK, w, norms)
```

`distance_from_invariant` bounds the ``L^1`` distance between `w` and the stationary density
of `QK`. For the projected kernel with the reflecting boundary condition,
[`noise_error_aposteriori`](@ref) gives a second bound, which uses the computed density; the
example [A noisy map: the generic bound and the a posteriori bound](generated/noisy_system_finer_estimate.md)
computes both.

The names `powernormboundsnoise`, `finepowernormboundsnoise`, `invariant_vector_noise` and
`distance_from_invariant_noise` are deprecated and forward to the methods above. The
functions are documented in the reference page [Noise](NoiseKernel.md).
