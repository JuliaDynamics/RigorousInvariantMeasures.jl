using LinearAlgebra

"""
    NoiseKernel

A discretized noise operator on a basis. The concrete kernels are [`UniformKernelUlam`](@ref)
and [`UlamProjectedUniformKernel`](@ref), in `UniformNoiseUlam.jl`; with a discretized
operator `Q` they form the [`NoisyOperator`](@ref) the estimates dispatch on.
"""
abstract type NoiseKernel end
# `*`, `opnormbound`, `opradius` and `nonzero_per_row` are left to the concrete kernels: a
# kernel that lacks one is a `MethodError`.
function opradius end
function nonzero_per_row end

"""
    UniformNoiseUlam(args...)

Removed. It built `DiscretizedNoiseKernelUlam`, a window of `2⌈ξk⌉` cells (an even number,
one more cell on the left of the entry than on the right) with partial weights at both ends,
which is not the operator of either kernel kept in the package. Use
[`UniformKernelUlam`](@ref) (`UniformKernelUlamPeriodic(B, l)`,
`UniformKernelUlamReflecting(B, l)`: the flat window of `2l+1` cells) or
[`UlamProjectedUniformKernel`](@ref) (`π N_ξ π` for the uniform density of width `ξ`, the
operator of Galatolo, Monge, Nisoli, Nonlinearity 33 (2020) 4237).
"""
UniformNoiseUlam(args...; kwargs...) = throw(ArgumentError(
    "UniformNoiseUlam has been removed; use UniformKernelUlamPeriodic(B, l) / " *
    "UniformKernelUlamReflecting(B, l) (flat window of 2l+1 cells) or " *
    "UlamProjectedUniformKernelPeriodic(B, ξ) / UlamProjectedUniformKernelReflecting(B, ξ) " *
    "(π N_ξ π, uniform density of width ξ)"))
