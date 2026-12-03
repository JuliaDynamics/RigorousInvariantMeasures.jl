<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/logo-dark.svg">
  <img alt="RigorousInvariantMeasures.jl logo" src="docs/src/assets/logo.svg" width="200">
</picture>

# RigorousInvariantMeasures

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://juliadynamics.github.io/RigorousInvariantMeasures.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://juliadynamics.github.io/RigorousInvariantMeasures.jl/dev/)
[![Build Status](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaDynamics/RigorousInvariantMeasures.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaDynamics/RigorousInvariantMeasures.jl)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24764929.svg)](https://doi.org/10.5281/zenodo.24764929)

This package provides methods for the rigorous approximation of absolutely continuous invariant measures of one-dimensional dynamical systems,
using the results in [[2]](#2) and the subsequent [[1]](#1).

## Mathematical background
By the Birkhoff Ergodic Theorem, if a dynamical system T admits an ergodic invariant measure μ, then for μ-almost every point x the frequency of the visits of the orbit of x to a set E is the measure of E with respect to μ.

Therefore, approximating invariant measures with a large basin is a way to investigate the statistical properties of the dynamical system T [[5]](#5).

The existence of absolutely continuous invariant measures for one-dimensional maps is a delicate topic; with this package we present approximation schemes for the invariant measures of systems that satisfy a Lasota-Yorke inequality, through a coarse-fine scheme and a posteriori estimates on the mixing time: the mixing time is estimated by our algorithm and we do not need an a priori estimate, which is usually difficult to obtain.

The Ulam approximation scheme works under relatively weak hypotheses on the dynamics and was used in [[4]](#4) to approximate the invariant measure of the one-dimensional geometric Lorenz map.

The package also implements the Ulam scheme for systems with additive uniform noise, as the one used in [[2]](#2): see `UniformKernelUlamPeriodic`, `UniformKernelUlamReflecting`, `UlamProjectedUniformKernel` and `NoisyOperator`, on which `powernormbounds` and `distance_from_invariant` dispatch.

## Basic Usage
Examples of usage are in the directory [`examples`](examples); [`examples/README.md`](examples/README.md) says how to run them.

```julia
using RigorousInvariantMeasures
D = mod1_dynamic(x -> 4x + 0.01RigorousInvariantMeasures.sinpi(8x))
B = Ulam(1024)
Q = DiscretizedOperator(B, D)
```

The code snippet above defines a dynamic obtained by reducing f(x) = 4x+0.01 sin(8πx) modulo 1, a basis B associated to the Ulam discretization on a partition of 1024 homogeneous intervals, and computes the discretized operator Q, a Markov chain whose entries are P[T(x)∈ Iᵢ | x ∈ Iⱼ].

Note the use of `RigorousInvariantMeasures.sinpi(8x)` rather than `sin(8π*x)`: on an interval, `sinpi(8x)` at x = 1 is exactly 0, so that f(1) == 4 exactly, while `sin(8*interval(π)*x)` at x = 1 is an interval of width about 3.6e-15. The name must be qualified, since both `Base` and this package export `sinpi`.

```julia
norms = powernormbounds(B, D; Q=Q)
```

This function computes upper bounds for the L¹ norm of Q^k, for k = 1,2,...,k_max (up to a sufficiently large number of powers to observe decay), when restricted to the space U of average-0 vectors. This gives us the a posteriori estimate for the mixing time of the Markov chain and is used in our rigorous estimate.

```julia
w = invariant_vector(B, Q)
distance_from_invariant(B, D, Q, w, norms)
```
This computes a (non-rigorous) approximation `w` of the invariant measure of D; then `distance_from_invariant` computes an upper bound for the L¹ distance between w and the density of the absolutely continuous invariant measure of the system.

The examples show how to use the coarse-fine scheme to obtain better L¹ bounds and reduce the computational time.

## References
<a id="1">[1]</a> Galatolo S., Monge M., Nisoli I., Poloni F. A general framework for the rigorous computation of invariant densities and the coarse-fine strategy
Chaos, Solitons & Fractals 170, 113329 (2023), https://doi.org/10.1016/j.chaos.2023.113329 (preprint arXiv:2212.05017)

<a id="2">[2]</a>
Galatolo S., Monge M., Nisoli I., Existence of noise induced order, a computer aided proof Nonlinearity 33 (9), 4237 (2020)

<a id="3">[3]</a>
Galatolo S., Nisoli I., An elementary approach to rigorous approximation of invariant
measures SIAM J. Appl Dyn Sys.13 pp. 958-985 (2014)

<a id="4">[4]</a> Galatolo S., Nisoli I. Rigorous computation of invariant measures and fractal dimension for maps with contracting fibers: 2D Lorenz-like maps  
Ergodic Theory and Dynamical Systems 36 (6), 1865-1891 (2016)

<a id="5">[5]</a> Viana M., Oliveira K. Foundations of Ergodic Theory
Cambridge Studies in Advanced Mathematics, Cambridge University Press 2016, https://doi.org/10.1017/CBO9781316422601
