# # Three maps with uniform noise
#
# `plot_noisy_system` draws, for a map ``T`` with additive uniform noise discretized on the
# Ulam basis: the cloud of points ``(x, T(x) + \xi_n)``, the stationary density computed by
# the power iteration of `invariant_vector` on the noisy operator, and the eigenvalues of the
# midpoint of the discretized transfer operator. Nothing here is certified: the density is a
# floating-point fixed point and the spectrum comes from `eigen`.
#
# The kernel `UniformKernelUlamPeriodic(B, l)` averages over a window of ``2l+1`` of the ``k``
# cells, a support of width ``(2l+1)/k``.
#
#     julia --project=examples examples/noisy_visualization.jl

using RigorousInvariantMeasures
using IntervalArithmetic
using Plots

function noisy_plot(D; k = 256, l = 64)
    B = Ulam(k)
    K = UniformKernelUlamPeriodic(B, l)
    Q = DiscretizedOperator(B, D)
    w = invariant_vector(B, NoisyOperator(Q, K); iter = 100)
    return plot_noisy_system(D, K, w, mid(Q).L; n_samples = 100, n_points = 300)
end

# ## A perturbation of ``4x \bmod 1``
#
# ``T(x) = 4x + \sin(2\pi x)/10 \bmod 1``.

noisy_plot(mod1_dynamic(x -> 4x + 0.1 * RigorousInvariantMeasures.sinpi(2x); full_branch = true))

# ## The Lorenz map
#
# `Lorenz()`, with ``\theta = 109/64`` and ``\alpha = 51/64``.

noisy_plot(Lorenz())

# ## The Belousov-Zhabotinsky map
#
# `BZ()`, the three-branch model of the Belousov-Zhabotinsky reaction.

noisy_plot(BZ())
