# Background

By the Birkhoff Ergodic Theorem, if a dynamical system ``T`` admits an ergodic invariant
measure ``\mu``, then for ``\mu``-almost every point ``x`` the frequency of the visits of
the orbit of ``x`` to a set ``E`` is the measure of ``E`` with respect to ``\mu``.
Therefore, approximating invariant measures with a large basin is a way to investigate the
statistical properties of the dynamical system ``T`` (see M. Viana and K. Oliveira,
*Foundations of Ergodic Theory*, Cambridge University Press, 2016).

The existence of absolutely continuous invariant measures for one-dimensional maps is a
delicate topic; with this package we present approximation schemes for the invariant
measures of systems that satisfy a Lasota-Yorke inequality [LasotaYorke1973](@cite),
through a coarse-fine scheme and a posteriori estimates on the mixing time
[GalatoloEtAl2023](@cite): the mixing time is estimated by our algorithm and we do not need
an a priori estimate, which is usually difficult to obtain.

The Ulam approximation scheme works under relatively weak hypotheses on the dynamics and was
used in [GalatoloNisoli2016](@cite) to approximate the invariant measure of the
one-dimensional geometric Lorenz map.

The package also implements the Ulam scheme for systems with additive uniform noise, as the
one used in [GalatoloEtAl2020](@cite); see [Noise kernel and noise-specialized
estimates](@ref).
