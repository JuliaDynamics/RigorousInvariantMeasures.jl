# Background

By the Birkhoff Ergodic Theorem, if a dynamical system ``T`` admits an ergodic invariant
measure ``\mu``, then for ``\mu``-almost every point ``x`` the frequency of the visits of
the orbit of ``x`` to a set ``E`` is the measure of ``E`` with respect to ``\mu``.
Therefore, approximating invariant measures with a large basin is a way to investigate the
statistical properties of the dynamical system ``T`` (see [VianaOliveira2016](@cite)).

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

## Norms of powers and the distance from the invariant density

One of the main tools in our computer aided proofs is an estimate, in the weak norm, of the
distance between the invariant density ``f`` of the transfer operator ``L`` and the
invariant density ``f_\delta`` of the discretized operator ``L_\delta``. In one norm, with
``\|L_\delta^N|_{U_0}\| \leq 1/2`` and ``\|L_\delta^i\| \leq C_i``, Theorem 3.1 of
[GalatoloNisoli2014](@cite) gives ``\|f_\delta - f\| \leq 2\|L_\delta f - L f\| \sum_{i<N} C_i``.
The form used here has a weak and a strong norm.
Denote by ``U_0`` the space of functions of average zero. Since ``L`` and ``L_\delta`` preserve
the integral, ``f - f_\delta`` and ``(L - L_\delta) f`` are in ``U_0``, and
``(I - L_\delta)(f - f_\delta) = (L - L_\delta) f``; hence

```math
\|f - f_\delta\|_w \leq \Big(\sum_{i=0}^{\infty} \|L_\delta^i|_{U_0}\|_w\Big)\, \|L - L_\delta\|_{s\to w}\, \|f\|_s .
```

The routines of [Norms of powers](NormsOfPowers.md) compute upper bounds on ``\|L_\delta^i|_{U_0}\|_w`` for
``i = 1, \ldots, n``; the infinite sum is then bounded from these by
[`infinite_sum_norms`](@ref RigorousInvariantMeasures.infinite_sum_norms), which sums the
geometric tail from the last bound and requires it to be smaller than ``1``.
