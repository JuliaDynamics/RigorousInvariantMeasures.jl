# Spectral certification

The routines of `src/SpectralCertification.jl` follow the appendix of [Nisoli2026](@cite) on
the Doeblin-Fortet-Lasota-Yorke setting, in which the transfer operator ``L`` is controlled from
a strong space into a weak one and a discretization ``L_k`` satisfies
``\|L - L_k\|_{s \to w} \le \delta_k``. They chain three steps.

1. **A weak resolvent of a coarse discretization**, certified on a circle ``|z - \lambda| = r``
   around an eigenvalue: `run_certification` of CertifScripts (CertifiedPseudospectra) on the
   matrix of the discretized operator gives ``R_w \ge \mathcal R_w(z, L_{k_0})`` on the
   contour.
2. **The strong resolvent of ``L``**, by [`strong_resolvent_lift`](@ref), from Proposition A.7
   of [Nisoli2026](@cite): if ``|z| > a + b\,R_w\,\delta_{k_0}``, with ``(a, b)`` the
   Lasota-Yorke constants, then ``z`` is in the resolvent set of ``L`` and
   ```math
   \mathcal R_s(z, L) \le \frac{b\,R_w\,E_{s\to w} + 1}{|z| - a - b\,R_w\,\delta_{k_0}} .
   ```
3. **The weak resolvent of a fine discretization**, by
   [`coarse_fine_weak_resolvent`](@ref), from [Nisoli2026; Proposition A.14](@cite), with the
   constant ``b_N`` of [Nisoli2026; Lemma A.4](@cite) ([`bN_constant`](@ref)).

[`projector_distance_bound`](@ref) runs the three steps and bounds the distance between the
Riesz projectors of ``L`` and of the fine discretization; for a simple eigenvalue ``1`` with
the integral as left eigenvector, this is the distance between the invariant densities up to
the norm of the integral functional.

For the Chebyshev basis, [`certify_spectral_gap`](@ref) certifies the resolvent of the
discretized operator on a circle centred at ``0`` that separates the eigenvalue ``1`` from the
rest of the spectrum; the count of eigenvalues inside and outside the circle is that of the
enclosure theorems [Nisoli2026; Propositions 2.4 and 2.6](@cite) and
[BlumenthalEtAl2025; Theorem 2.8](@cite).

The functions are documented in [Norms of powers](NormsOfPowers.md).
