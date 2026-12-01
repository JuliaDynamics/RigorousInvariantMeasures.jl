# Proofs

Each page reproduces the proof of a statement given on the Theory pages, in the notation of its
source; steps that could not be matched with the printed source are marked "To check".

| page | statement | source | functions backed |
|---|---|---|---|
| [The strong norm of the fixed point](gmnp_cor2_6.md) | Corollary 2.6 | [GalatoloEtAl2023](@cite) | `invariant_measure_strong_norm_bound` |
| [The Lasota-Yorke inequality of the discretized operator](gmnp_cor2_18.md) | Remark 2.17, Corollary 2.18 | [GalatoloEtAl2023](@cite) | `DiscretizedOperator` (the inequality behind `norms_of_powers_dfly`) |
| [The a posteriori bound on the fixed point](gmnp_thm3_4.md) | Lemma 3.5, Corollary 3.6, Theorem 3.4, Lemma 3.7 | [GalatoloEtAl2023](@cite) | `projection_defect_coefficients`, `infinite_sum_norms`, `distance_from_invariant` |
| [A computed vector that is not normalised](normalisation.md) | Corollary 8.3 | [GalatoloEtAl2023](@cite) | `distance_from_invariant` |
| [The exchanged estimate](exchanged.md) | the bound of `distance_from_invariant_residual` | the package; [GalatoloEtAl2023; Remark 3.9](@cite) for the idea | `distance_from_invariant_residual` |
| [The iterated Lasota-Yorke inequality](gmnp_thm4_1.md) | Theorem 4.1, Corollaries 4.2 and 4.3 | [GalatoloEtAl2023](@cite) | `norms_of_powers_dfly` |
| [The coarse-fine estimate](gmnp_thm4_5.md) | Theorem 4.5, Corollary 4.6 | [GalatoloEtAl2023](@cite) | `norms_of_powers_from_coarser_grid`, `finepowernormbounds` |
| [Computing the norms of powers](gmnp_sec8.md) | Lemmas 8.5, 8.10, 8.11, 8.12, Algorithm 2 | [GalatoloEtAl2023](@cite) | `norms_of_powers`, `gamma`, `NormCacher` |
| [The constants of the Ulam and the hat projections](gmnp_ulam_hat.md) | Lemmas 6.3 and 7.5 | [GalatoloEtAl2023](@cite) | `weak_projection_error`, `aux_normalized_projection_error`, `strong_weak_bound` for `Ulam`, `Hat`, `HatNP` |
| [The strong resolvent of ``L``](nisoli_a7.md) | Lemma A.5, Remark A.6, Proposition A.7 | [Nisoli2026](@cite) | `strong_resolvent_lift` |
| [The weak resolvent of a finer discretization](nisoli_a14.md) | Lemmas A.4 and A.13, Proposition A.14 | [Nisoli2026](@cite) | `bN_constant`, `coarse_fine_weak_resolvent`, `coarse_fine_weak_resolvent_auto_N` |

## Pages to be added

The branch `spectral-gap-routes` (commit `993b9dd`) carries `dfly_proofs.md`, "Lasota-Yorke
inequalities: the proofs". It will be added here when that branch merges, with:

- the proofs of the Lasota-Yorke inequalities, among them those for the variation and the
  Lipschitz seminorm stated as [GalatoloEtAl2023; Lemma 5.1](@cite),
  [GalatoloEtAl2023; Theorem 7.2](@cite) and [GalatoloEtAl2023; Lemma 9.1](@cite), which back the
  `dfly` methods;
- its section "Proof: the lift with the iterates (Experimental)", the proof of the iterate version
  of Proposition A.7 (Prop. A.8 in the version of [Nisoli2026](@cite) in preparation), which backs
  `strong_resolvent_lift` with the pairs of the iterates.
