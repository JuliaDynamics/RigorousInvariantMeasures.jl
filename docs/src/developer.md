# Developer notes

Conventions of the source code, for contributors. The tables of replacements for the
`IntervalArithmetic` 0.20 idioms are on the page [Interval results](intervalarithmetic.md).

## Why no shim?

You might be tempted to write

```julia
Base.intersect(a::Interval, b::Interval) = IntervalArithmetic.intersect_interval(a, b)
```

and recover the old syntax in one line. **Don't do this.** Upstream removed
the operator deliberately, and a global shim hides the choice from readers,
collides with future upstream definitions, and tends to outlive the migration.
Hand-rewrite each site to the named function — it's a one-time cost and keeps
the call sites self-documenting.

## Empty intervals and the `∅` symbol

The `∅` symbol moved to `IntervalArithmetic.Symbols` in IA 1.0 and is no
longer auto-exported. Use `emptyinterval()` (or `emptyinterval(typeof(x))`
when the element type matters) to construct an empty interval, and
`isempty_interval(x)` to test for one. Comparisons such as `x == ∅`
correspondingly become `isempty_interval(x)`.

## Decorations and `BareInterval`

In IA 1.0 every `Interval{T}` carries a *decoration* — `_com` (common, the
default), `_dac` (defined-and-continuous), `_def` (defined), `_trv` (trivial),
`_ill` (ill-formed). Decorations propagate through arithmetic and through
operations like `intersect_interval`, which conservatively returns a `_trv`
result. For most uses this is invisible, but two things to watch:

- The macro `@round(T, ex_lo, ex_hi)` returns a **`BareInterval{T}`**, not a
  decorated `Interval{T}`. If you need a decorated interval (e.g. so the
  result can flow into the rest of the package), wrap with `interval(...)`:

  ```julia
  return interval(@round(T, expr_lo, expr_hi))
  ```

  See `src/pitrig.jl` for the full pattern across the `sinpi`/`cospi`
  rewrites.

- Decorated equality is what `isequal_interval` checks; comparing a `_com`
  result to a `_trv` result for "the same" set returns `true` only when the
  decorations also match. Use `isequal_interval(bareinterval(a), bareinterval(b))`
  if you want set-only equality without decoration semantics.

## Square root with directed rounding

`sqrt(x, RoundUp)` was removed in IA 1.0. `RigorousInvariantMeasures` uses
`FastRounding.sqrt_round(x, RoundUp)` internally; do the same in any new
rigorous numerics you add to the package.

## Test idioms

When asserting something *contains* a known value, use `in_interval`:

```julia
@test in_interval(4.0, RigorousInvariantMeasures.infnormoffunction(B, v))
```

When asserting two computed intervals are bitwise equal (e.g. unit tests for
basis-construction code), use `isequal_interval`. When asserting a vector of
intervals contains a vector of reals, broadcast:

```julia
@test all(in_interval.(expected_floats, computed_intervals))
```

The `≈` operator on intervals also reduces to `==` and will throw — replace
with explicit `in_interval` enclosure checks or with bound-by-bound `≈`:

```julia
inf(a) ≈ inf(b) && sup(a) ≈ sup(b)
```

## Planned: the spectral gap of the transfer operator

`certify_spectral_gap_discretized` certifies the spectral gap of the discretized operator only.
A routine `certify_spectral_gap_abstract(B, D, Q; route, dfly_coefficients, C_w, ...)` should run
either route, form ``δ_k \ge \|L - Q_h\|_{s\to w}`` as in [GalatoloEtAl2023; Lemma 3.5](@cite),
``δ_k \le 2K_h(C_wM_w + \|L\|_{s\to s})`` with ``K_h`` = `weak_projection_error(B)`,
``C_w \ge \|P_h\|_w`` and ``M_w \ge \|L\|_{w\to w}``, check the condition of
[Nisoli2026; Proposition A.7](@cite) (or of its version with the iterates) on the contour with the
certified bound on the discrete resolvent and a lower bound on ``|z|``, and return the bound on
``\mathcal R_s(z, L)`` and the gap of ``L``. Open before writing it:

- the norm convention of `strong_resolvent_lift`: (21) is stated for a norm,
  ``\|Lu\|_s \le a\|u\|_s + b\|u\|_w``, while `basis_dfly` gives a seminorm pair
  ``V(Lf) \le AV(f) + B\|f\|_{L^1}``; with ``\|f\|_s = V(f) + \|f\|_w`` this is ``a = A``,
  ``b = B + M_w``, and the lift takes ``b = B``, also for the pairs of the iterates;
- the defaults of `strong_resolvent_lift`, `coarse_fine_weak_resolvent` and
  `projector_distance_bound`: ``δ = Δ_k = K_h`` is not a bound on ``\|L - L_k\|_{s\to w}``,
  ``b`` is the ``L^1`` constant and ``E_{s\to w} = 1`` is not computed; ``δ`` and ``E_{s\to w}``
  should become required and ``b`` be corrected (the docstrings warn of this since 2026-12-01);
- ``C_w`` for the interpolating bases (Chebyshev, Hat): ``\|P_h\|_{L^2\to L^2}`` is infinite;
  the step of the lemma applies ``P_h`` only to the strong function ``L(P_h - I)f``, where
  ``\|P_hg\|_w \le \|g\|_w + K_h\|g\|_s``, which needs ``C_s \ge \|P_h\|_{s\to s}``, not
  provided by these bases.

## Planned: a Var_p Lasota-Yorke inequality

A Keller-type inequality in the space ``BV_{1,1/p}``: [GalatoloNisoli2016; Theorem 25](@cite),
with the projection bound [GalatoloNisoli2016; Theorem 26](@cite)
(``\|f - \pi_\delta f\|_{L^1} \le \delta^r \mathrm{var}_{1,r}(f)``). It needs ``1/T'`` of bounded
universal ``p``-variation and ``\|1/T'\|_\infty < 1``, and no ``T''``, so branches may have infinite
derivatives at their ends. The coefficient of ``\mathrm{var}_{1,1/p}(f)`` in (17) is printed as
``(2+\xi)/\alpha^{1/p}`` with ``\alpha = \|1/T'\|_\infty < 1``, which exceeds ``2``; it is probably
``(2+\xi)\,\alpha^{1/p}``, to be checked against Theorems 3.2 and 3.5 of G. Keller, "Generalized
bounded variation and applications to piecewise monotonic transformations", which is not in the
library. Until then, maps of this kind are handled in ``\mathrm{Var}`` by `dfly_rychlik`.
