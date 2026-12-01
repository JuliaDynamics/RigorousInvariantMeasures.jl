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
