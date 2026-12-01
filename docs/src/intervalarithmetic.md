# Interval results

`RigorousInvariantMeasures` is built on `IntervalArithmetic.jl` 1.0. Several idioms of
`IntervalArithmetic` 0.20 were removed upstream; the tables below give their replacements, for
code that reads intervals the package returns or builds the intervals it takes.

## Constructors

| Old (IA 0.20) | New (IA 1.0) | Notes |
|---|---|---|
| `Interval(a, b)` | `interval(a, b)` | The 2-argument capital constructor was removed. |
| `Interval{T}(a, b)` | `interval(T, a, b)` | Single-argument `Interval{T}(x::Real)` (typed conversion of a number) still works. |
| `a..b` | `interval(a, b)` | The `..` operator is gone. (Module-path syntax `using ..ParentModule` is unrelated.) |
| `IntervalArithmetic.atomic(Interval{T}, x)` | `interval(T, x)` | |
| `interval_from_midpoint_radius(m, r)` | `interval(m - r, m + r)` | The named helper was dropped. |

`Interval{T}` as a type annotation is unchanged — it still names the type used
throughout the package.

## Accessors

| Old | New | Notes |
|---|---|---|
| `x.lo`, `x.hi` | `inf(x)`, `sup(x)` | Field access is gone — `Interval` now stores `bareinterval`/`decoration`/`isguaranteed`. |
| `midpoint_radius(x)` | `midradius(x)` | Returns the same `(mid, rad)` tuple. |

A subtle gotcha: `inf(interval(0, 1))` returns `-0.0` (negative zero) in IA 1.0.
This matters whenever the result is used as a search key in a sorted array of
positive `Float64` partition points — `searchsortedlast([0.0, …], -0.0)`
returns `0`, not `1`. The package handles this internally with an
`nz(x) = iszero(x) ? zero(x) : x` guard wherever it calls `searchsortedlast`
on partition points; if you write similar code, do the same.

## Comparisons (the big change)

In IA 1.0, comparisons that involve interval-as-set semantics throw
`InconclusiveBooleanOperation` rather than returning `false`. The replacement
is always a named `*_interval` predicate that makes the intent explicit:

| Old | New |
|---|---|
| `a == b`, `a != b` | `isequal_interval(a, b)`, `!isequal_interval(a, b)` |
| `x ∈ I`, `x ∉ I`, `in(x, I)` | `in_interval(x, I)`, `!in_interval(x, I)` |
| `a ∩ b`, `intersect(a, b)` | `intersect_interval(a, b)` |
| `a ∪ b`, `union(a, b)` | `hull(a, b)` (convex hull) |
| `isempty(I)` | `isempty_interval(I)` |
| `a ⊂ b`, `issubset(a, b)` | `issubset_interval(a, b)` |
| `isfinite(I)` | `isbounded(I)` |

Mixed comparisons between an interval and a real (`x <= 0.5` with `x` an
`Interval{Float64}`) also throw — they fall back to `==` internally. If you
need to test "is the interval entirely below 0.5", extract the bound: write
`sup(x) <= 0.5` (or `inf(x) >= 0.5` for the converse). For functions whose
argument may be either a real or an interval (piecewise definitions, Newton
iterations), the package uses a small dispatch helper:

```julia
_ub(z::Real)     = z
_ub(z::Interval) = sup(z)
```

so the chained comparison `_ub(x) <= 0.5 ? branch_a(x) : branch_b(x)` resolves
unambiguously for both kinds of argument. See `ShootingLSV` in `src/PwMapInducedLSV.jl` for an
example.
