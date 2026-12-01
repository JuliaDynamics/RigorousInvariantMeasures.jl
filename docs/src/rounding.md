# Rigorous rounding

Every bound the package returns is an upper bound of the quantity it names, including the
rounding errors of the floating-point computation that produced it. Three tools carry this.

- **Interval and ball arithmetic.** Matrices of discretized operators, preimages and
  enclosures of functions are `Interval`s (IntervalArithmetic) or balls (BallArithmetic),
  whose operations round outward.
- **Directed rounding of scalar bounds.** A bound carried as a float is accumulated with the
  operators `⊕₊ ⊖₊ ⊗₊ ⊘₊` (rounded up) and `⊕₋ ⊖₋ ⊗₋ ⊘₋` (rounded down), defined in
  `src/RoundedArithmetic.jl`: for `Float32` and `Float64` they are those of FastRounding, and
  for `BigFloat` they evaluate under `setrounding`.
- **A priori bounds on floating-point sums.** A computation done in floating point on
  purpose, such as a product by the midpoint of a matrix, is charged
  ``\gamma_n = nu/(1 - nu)`` times the norm of its input, with ``n`` the number of terms
  ([Higham1996](@cite)); `gamma(T, n)` evaluates it with ``u`` = `eps(T)` and upward
  rounding.

What is not certified is said so in the docstrings: the approximate invariant vector of
[`invariant_vector`](@ref), the estimates used to place a contour, and the curves of the
plotting functions are floating-point values, and the certified quantity is the bound that
comes with them.
