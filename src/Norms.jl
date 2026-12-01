"""
    NormKind

Abstract supertype of the types that name a norm, such as [`L1`](@ref), [`L2`](@ref),
[`Linf`](@ref), [`Lipschitz`](@ref) and [`W`](@ref). A basis declares its weak, strong and
auxiliary norms as subtypes of `NormKind`, and [`opnormbound`](@ref), `normbound` and
[`dfly`](@ref) dispatch on them.
"""
abstract type NormKind end

@doc raw"""
    L1 <: NormKind

The ``L^1`` norm against Lebesgue measure ``dx`` on the domain. This is the
weak norm of the Ulam and hat bases. See [`L1μ`](@ref) for the counterpart
against the arcsine measure, which is what the Chebyshev bases use.
"""
struct L1 <: NormKind end

@doc raw"""
    L2 <: NormKind

The ``L^2`` norm against Lebesgue measure ``dx`` on the domain, and the
induced ``\ell^2`` operator norm on matrices. See [`L2μ`](@ref) for the
counterpart against the arcsine measure.
"""
struct L2 <: NormKind end
@doc raw"""
    Linf <: NormKind

The ``L^\infty`` norm on the domain; the default weak norm of the [`Hat`](@ref) and
[`HatNP`](@ref) bases.
"""
struct Linf <: NormKind end

"""
    Lipschitz <: NormKind

The Lipschitz seminorm; the default strong norm of the [`Hat`](@ref) and [`HatNP`](@ref)
bases.
"""
struct Lipschitz <: NormKind end
@doc raw"""
    VarInterval <: NormKind

Total variation on the interval, ``\mathrm{Var}_{(0,1)}(f)``, taken as the supremum of
``\sum_j |f(x_{j+1})-f(x_j)|`` over finite increasing sequences of ``(0,1)``, so that no jump
across the two endpoints of the domain is counted.  This is the strong norm of the Ulam and
hat bases, what `normbound(B::Ulam, VarInterval, v)` computes, and the convention in which
`dfly(VarInterval, L1, ::PwMap)` is derived, its constant ``2/\min_i|I_i|`` being the price of
bounding the supremum of ``f`` on the shortest branch.

`TotalVariation` is an alias of this type, the name the rest of the library and its callers
are written with.  See [`VarCircle`](@ref).
"""
struct VarInterval <: NormKind end
const TotalVariation = VarInterval

@doc raw"""
    VarCircle <: NormKind

Total variation on the circle,
``\mathrm{Var}_{S^1}(f) = \mathrm{Var}_{(0,1)}(f) + |f(1^-)-f(0^+)|``, which counts the jump
across the identified endpoints; it is what a map produced by [`mod1_dynamic`](@ref) and a
kernel with periodic boundary conditions act on, and what `normbound(B::Ulam, VarCircle, v)`
computes.

A Doeblin-Fortet-Lasota-Yorke inequality in this norm is a different statement from one in
[`VarInterval`](@ref), and the two cannot be substituted for one another: with
``\mathrm{Var}_{(0,1)}\le\mathrm{Var}_{S^1}\le2\,\mathrm{Var}_{(0,1)}``, converting a pair
``(A,B)`` in either direction doubles ``A``, so a hypothesis ``A<1`` need not survive the
conversion and the convention has to be fixed before the constants are computed;
`dfly(VarCircle, L1, ::PwMap)` derives a pair in this norm from the map itself rather than
by converting the interval one, which for the beta shift is the difference between
``A = 2/\beta`` and ``A = 4/\beta > 1``.  The constants of a uniform noise kernel are an
exception, holding in both: the kernel's density rises once and falls once on the circle as
well as on the interval, so ``\mathrm{Var}(\rho)`` is the same number.
"""
struct VarCircle <: NormKind end

@doc raw"""
    DFLYCoefficients(strong, aux, A, B)

The two constants of a Doeblin-Fortet-Lasota-Yorke inequality together with the norms the
inequality is stated in,

```math
\|Lf\|_{\mathrm{strong}} \le A\|f\|_{\mathrm{strong}} + B\|f\|_{\mathrm{aux}} ,
```

which is what [`dfly`](@ref) returns.  The second norm is the auxiliary norm of the
basis, [`aux_norm`](@ref): `L1`, or `L1μ` for a `Chebyshev` basis with weak norm `L2μ`; the
weak norm of the basis, [`weak_norm`](@ref), does not enter the inequality.  The norms travel with the numbers because a pair is
not a pair of numbers alone: for the two total variations of [`VarInterval`](@ref) and
[`VarCircle`](@ref) the same operator has pairs differing by a factor of two in ``A``, so a
hypothesis ``A<1`` can hold in one convention and fail in the other, and a routine that
measures a vector alongside the pair has to measure it in the pair's own norm.

It iterates and indexes as the bare `(A, B)` it replaces, so `A, B = dfly(...)` and
`dfly(...)[2]` keep working, and a caller may still pass a plain tuple wherever
`dfly_coefficients` is taken; [`strong_kind`](@ref) then returns `nothing` and the
convention is the caller's responsibility.
"""
struct DFLYCoefficients{S,X,T<:Real}
    strong::S
    aux::X
    A::T
    B::T
    # the constant of the iterated form ‖Lⁿf‖ ≤ C Aⁿ‖f‖ + B‖f‖_aux, n ≥ 1; 1 for a one-step pair
    C::T
end
function DFLYCoefficients(strong, aux, A::Real, B::Real)
    a, b = promote(A, B)
    return DFLYCoefficients{typeof(strong),typeof(aux),typeof(a)}(strong, aux, a, b, one(a))
end

@doc raw"""
    dfly_triple(strong, aux, C, A, B) -> DFLYCoefficients

The iterated form of a Lasota-Yorke inequality, for every ``n \ge 1``,

```math
\|L^nf\|_{\mathrm{strong}} \le C A^n\|f\|_{\mathrm{strong}} + B\|f\|_{\mathrm{aux}},
```

as a [`DFLYCoefficients`](@ref) with field `C`; `C = 1` is the one-step pair
`DFLYCoefficients(strong, aux, A, B)`. A triple with `C ≠ 1` is not a one-step inequality, so
it does not iterate or index as `(A, B)`: those throw, and a routine that accepts it reads
the fields (as [`strong_resolvent_lift`](@ref) does).
"""
function dfly_triple(strong, aux, C::Real, A::Real, B::Real)
    a, b, c = promote(A, B, C)
    c >= 1 || throw(ArgumentError("C must be ≥ 1 (n = 0 gives ‖f‖ ≤ C‖f‖), got C = $c"))
    return DFLYCoefficients{typeof(strong),typeof(aux),typeof(a)}(strong, aux, a, b, c)
end

# the one-step pair (A, B); a triple with C ≠ 1 is not one, and is refused
function _one_step(c::DFLYCoefficients)
    isone(c.C) || throw(ArgumentError(
        "these DFLY coefficients are the iterated form ‖Lⁿf‖ ≤ C Aⁿ‖f‖ + B‖f‖ with " *
        "C = $(c.C) ≠ 1, not a one-step pair (A, B); this routine needs a one-step pair"))
    return c
end

Base.length(::DFLYCoefficients) = 2
Base.iterate(c::DFLYCoefficients, i::Int = 1) =
    (_one_step(c); i == 1 ? (c.A, 2) : i == 2 ? (c.B, 3) : nothing)
Base.firstindex(::DFLYCoefficients) = 1
Base.lastindex(::DFLYCoefficients) = 2
Base.getindex(c::DFLYCoefficients, i::Integer) =
    (_one_step(c); i == 1 ? c.A : i == 2 ? c.B : throw(BoundsError(c, i)))
Base.show(io::IO, c::DFLYCoefficients) =
    print(io, "DFLYCoefficients(", c.strong, " <- ", c.aux, ": ",
          isone(c.C) ? "" : "C = $(c.C), ", "A = ", c.A, ", B = ", c.B, ")")

@doc raw"""
    strong_kind(coefficients)
    aux_kind(coefficients)

The norms a [`DFLYCoefficients`](@ref) is stated in, and `nothing` for a bare `(A, B)`
tuple, which carries no record of them.  A routine that measures a vector in the strong
norm beside the pair takes the norm from here, falling back on the basis's own:
`something(strong_kind(c), strong_norm(B))`.
"""
strong_kind(c::DFLYCoefficients) = c.strong
strong_kind(::Any) = nothing
aux_kind(c::DFLYCoefficients) = c.aux
aux_kind(::Any) = nothing
struct ℓ1 <: NormKind end
struct ℓinf <: NormKind end

# Sobolev W^{k,l} norm
struct C1 <: NormKind end
@doc raw"""
    Ck{k} <: NormKind

!!! warning "Experimental"
    The norms ``C^k`` and weighted ``C^k`` and their Lasota-Yorke inequalities are not published:
    the statements and proofs are in these docstrings and in the coarse-fine notes
    (CoarseDenseFineSparse, `sections/resolvent.tex`), checked by Isaia Nisoli on 2026-11-30 but
    not refereed. For ``k = 1`` the uniform triple is [BahsounEtAl2018; Proposition B.4](@cite).

The norm ``\|f\|_{C^k} = \sum_{j=0}^{k}\|f^{(j)}\|_\infty`` of ``C^k([0,1])``; `Ck{0}` is the
sup norm. The strong norm of the uniform triples `dfly(Ck{k}, Ck{k-1}, D)` and
`dfly(Ck{k}, L1, D)` of the Symbolics extension.
"""
struct Ck{k} <: NormKind end
@doc raw"""
    W{k,l} <: NormKind

The norm of the Sobolev space ``W^{k,l}``, `k` derivatives in ``L^l``. With
``k \ge 2`` it can be chosen as the strong norm of the [`Fourier`](@ref) bases, and
`W{k,1}` is the strong norm of `dfly(W{k,1}, L1, D)`.
"""
struct W{k,l} <: NormKind end
order(::Type{W{k,l}}) where {k,l} = k
regularity(::Type{W{k,l}}) where {k,l} = l

@doc raw"""
    WeightedSobolev(k, a; A_target = NaN) <: NormKind
    WeightedSobolev(D::PwMap, k; A_target = nothing, boxes = 1024, grid = 256)

The weighted Sobolev seminorm

```math
\|f\|_a = \sum_{j=1}^{k} a_j\, \|f^{(j)}\|_{L^1}, \qquad a_k = 1,\ a_j \ge 0,
```

with the weights `a = [a_1, …, a_k]` stored as `Float64`.  It is the strong norm in which
`dfly(W{k,1}, L1, D)` states its constants for ``k \ge 2``; it carries no
``\|f\|_{L^1}`` term: the zeroth-order terms of the inequality go into ``B\|f\|_{L^1}``,
the aux norm.

`A_target` is a label recording the target ``A^*`` the weights were chosen for, `NaN`
when the weights were given directly; the norm is defined by `a` alone.  The second form,
provided by the Symbolics extension, chooses the weights for the map `D` as
`dfly(W{k,1}, L1, D; A_target)` does, so that one norm can be fixed once and passed to
`dfly(W{k,1}, L1, D′; weights)` for other maps `D′`.
"""
struct WeightedSobolev <: NormKind
    k::Int
    a::Vector{Float64}
    A_target::Float64
    function WeightedSobolev(k::Integer, a::AbstractVector{<:Real}; A_target::Real = NaN)
        length(a) == k ||
            throw(ArgumentError("WeightedSobolev($k, a) needs $k weights, got $(length(a))"))
        a[end] == 1 || throw(ArgumentError("the top weight a_k must be 1, got $(a[end])"))
        all(>=(0), a) || throw(ArgumentError("the weights must be nonnegative, got $a"))
        return new(k, Float64.(a), Float64(A_target))
    end
end
# The norm is defined by k and a; A_target is a label and does not enter the comparison.
Base.:(==)(m::WeightedSobolev, n::WeightedSobolev) = m.k == n.k && m.a == n.a
Base.hash(n::WeightedSobolev, h::UInt) = hash(n.a, hash(n.k, hash(:WeightedSobolev, h)))

@doc raw"""
    WeightedCk(k, a; A_target = NaN) <: NormKind
    WeightedCk(D::PwMap, k; aux = Linf, uniform = false, …)

!!! warning "Experimental"
    The norms ``C^k`` and weighted ``C^k`` and their Lasota-Yorke inequalities are not published:
    the statements and proofs are in these docstrings and in the coarse-fine notes
    (CoarseDenseFineSparse, `sections/resolvent.tex`), checked by Isaia Nisoli on 2026-11-30 but
    not refereed. For ``k = 1`` the uniform triple is [BahsounEtAl2018; Proposition B.4](@cite).

The weighted ``C^k`` seminorm

```math
\|f\|_a = \sum_{j=1}^{k} a_j\, \|f^{(j)}\|_\infty, \qquad a_k = 1,\ a_j \ge 0,
```

the sup-norm counterpart of [`WeightedSobolev`](@ref): the zeroth-order terms of an
inequality stated in it go into the second norm. `A_target` is a label (the target the
weights were chosen for, `NaN` when they were given); the second form, from the Symbolics
extension, chooses the weights for the map `D`.
"""
struct WeightedCk <: NormKind
    k::Int
    a::Vector{Float64}
    A_target::Float64
    function WeightedCk(k::Integer, a::AbstractVector{<:Real}; A_target::Real = NaN)
        length(a) == k ||
            throw(ArgumentError("WeightedCk($k, a) needs $k weights, got $(length(a))"))
        a[end] == 1 || throw(ArgumentError("the top weight a_k must be 1, got $(a[end])"))
        all(>=(0), a) || throw(ArgumentError("the weights must be nonnegative, got $a"))
        return new(k, Float64.(a), Float64(A_target))
    end
end
Base.:(==)(m::WeightedCk, n::WeightedCk) = m.k == n.k && m.a == n.a
Base.hash(n::WeightedCk, h::UInt) = hash(n.a, hash(n.k, hash(:WeightedCk, h)))

# The bases built on a map call WeightedSobolev(D, k), which the Symbolics extension
# provides; without it they say so instead of raising a MethodError.
function _require_symbolics(constructor::AbstractString)
    Base.get_extension(@__MODULE__, :SymbolicsExt) === nothing && throw(
        ArgumentError(
            "$constructor chooses its weights with WeightedSobolev(D, k), which needs the " *
            "Symbolics extension: load Symbolics, or give the weights, " *
            "$constructor(…, WeightedSobolev(k, a))",
        ),
    )
    return nothing
end

# Analytic strip norm
@doc raw"""
    Aη(η) <: NormKind

Analytic norm on the **strip** of half-width ``η`` around the real axis, i.e.
``\|f\|_{A_η} = \sum_k |\hat f_k| e^{η|k|}`` on the Fourier coefficients.

Since ``|e^{2\pi i k z}| \le e^{2\pi |k| \operatorname{Im} z|}``, this weighted
``\ell^1`` norm dominates ``\sup |f|`` on the strip, so bounds stated for the
sup norm remain valid. It is the strong norm of [`FourierAnalytic`](@ref).

[`Eρ`](@ref) is the Chebyshev counterpart: a strip is the natural
neighbourhood of the circle, a Bernstein ellipse the natural neighbourhood of
``[-1,1]``.
"""
struct Aη <: NormKind
    η::Float64
end

@doc raw"""
    L2μ <: NormKind
    L1μ <: NormKind

``L^2`` and ``L^1`` against the arcsine measure ``dμ = dx/(π\sqrt{x(1-x)})`` on
``[0,1]``, as opposed to [`L2`](@ref) and [`L1`](@ref), which are against ``dx``.

These are the natural weak and auxiliary norms for the Chebyshev bases, because
the two facts the analysis rests on both live against ``μ``:

- the ``T_m`` are orthogonal in ``L^2(μ)``, so Parseval holds on the
  coefficients and the norm interface reduces to the same one-liners as the
  Fourier bases;
- the coefficients obey ``|\hat b_k| = |2\int f T_k\,dμ| \le 2\|f\|_{L^1(μ)}``,
  uniformly in ``k``. There is no such bound against ``L^1(dx)``: a width-``ε``
  sliver at an endpoint has ``\|f\|_{L^1(dx)} \sim ε`` but
  ``\|f\|_{L^1(μ)} \sim \sqrt{2ε}/π``.

Keeping both against ``μ`` also makes ``\|v\|_{L^1(μ)} \le \|v\|_{L^2(μ)}`` a
plain Cauchy–Schwarz with constant 1, since ``μ`` is a probability measure;
pairing ``L^1(dx)`` with ``L^2(dμ)`` instead costs a factor ``π/(2\sqrt2)``.

Use [`l2_measure_conversion_bounds`](@ref) to return to ``L^2(dx)``.
"""
struct L2μ <: NormKind end
struct L1μ <: NormKind end

# The docstring above covers both measures; attach it to this binding too, so
# that `[`L1μ`](@ref)` resolves.
@doc (@doc L2μ) L1μ

@doc raw"""
    Eρ(ρ) <: NormKind

Analytic norm on the **Bernstein ellipse** ``E_ρ`` — the image of the circle
``|w| = ρ`` (``ρ > 1``) under the Joukowski map ``z = (w + w^{-1})/2``, i.e. the
ellipse with foci ``\pm 1`` and semi-axes ``(ρ \pm ρ^{-1})/2``.

``\|f\|_{E_ρ} = \sum_k |\hat b_k| ρ^k`` on the Chebyshev coefficients, matching the
convention of [`Aη`](@ref), which is likewise a weighted ``\ell^1`` norm on the
Fourier coefficients. Since ``|T_k| \le (ρ^k + ρ^{-k})/2 \le ρ^k`` on ``E_ρ``,
this dominates ``\sup_{E_ρ}|f|``, so bounds stated for the sup norm (such as the
Trefethen projection estimates) remain valid. This is the Chebyshev counterpart of [`Aη`](@ref),
which measures analyticity on a strip for the Fourier bases: a strip is the
natural neighbourhood of the circle, an ellipse the natural neighbourhood of
``[-1,1]``.

See [`bernstein_parameter`](@ref) and [`bernstein_expansion`](@ref) for the
rigorous test that a map expands such an ellipse.
"""
struct Eρ <: NormKind
    ρ::Float64
end

# Adjoint analytic norm
struct Cω <: NormKind end



"""
Functions to deal with various types of norms and seminorms
"""

using IntervalArithmetic, IntervalOptimisation
using TaylorSeries: Taylor1
using SparseArrays: getcolptr


"""
'Absolute value' definition that returns mag(I) for an interval and abs(x) for a real
"""
abs_or_mag(x::Number) = Float64(abs(x), RoundUp)
abs_or_mag(x::Interval) = Float64(mag(x), RoundUp)

"""
Computes a rigorous upper bound for z*z'
"""
z_times_conjz(z::Complex) =
    square_round(abs_or_mag(real(z)), RoundUp) ⊕₊ square_round(abs_or_mag(imag(z)), RoundUp)
abs_or_mag(z::Complex) = sqrt_round(z_times_conjz(z), RoundUp)
