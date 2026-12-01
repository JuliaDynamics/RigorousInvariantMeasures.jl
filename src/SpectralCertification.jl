
export coarse_fine_weak_resolvent,
    strong_resolvent_lift,
    dfly_iterates,
    coarse_fine_weak_resolvent_auto_N,
    bN_constant,
    projector_distance_bound

# Float64 upper / lower bounds for x^n via repeated FastRounding multiplication.
function _pow_round_up(x::Real, n::Integer)
    n ≥ 0 || throw(ArgumentError("n must be ≥ 0; got n = $n"))
    r = 1.0
    for _ = 1:n
        r = r ⊗₊ x
    end
    return r
end

function _pow_round_down(x::Real, n::Integer)
    n ≥ 0 || throw(ArgumentError("n must be ≥ 0; got n = $n"))
    r = 1.0
    for _ = 1:n
        r = r ⊗₋ x
    end
    return r
end

@doc raw"""
    bN_constant(a, b, M, N)

Float64 upper bound on the Lasota–Yorke iteration constant

```math
b_N := b\sum_{j=0}^{N-1} a^{N-1-j} M^j,
```

from Lemma A.4 of [Nisoli, "Certified spectral approximation of transfer
operators and the Gauss map"]. With `a, b, M ≥ 0`, this is the same
``b_N`` appearing in

```math
\|L^N u\|_s \;\le\; a^N \|u\|_s + b_N \|u\|_w,
```

and inside the perturbation factor of Proposition A.14. `N ≥ 1`; for
`N = 1` the sum has the single term ``j = 0``, giving ``b_1 = b``.

# Caller note (package convention)

This helper is paper-faithful, with a single ``M``. In the package the
DFLY is on `(strong, aux)`, so the *correct* value of `M` here is the
**aux-norm contractivity** of ``L`` — typically `1` for L¹-preserving
transfer operators with `aux_norm = L¹`. The `b` passed in should be
``b^{\text{pkg}} \cdot M_2`` where ``M_2 = \mathrm{aux\_weak\_bound}(B)``.

In particular, do *not* pass `bound_weak_norm_abstract(B, D)` as `M`:
that quantity (which can exceed 1) leads to `b_N = O(M^N)` blowing up
and to Prop A.14 never closing. See [`coarse_fine_weak_resolvent`](@ref)
for the basis-aware wiring that handles this conversion automatically.
"""
function bN_constant(a::Real, b::Real, M::Real, N::Integer)
    N ≥ 1 || throw(ArgumentError("N must be ≥ 1; got N = $N"))
    s = 0.0
    for j = 0:N-1
        s = s ⊕₊ (_pow_round_up(a, N - 1 - j) ⊗₊ _pow_round_up(M, j))
    end
    return b ⊗₊ s
end

# S_N^{(k)}(z) upper bound (eq. (32)). Internal — callers reach this via the
# basis-aware entry points below.
function _SN_bound(
    abs_z::Real,
    N::Integer;
    norm_powers::Union{AbstractVector,Nothing} = nothing,
    M::Union{Real,Nothing} = nothing,
)
    N ≥ 1 || throw(ArgumentError("N must be ≥ 1; got N = $N"))
    abs_z > 0 || throw(ArgumentError("abs_z must be > 0"))
    (norm_powers === nothing) == (M === nothing) &&
        throw(ArgumentError("supply exactly one of `norm_powers` or `M`"))

    if norm_powers !== nothing
        length(norm_powers) ≥ N || throw(
            ArgumentError(
                "norm_powers needs ≥ N = $N entries; got $(length(norm_powers))",
            ),
        )
        s = 0.0
        for ℓ = 0:N-1
            abszℓ_lower = _pow_round_down(abs_z, ℓ)
            abszℓ_lower > 0 || return Inf
            s = s ⊕₊ (Float64(norm_powers[ℓ+1]) ⊘₊ abszℓ_lower)
        end
        return s ⊘₊ abs_z
    else
        Mf = Float64(M)
        s = 0.0
        rℓ = 1.0
        r = Mf ⊘₊ abs_z
        for _ = 0:N-1
            s = s ⊕₊ rℓ
            rℓ = rℓ ⊗₊ r
        end
        return s ⊘₊ abs_z
    end
end

@doc raw"""
    abstract_weak_norm_bound(B::Basis; dfly_coefficients)

Float64 upper bound on ``\|L_k u\|_w / \|u\|_w`` for ``u \in U_h``,
derived entirely from the basis interface via the vector inequality
``\|v\|_w \le S_1\|v\|_s + S_2 |||v|||`` (`weak_by_strong_and_aux_bound`)
combined with the DFLY inequality and the norm-equivalence constants on
``U_h``:

```math
\|L_k u\|_w
   \;\le\; S_1\bigl(a\,M_{1n} + b\,M_2\bigr)\|u\|_w + S_2\,M_2\,\|u\|_w,
\qquad u \in U_h.
```

Assumes the aux norm is contracted by ``L`` (``|||L u||| \le |||u|||``),
which holds for transfer operators of integral-preserving maps with the
typical aux = L¹ convention. For bases where the standard
`bound_weak_norm_abstract` gives a sharper estimate, prefer that or pass
a computed bound from `powernormbounds` directly.
"""
function abstract_weak_norm_bound(
    B::Basis;
    dfly_coefficients,
)
    _is_pair(dfly_coefficients) || throw(ArgumentError(
        "abstract_weak_norm_bound needs a one-step DFLY pair; for the pairs of the iterates " *
        "pass a bound on the weak norms as `M_k_weak`"))
    a, b = dfly_coefficients
    S1, S2 = weak_by_strong_and_aux_bound(B)
    M1n = strong_weak_bound(B)
    M2 = aux_weak_bound(B)
    return (S1 ⊗₊ ((a ⊗₊ M1n) ⊕₊ (b ⊗₊ M2))) ⊕₊ (S2 ⊗₊ M2)
end

# Core Prop A.14 scalar formula — internal helper isolating the arithmetic
# so the tests can pin down each component without constructing a basis.
#
# Note on the two `M`s in Prop A.14:
# - `M_aux` enters `b_N` and is the aux-norm contractivity of L (= 1 for
#   L¹-preserving transfer operators with aux = L¹). The caller is
#   responsible for passing `b` already scaled by `M_2 = aux_weak_bound(B)`
#   so the paper-formula `b_N = b ∑ a^{N-1-j} M^j` matches the iterated
#   (s, w) DFLY in the package convention.
# - `M_k_weak` enters `S_N^{(k)}(z)` and is the *weak* operator norm of
#   the fine discretized operator L_k (e.g., the `upper_bound_L2_opnorm`
#   for L²-weak Fourier).
function _coarse_fine_weak_resolvent_scalar(
    abs_z::Real,
    K_z::Real,
    M_k_weak;
    a::Real,
    b::Real,
    M_aux::Real,
    Δ_k::Real,
    E_sw::Real,
    E_k_ws::Real,
    N::Integer,
)
    N ≥ 1 || throw(ArgumentError("N must be ≥ 1; got N = $N"))
    abs_z > 0 || throw(ArgumentError("abs_z must be > 0"))

    bN = bN_constant(a, b, M_aux, N)
    aN = _pow_round_up(a, N)
    return _coarse_fine_from_powers(abs_z, K_z, M_k_weak, aN, bN; Δ_k, E_sw, E_k_ws, N)
end

# Prop A.14 from the two constants of ‖L_k^N u‖_s ≤ aN‖u‖_s + bN‖u‖_w (Lemma A.4 there, or a
# triple ‖L_k^N u‖_s ≤ C A^N‖u‖_s + B‖u‖_w, with aN = C A^N and bN = B): the proof of A.14 uses
# the DFLY only through this inequality at the one N chosen.
function _coarse_fine_from_powers(abs_z, K_z, M_k_weak, aN, bN; Δ_k, E_sw, E_k_ws, N)
    SN = if M_k_weak isa AbstractVector
        _SN_bound(abs_z, N; norm_powers = M_k_weak)
    else
        _SN_bound(abs_z, N; M = M_k_weak)
    end

    factor = (aN ⊗₊ E_k_ws) ⊕₊ bN

    abszN_lower = _pow_round_down(abs_z, N)
    abszN_lower > 0 || return Inf
    inv_abszN = 1.0 ⊘₊ abszN_lower

    β̃ = inv_abszN ⊗₊ Δ_k ⊗₊ K_z ⊗₊ factor
    β̃ < 1.0 || return Inf

    num_upper = SN ⊕₊ (inv_abszN ⊗₊ E_sw ⊗₊ K_z ⊗₊ factor)
    denom_lower = 1.0 ⊖₋ β̃
    denom_lower > 0 || return Inf

    return num_upper ⊘₊ denom_lower
end

@doc raw"""
    strong_resolvent_lift(B::Basis, D::Dynamic, abs_z, R_w_coarse; dfly_coefficients, δ, E_sw)

!!! warning "The defaults are not the bounds of Proposition A.7"
    Three defaults are not the quantities the statement asks for, so a bound computed with them is
    not certified; pass them explicitly.
    - ``δ`` (``Δ_k``) defaults to `weak_projection_error(B)` ``= K_h``, a bound on
      ``\|P_h - I\|_{s\to w}``. The statement needs ``δ_k \ge \|L - L_k\|_{s\to w}``, which by
      [GalatoloEtAl2023; Lemma 3.5](@cite) is at most ``2K_h(C_w\|L\|_{w\to w} + \|L\|_{s\to s})``,
      ``C_w \ge \|P_h\|_w``.
    - The ``b`` of `basis_dfly` multiplies the ``L^1`` norm, the statement has ``\|u\|_w``: with
      the strong norm ``V(f) + \|f\|_w``, the constant is ``b + M_w``, ``M_w \ge \|L\|_{w\to w}``.
    - ``E_{s\to w} = 1`` holds for the strong norm ``V(f) + \|f\|_w``; it is not computed from the
      basis.
    Making ``δ`` and ``E_{s\to w}`` required and correcting ``b`` is planned for the next release,
    with the routine that lifts `certify_spectral_gap_discretized` to the transfer operator.

!!! warning "Experimental"
    With a vector of pairs for the iterates, or a triple, the bound is the generalization of
    Proposition A.7 to the iterates proved below. It is not published: it is Proposition A.8 of
    the version of Nisoli (2026), arXiv:2602.19435, in preparation, checked by Isaia Nisoli on
    2026-11-30 but not refereed. With one pair it is Proposition A.7 as published.

Float64 upper bound on the *strong* resolvent ``\mathcal R_s(z, L)`` of the
infinite-dimensional operator at ``|z|`` = `abs_z`, from a bound `R_w_coarse`
``\ge M_k(z) = \mathcal R_w(z, L_k)`` on the weak resolvent of a discretization ``L_k`` with
``δ \ge δ_k = \|L - L_k\|_{s\to w}``. Returns `Inf` when no bound closes.

`dfly_coefficients` is one pair ``(a, b)``, ``\|Lu\|_s \le a\|u\|_s + b\|u\|_w``, or a vector
of pairs ``(α_j, β_j)`` for the iterates, ``\|L^ju\|_s \le α_j\|u\|_s + β_j\|u\|_w``,
``j = 1, …, n`` (see [`dfly_iterates`](@ref)). A triple ([`dfly_triple`](@ref)),
``\|L^ju\|_s \le CA^j\|u\|_s + B\|u\|_w``, is used as the pairs ``(CA^j, B)``,
``j = 1, …,`` `iterates`. With ``α_0 = 1``, ``β_0 = 0`` and

```math
S_n(z) := \sum_{j=0}^{n-1}|z|^{n-1-j}\bigl(α_j + β_jE_{s\to w}\bigr),
```

if ``|z|^n > α_n + β_nM_k(z)δ_k`` then ``z \notin σ(L)`` and

```math
\mathcal R_s(z, L) \le \frac{β_n M_k(z) E_{s\to w} + S_n(z)}{|z|^n - α_n - β_n M_k(z)δ_k}.
```

The smallest of these bounds over the ``n`` given is returned. For ``n = 1`` it is Proposition
A.7 of Nisoli (2026), *Certified spectral approximation of transfer operators and the Gauss
map*, arXiv:2602.19435: ``(bM_kE_{s\to w} + 1)/(|z| - a - bM_kδ_k)``.

Proof (the generalization to ``n > 1``, checked by Isaia on 2026-11-30). For
``(zI - L)u = f``, ``u, f ∈ \mathcal B_s``: ``(z^n - L^n) = (zI - L)\sum_{j<n}z^{n-1-j}L^j``
gives ``z^nu = L^nu + \sum_{j<n}z^{n-1-j}L^jf``, the truncated Laurent identity of the proof of
Proposition A.14 there. Strong norms and the pairs, with ``\|f\|_w \le E_{s\to w}\|f\|_s``:
``(|z|^n - α_n)\|u\|_s \le β_n\|u\|_w + S_n(z)\|f\|_s`` (Lemma A.5 for ``n = 1``). As in A.7,
``(zI - L_k)u = f + (L - L_k)u`` gives ``\|u\|_w \le M_k(z)(E_{s\to w}\|f\|_s + δ_k\|u\|_s)``,
and substituting gives the bound; ``f = 0`` gives injectivity. ``L^n`` has a one-step
inequality with contraction ``α_n`` and the embedding is compact, so the essential spectral
radius of ``L`` on ``\mathcal B_s`` is at most ``α_n^{1/n} < |z|`` (Hennion; Remark A.6 there,
and Blumenthal, Nisoli and Taylor-Crush, arXiv:2507.09021, Proposition 2.5(b), applied to
``L^n``), and injectivity gives invertibility.

The inequalities are used with the weak norm in the second term; for the pairs `basis_dfly`
returns, in the auxiliary norm, this holds when ``\|\cdot\|_{\mathrm{aux}} \le \|\cdot\|_w``
(``L^1`` against ``L^2`` on ``[0,1]``).

| paper            | default                                       |
|------------------|-----------------------------------------------|
| ``(a, b)``       | `basis_dfly(B, D)`                            |
| ``\delta_{k}``   | `weak_projection_error(B)`                    |
| ``E_{s\to w}``   | `1.0`                                         |
"""
function strong_resolvent_lift(
    B::Basis,
    D::Dynamic,
    abs_z::Real,
    R_w_coarse::Real;
    dfly_coefficients = basis_dfly(B, D),
    δ::Real = weak_projection_error(B),
    E_sw::Real = 1.0,
    iterates::Integer = 32,
)
    abs_z > 0 || throw(ArgumentError("abs_z must be > 0"))
    c = dfly_coefficients
    if c isa DFLYCoefficients && !isone(c.C)
        # the triple ‖Lʲu‖ ≤ C Aʲ‖u‖ + B‖u‖: α_j = C Aʲ (rounded up), β_j = B, j = 1, …, iterates
        check_dfly_coefficients(B, D, c)
        αβ = [(Float64(c.C) ⊗₊ _pow_round_up(Float64(c.A), j), Float64(c.B)) for j = 1:iterates]
    else
        pairs = _is_pair(c) ? [c] : collect(c)
        isempty(pairs) && throw(ArgumentError("no DFLY coefficients given"))
        for p in pairs
            check_dfly_coefficients(B, D, p)
        end
        αβ = [(Float64(first(p)), Float64(last(p))) for p in pairs]
    end

    # one bound for each n with a pair for L^n; the smallest is returned
    best = Inf
    for n in eachindex(αβ)
        αn, βn = αβ[n]
        βRδ = βn ⊗₊ R_w_coarse ⊗₊ δ
        denom_lower = (_pow_round_down(abs_z, n) ⊖₋ αn) ⊖₋ βRδ
        denom_lower > 0 || continue
        # S_n(z) = Σ_{j<n} |z|^{n-1-j} (α_j + β_j E_sw), α_0 = 1, β_0 = 0
        S = _pow_round_up(abs_z, n - 1)
        for j = 1:n-1
            αj, βj = αβ[j]
            S = S ⊕₊ (_pow_round_up(abs_z, n - 1 - j) ⊗₊ (αj ⊕₊ (βj ⊗₊ E_sw)))
        end
        num_upper = (βn ⊗₊ R_w_coarse ⊗₊ E_sw) ⊕₊ S
        best = min(best, num_upper ⊘₊ denom_lower)
    end
    return best
end

# a single DFLY pair, as opposed to a vector of pairs for the iterates L, L², …
_is_pair(c::DFLYCoefficients) = true
_is_pair(c::Tuple{<:Real,<:Real}) = true
_is_pair(c::AbstractVector{<:Real}) = length(c) == 2
_is_pair(c) = false

@doc raw"""
    dfly_iterates(B::Basis, D::PwMap, n) -> Vector

!!! warning "Experimental"
    Its output is the input of the unpublished iterate version of Proposition A.7 in
    [`strong_resolvent_lift`](@ref); the pairs themselves are those of `basis_dfly`.

The DFLY pairs ``(α_j, β_j)`` of the iterates ``L^j``, ``j = 1, …, n``,
``\|L^j u\|_s \le α_j\|u\|_s + β_j\|u\|_{\mathrm{aux}}``: `basis_dfly(B, D_j)` for the map
``D_j = D∘⋯∘D`` (``j`` times), whose transfer operator is ``L^j``. The input of
[`strong_resolvent_lift`](@ref) with the iterates.
"""
function dfly_iterates(B::Basis, D::PwMap, n::Integer)
    n >= 1 || throw(ArgumentError("n must be ≥ 1, got $n"))
    out = Any[basis_dfly(B, D)]
    Dj = D
    for _ = 2:n
        Dj = D ∘ Dj
        push!(out, basis_dfly(B, Dj))
    end
    return out
end

@doc raw"""
    coarse_fine_weak_resolvent(B::Basis, D::Dynamic, abs_z, K_z;
                               N, M_k_weak=..., kwargs...)

!!! warning "The defaults are not the bounds of Proposition A.7"
    Three defaults are not the quantities the statement asks for, so a bound computed with them is
    not certified; pass them explicitly.
    - ``δ`` (``Δ_k``) defaults to `weak_projection_error(B)` ``= K_h``, a bound on
      ``\|P_h - I\|_{s\to w}``. The statement needs ``δ_k \ge \|L - L_k\|_{s\to w}``, which by
      [GalatoloEtAl2023; Lemma 3.5](@cite) is at most ``2K_h(C_w\|L\|_{w\to w} + \|L\|_{s\to s})``,
      ``C_w \ge \|P_h\|_w``.
    - The ``b`` of `basis_dfly` multiplies the ``L^1`` norm, the statement has ``\|u\|_w``: with
      the strong norm ``V(f) + \|f\|_w``, the constant is ``b + M_w``, ``M_w \ge \|L\|_{w\to w}``.
    - ``E_{s\to w} = 1`` holds for the strong norm ``V(f) + \|f\|_w``; it is not computed from the
      basis.
    Making ``δ`` and ``E_{s\to w}`` required and correcting ``b`` is planned for the next release,
    with the routine that lifts `certify_spectral_gap_discretized` to the transfer operator.

Float64 upper bound on the *fine* weak resolvent
``\mathcal{R}_w(z, L_k)`` of the finite-rank discretization, from
Proposition A.14 (DFLY appendix) of [Nisoli, "Certified spectral
approximation of transfer operators and the Gauss map"]:

```math
\mathcal{R}_w(z, L_k) \;\le\;
   \frac{S_N^{(k)}(z) + |z|^{-N}\,E_{s\to w}\,K(z)\,\bigl(a^N E_{k,w\to s} + b_N\bigr)}
        {1 - \widetilde{\beta}_N(z)},
```

```math
\widetilde{\beta}_N(z) \;:=\; |z|^{-N}\,\Delta_k\,K(z)\,
        \bigl(a^N E_{k,w\to s} + b_N\bigr),
\qquad
S_N^{(k)}(z) := \frac{1}{|z|}\sum_{\ell=0}^{N-1}\frac{\|L_k^{\ell}\|_w}{|z|^{\ell}}.
```

# Caller-supplied inputs
- `abs_z` — magnitude ``|z|``; must satisfy ``|z| > a`` for a useful bound.
- `K_z`   — upper bound on the *strong* resolvent
            ``\mathcal{R}_s(z, L)`` of the infinite-dimensional ``L`` at
            this ``z`` (typically from [`strong_resolvent_lift`](@ref) at
            a coarse level).
- `N`     — Laurent-truncation parameter, ≥ 1.

# Basis-derived defaults (override via keyword)
| paper / role       | default                                            |
|--------------------|----------------------------------------------------|
| ``a, b``           | `basis_dfly(B, D)`             |
| ``M_{\rm aux}``    | `1.0` (aux-norm contractivity of L; correct for    |
|                    | any L¹-preserving transfer operator with `aux = L¹`).|
| ``\Delta_k``       | `weak_projection_error(B)`                         |
| ``E_{s\to w}``     | `1.0`                                              |
| ``E_{k,w\to s}``   | `strong_weak_bound(B)` (the ``M_{1n}`` constant)   |
| ``M_k`` (for ``S_N^{(k)}``) | [`abstract_weak_norm_bound(B; …)`](@ref) |
|                    | (from `weak_by_strong_and_aux_bound` + DFLY). Pass |
|                    | a computed scalar or an `AbstractVector` of upper  |
|                    | bounds on ``[\|L_k^\ell\|_w]_{\ell=0}^{N-1}`` (e.g.|
|                    | `max.(1.0, powernormbounds(B, D))`) for a sharper sum. |

Internally `b` is multiplied by `M_2 = aux_weak_bound(B)` before being
fed into `b_N`, so the paper formula

```math
b_N = b \sum_{j=0}^{N-1} a^{N-1-j} M^j
```

is applied with `b ← b · M_2` and `M ← M_aux`. This is the iterated
(strong, weak) DFLY constant derived from the package's (strong, aux)
DFLY plus the aux-to-weak conversion — and stays bounded by
`b · M_2 / (1 - a)` when `M_aux = 1`.

A triple [`dfly_triple`](@ref) ``\|L_k^Nu\|_s \le CA^N\|u\|_s + B\|u\|_{\mathrm{aux}}``, stated
for ``L_k`` as the pair is in Assumption A.2, is used with ``a^N`` replaced by ``CA^N`` and
``b_N`` by ``B M_2`` (`M_aux` is not used): the proof of Proposition A.14 uses the DFLY
inequality only at the one ``N``, through Lemma A.13. The same holds for a vector of pairs ``(α_j, β_j)`` of the iterates
([`dfly_iterates`](@ref)), which must have at least ``N`` entries: ``a^N`` is replaced by
``α_N`` and ``b_N`` by ``β_N M_2``. The default `M_k_weak`,
[`abstract_weak_norm_bound`](@ref), needs a one-step pair; with a triple, pass `M_k_weak`.

Returns `Inf` when the perturbation condition
``\widetilde{\beta}_N(z) < 1`` fails (typically because ``N`` is too
small or the discretization is too coarse).

# Example
```julia
B = Ulam(1024)
D = mod1_dynamic(x -> 2 * x)
norms = powernormbounds(B, D)              # ‖Q^ℓ|_U‖_w sequence
M_k_seq = max.(1.0, norms)                 # whole-space upper bounds

# K_z certified at a coarse level via strong_resolvent_lift / a Schur
# resolvent bound on a contour.
R_w_fine = coarse_fine_weak_resolvent(B, D, abs_z, K_z;
                                       N = 8, M_k_weak = M_k_seq)
```
"""
function coarse_fine_weak_resolvent(
    B::Basis,
    D::Dynamic,
    abs_z::Real,
    K_z::Real;
    N::Integer,
    dfly_coefficients = basis_dfly(B, D),
    Δ_k::Real = weak_projection_error(B),
    E_sw::Real = 1.0,
    E_k_ws::Real = strong_weak_bound(B),
    M_aux::Real = 1.0,
    M_2::Real = aux_weak_bound(B),
    M_k_weak = abstract_weak_norm_bound(B; dfly_coefficients = dfly_coefficients),
)
    check_dfly_coefficients(B, D, dfly_coefficients)
    c = dfly_coefficients
    if c isa DFLYCoefficients && !isone(c.C)
        # a triple, assumed (as the pair is, Assumption A.2) for L_k as well as for L
        N ≥ 1 || throw(ArgumentError("N must be ≥ 1; got N = $N"))
        abs_z > 0 || throw(ArgumentError("abs_z must be > 0"))
        aN = Float64(c.C, RoundUp) ⊗₊ _pow_round_up(Float64(c.A, RoundUp), N)
        bN = Float64(c.B, RoundUp) ⊗₊ M_2
        return _coarse_fine_from_powers(abs_z, K_z, M_k_weak, aN, bN; Δ_k, E_sw, E_k_ws, N)
    end
    if !_is_pair(c)
        # the pairs (α_j, β_j) of the iterates L_k^j (dfly_iterates); A.14 needs the N-th
        N ≥ 1 || throw(ArgumentError("N must be ≥ 1; got N = $N"))
        abs_z > 0 || throw(ArgumentError("abs_z must be > 0"))
        length(c) >= N || throw(ArgumentError(
            "Prop A.14 at N = $N needs the DFLY pair of L^N; $(length(c)) iterates given"))
        foreach(p -> check_dfly_coefficients(B, D, p), c)
        αN, βN = c[N]
        aN = Float64(αN, RoundUp)
        bN = Float64(βN, RoundUp) ⊗₊ M_2
        return _coarse_fine_from_powers(abs_z, K_z, M_k_weak, aN, bN; Δ_k, E_sw, E_k_ws, N)
    end
    a, b = c
    b_eff = b ⊗₊ M_2
    return _coarse_fine_weak_resolvent_scalar(
        abs_z,
        K_z,
        M_k_weak;
        a = a,
        b = b_eff,
        M_aux = M_aux,
        Δ_k = Δ_k,
        E_sw = E_sw,
        E_k_ws = E_k_ws,
        N = N,
    )
end

@doc raw"""
    coarse_fine_weak_resolvent_auto_N(B::Basis, D::Dynamic, abs_z, K_z;
                                       μ=nothing, kwargs...)

Convenience wrapper applying Corollary A.16: choose

```math
N_k := \left\lceil\frac{\log E_{k,w\to s}}{|\log(a/\mu)|}\right\rceil,
```

where ``\mu \in (a, M)`` is a target spectral radius (defaulting to the
geometric mean ``\sqrt{aM}`` when not supplied). This is the truncation
depth that balances ``a^{N_k}`` against ``(\mu/M)^{N_k}`` in the bound.

Returns `(R_w_fine, N_k)`. Remaining keywords are forwarded to
[`coarse_fine_weak_resolvent`](@ref) and share its basis-interface
defaults.
"""
function coarse_fine_weak_resolvent_auto_N(
    B::Basis,
    D::Dynamic,
    abs_z::Real,
    K_z::Real;
    μ::Union{Real,Nothing} = nothing,
    dfly_coefficients = basis_dfly(B, D),
    Δ_k::Real = weak_projection_error(B),
    E_sw::Real = 1.0,
    E_k_ws::Real = strong_weak_bound(B),
    M_aux::Real = 1.0,
    M_2::Real = aux_weak_bound(B),
    M_k_weak = abstract_weak_norm_bound(B; dfly_coefficients = dfly_coefficients),
)
    check_dfly_coefficients(B, D, dfly_coefficients)
    _is_pair(dfly_coefficients) || throw(ArgumentError(
        "Corollary A.16 chooses N from a one-step DFLY pair; with the pairs of the iterates " *
        "call coarse_fine_weak_resolvent with N"))
    a, _ = dfly_coefficients
    # Cor. A.16's μ-range condition is `μ ∈ (a, M_aux)` in the iterated
    # (s, aux) DFLY — since M_aux = 1 by default and a < 1 by the LY
    # contraction, this is `μ ∈ (a, 1)`.
    0 < a < M_aux ||
        throw(ArgumentError("Cor. A.16 requires 0 < a < M_aux; got a = $a, M_aux = $M_aux"))
    μ_val = μ === nothing ? sqrt(a * M_aux) : Float64(μ)
    a < μ_val < M_aux ||
        throw(ArgumentError("μ must lie in (a, M_aux); got μ = $μ_val"))
    abs_z ≥ μ_val ||
        @warn("Cor. A.16 assumes |z| ≥ μ; got |z| = $abs_z < μ = $μ_val")

    denom = abs(log(a / μ_val))
    denom > 0 || throw(ArgumentError("log(a/μ) is zero — pick a ≠ μ"))
    N_k = max(1, Int(ceil(log(max(E_k_ws, 1.0)) / denom)))

    R = coarse_fine_weak_resolvent(
        B,
        D,
        abs_z,
        K_z;
        N = N_k,
        dfly_coefficients = dfly_coefficients,
        Δ_k = Δ_k,
        E_sw = E_sw,
        E_k_ws = E_k_ws,
        M_aux = M_aux,
        M_2 = M_2,
        M_k_weak = M_k_weak,
    )
    return (R, N_k)
end

@doc raw"""
    projector_distance_bound(B_coarse, B_fine, D, Q_coarse, Q_fine, radius;
                              eigenvalue = 1.0, samples = 256, N, kwargs...)

!!! warning "The defaults are not the bounds of Proposition A.7"
    Three defaults are not the quantities the statement asks for, so a bound computed with them is
    not certified; pass them explicitly.
    - ``δ`` (``Δ_k``) defaults to `weak_projection_error(B)` ``= K_h``, a bound on
      ``\|P_h - I\|_{s\to w}``. The statement needs ``δ_k \ge \|L - L_k\|_{s\to w}``, which by
      [GalatoloEtAl2023; Lemma 3.5](@cite) is at most ``2K_h(C_w\|L\|_{w\to w} + \|L\|_{s\to s})``,
      ``C_w \ge \|P_h\|_w``.
    - The ``b`` of `basis_dfly` multiplies the ``L^1`` norm, the statement has ``\|u\|_w``: with
      the strong norm ``V(f) + \|f\|_w``, the constant is ``b + M_w``, ``M_w \ge \|L\|_{w\to w}``.
    - ``E_{s\to w} = 1`` holds for the strong norm ``V(f) + \|f\|_w``; it is not computed from the
      basis.
    Making ``δ`` and ``E_{s\to w}`` required and correcting ``b`` is planned for the next release,
    with the routine that lifts `certify_spectral_gap_discretized` to the transfer operator.

Float64 upper bound on the *Riesz projector distance*
``\|P_L - P_{L_{\rm fine}}\|_{s \to w}`` for the spectral projector
onto the eigenspace of ``L`` and ``L_{\rm fine}`` enclosed by the small
circle

```math
\Gamma = \{ z \in \mathbb{C} : |z - \mathrm{eigenvalue}| = r \}.
```

Combines Lemma A.11 (strong-to-weak resolvent perturbation) with the
contour-integral representation of the Riesz projector:

```math
\| P_L - P_{L_{\rm fine}} \|_{s \to w}
   \;\le\; \frac{\ell(\Gamma)}{2\pi}
   \sup_{z \in \Gamma} \mathcal{R}_w(z, L_{\rm fine}) \,\delta_{\rm fine}\, \mathcal{R}_s(z, L)
   \;=\; r \cdot
   \sup_{z \in \Gamma} \mathcal{R}_w(z, L_{\rm fine}) \,\delta_{\rm fine}\, K(z).
```

# How the pieces are obtained
The strategy is the coarse-fine one: validated certification is done on
the **coarse** matrix only (small enough for cheap Schur), and both
fine-level quantities are then propagated.

- `CertifScripts.run_certification` on the coarse operator ``L + e\,w`` in the
  ``L^2(dx)`` norm of the span (`operator_ballmatrix`, conjugated by `l2_gram_factor`), with a
  `CertifScripts.CertificationCircle` of radius `r` centred
  at `eigenvalue` gives ``\sup_{z \in \Gamma} \mathcal{R}_w(z, L_{\rm coarse})``.
- ``K(z) := \mathcal{R}_s(z, L)`` is obtained from the coarse weak
  resolvent via [`strong_resolvent_lift`](@ref) (Prop A.7), evaluated
  at the worst contour magnitude ``|z|_{\min} = |\text{eigenvalue}| - r``.
- ``\sup_{z \in \Gamma} \mathcal{R}_w(z, L_{\rm fine})`` is propagated
  to the fine level via [`coarse_fine_weak_resolvent`](@ref) (Prop A.14),
  also at the worst contour magnitude.
- ``\delta_{\rm fine}`` is `weak_projection_error(B_fine)`.

This way `CertifScripts` is run only on the coarse matrix; the fine
level is reached entirely by the propagation pipeline.

# Inputs
- `B_coarse, B_fine` — coarse and fine `Basis` (same family).
- `D::Dynamic`        — the dynamic.
- `Q_coarse, Q_fine`  — `DiscretizedOperator(B, D)` for each level.
- `radius`            — circle radius `r`; must satisfy
                        `0 < r < |eigenvalue|` and in practice
                        `r < 1 − λ₂` (else Γ encloses extra spectrum).
- `eigenvalue::Number` — circle centre (default `1.0`).
- `samples::Integer`   — number of contour samples for `CertifScripts`
                         (default 256).
- `N::Integer`         — Laurent-truncation depth for Prop A.14.
- `M_k_weak`           — bound on ``\|L_{\rm fine}\|_w`` (default
                         `upper_bound_L2_opnorm` of the fine ``L + e\,w`` in the same coordinates).
- Remaining kwargs (`M_aux`, `M_2`, `Δ_k`, `E_sw`, `E_k_ws`,
  `dfly_coefficients`, `schur_data`) are forwarded — see
  [`coarse_fine_weak_resolvent`](@ref).

# Connection to the eigenvector distance
For an L¹-preserving transfer operator with simple eigenvalue 1, both
Riesz projectors are rank-1 of the form ``P f = v\,\langle\ell, f\rangle``
where ``\ell`` is the integral functional. Hence

```math
\|P_L - P_{L_{\rm fine}}\|_{s \to w}
   \;=\; \|v - v_{\rm fine}\|_w \cdot \|\ell\|_{s \to \mathbb{R}},
```

so the projector-distance bound translates directly into a bound on the
invariant-measure distance up to the factor ``\|\ell\|_{s\to\mathbb R}``
(typically ≤ 1 for the integral functional on regular spaces).

Returns a named tuple with `projector_distance`, `R_w_coarse`, `K_z`,
`R_w_fine`, `δ_k`, `radius`, and the underlying `cert`/`schur_data`.
If Prop A.7 or A.14 fails to close, `projector_distance` is `Inf`.
"""
function projector_distance_bound(
    B_coarse::Basis,
    B_fine::Basis,
    D::Dynamic,
    Q_coarse::DiscretizedOperator,
    Q_fine::DiscretizedOperator,
    radius::Real;
    eigenvalue::Number = 1.0,
    samples::Integer = 256,
    N::Integer,
    schur_data = nothing,
    M_k_weak::Union{Real,AbstractVector,Nothing} = nothing,
    M_aux::Real = 1.0,
    M_2::Real = aux_weak_bound(B_fine),
    Δ_k::Real = weak_projection_error(B_fine),
    E_sw::Real = 1.0,
    E_k_ws::Real = strong_weak_bound(B_fine),
    dfly_coefficients = basis_dfly(B_fine, D),
)
    check_dfly_coefficients(B_fine, D, dfly_coefficients)
    radius > 0 ||
        throw(ArgumentError("radius must be > 0; got radius = $radius"))
    abs_eig = abs(eigenvalue)
    abs_z_min = abs_eig - radius
    abs_z_min > 0 ||
        throw(ArgumentError(
            "radius must be < |eigenvalue| = $abs_eig; got radius = $radius",
        ))

    # The weak resolvent is that of the full operator L + e w, in the L² norm of the span:
    # the ℓ² resolvent of R (L + e w) R⁻¹, R the Gram factor (`l2_gram_factor`). Until
    # 2026-11-30 this was the ℓ² resolvent of Q.L, without the correction e w and without the
    # Gram matrix, whatever the weak norm of the basis.
    for Bx in (B_coarse, B_fine)
        weak_norm(Bx) in (L2, L2μ) || throw(ArgumentError(
            "projector_distance_bound certifies the resolvent in L²; the weak norm of " *
            "$(typeof(Bx)) is $(weak_norm(Bx))"))
    end
    BM_coarse = _conjugate(operator_ballmatrix(Q_coarse), l2_gram_factor(B_coarse))
    sd = schur_data === nothing ?
         CertifScripts.compute_schur_and_error(BM_coarse) : schur_data
    circle = CertifScripts.CertificationCircle(
        Complex{Float64}(eigenvalue), radius; samples = samples,
    )
    cert = CertifScripts.run_certification(BM_coarse, circle; schur_data = sd)
    R_w_coarse = cert.resolvent_original

    K_z = strong_resolvent_lift(
        B_coarse, D, abs_z_min, R_w_coarse;
        dfly_coefficients = dfly_coefficients,
        δ = weak_projection_error(B_coarse),
        E_sw = E_sw,
    )
    isfinite(K_z) || return (
        projector_distance = Inf, R_w_coarse = R_w_coarse, K_z = K_z,
        R_w_fine = Inf, δ_k = Δ_k, radius = radius,
        cert = cert, schur_data = sd,
    )

    M_k_used = M_k_weak === nothing ?
               upper_bound_L2_opnorm(
                   _conjugate(operator_ballmatrix(Q_fine), l2_gram_factor(B_fine))) : M_k_weak
    R_w_fine = coarse_fine_weak_resolvent(
        B_fine, D, abs_z_min, K_z;
        N = N,
        dfly_coefficients = dfly_coefficients,
        Δ_k = Δ_k,
        E_sw = E_sw,
        E_k_ws = E_k_ws,
        M_aux = M_aux,
        M_2 = M_2,
        M_k_weak = M_k_used,
    )
    isfinite(R_w_fine) || return (
        projector_distance = Inf, R_w_coarse = R_w_coarse, K_z = K_z,
        R_w_fine = Inf, δ_k = Δ_k, radius = radius,
        cert = cert, schur_data = sd,
    )

    proj_dist = radius ⊗₊ R_w_fine ⊗₊ Δ_k ⊗₊ K_z

    return (
        projector_distance = proj_dist,
        R_w_coarse = R_w_coarse,
        K_z = K_z,
        R_w_fine = R_w_fine,
        δ_k = Δ_k,
        radius = radius,
        cert = cert,
        schur_data = sd,
    )
end

###############################################################################
# The resolvent at 1 on the mean-zero subspace, two-norm case with the L¹ norm in the
# second term: Proposition prop:bridge of the Diffusion paper (Appendix B), in interval
# arithmetic, and the bound on a fixed point of lem:h-bound.  The weak resolvent enters
# only through R̄, the bound of lem:resolvent-V0 on (I - Q_N)^{-1} on mean-zero functions
# (for an orthogonal projection, max{1, R_N}, R_N the resolvent of the Galerkin matrix on
# U_N^0, e.g. l2_resolvent_bound_average_zero).
###############################################################################

export two_norm_resolvent_lift, two_norm_fixed_point_bound

@doc raw"""
    two_norm_resolvent_lift(A, B, Rbar, δ; E_sw, T = Float64) -> (D = D_N, R = R_s or nothing)

Proposition prop:bridge of the Diffusion paper, with its last step written for a strong norm
that need not dominate the weak one.  Assume ``\|f\|_s \le \|f\| + V(f)`` for ``f`` of mean
zero, ``V(f) \le \|f\|_s``, ``\|f\| \le E_{s\to w}\|f\|_s`` and ``\|f\|_{L^1} \le \|f\|``; the
Lasota–Yorke inequality ``V(Lf) \le AV(f) + B\|f\|_{L^1}`` with ``0 \le A < 1``;
``δ \ge \|L - Q_N\|_{\mathcal B_s\to\mathcal B_w}`` for an ``\ell``-preserving discretisation
``Q_N``; and ``\bar R`` with ``\|(I - Q_N)^{-1}g\| \le \bar R\|g\|`` for ``g`` of mean zero.  If
```math
D_N := (1 - A)(1 - \bar Rδ) - B\bar Rδ > 0,
```
then ``I - L`` is invertible on ``V_0\cap\mathcal B_s`` and
```math
R_s \le \frac{1}{1 - A}\Bigl(\frac{(1 - A + B)\,\bar R\,\bigl((1 - A)E_{s\to w} + δ\bigr)}{D_N} + 1\Bigr).
```
Proof: for ``u`` of mean zero and ``f = (I - L)u``, ``x := \|u\|``, ``y := V(u)``:
``(I - Q_N)u = f + (L - Q_N)u`` gives ``x \le \bar R(\|f\| + δ(x + y))``, and ``u = Lu + f``
gives ``y \le (Bx + V(f))/(1 - A)``; inserting the second in the first,
``D_Nx \le \bar R((1 - A)\|f\| + δV(f)) \le \bar R((1 - A)E_{s\to w} + δ)\|f\|_s``, and
``\|u\|_s \le x + y \le ((1 - A + B)x + V(f))/(1 - A)``.  Injectivity follows with ``f = 0``,
invertibility from the essential spectral radius ``\le A``.  Only the inequality for ``L`` is
used, none for ``Q_N``.

For ``\|f\|_s = \|f\|_{L^1} + V(f)`` in the two-norm case of the paper,
``E_{s\to w} = \max\{S_1, S_2\}``: 1 on the Fourier strip, ``(1 - ρ^{-2})^{-1/2}`` for the
Legendre seminorm of lem:legendre-two-norms.  The form ``\max\{1 - A, δ\}`` that the paper's
statement has in place of ``(1 - A)E_{s\to w} + δ`` holds when ``\|f\| + V(f) \le \|f\|_s``,
i.e. for ``\|f\|_s = \|f\| + V(f)``, and not for the ``L^1`` norm.

`E_sw` has no default.  Returned as intervals of type `T`; `R` is `nothing` when ``D_N > 0``
is not certified.
"""
function two_norm_resolvent_lift(A, B, Rbar, δ; E_sw, T = Float64)
    Ai, Bi, Ri, δi = as_interval(T, A), as_interval(T, B), as_interval(T, Rbar), as_interval(T, δ)
    Ei = as_interval(T, E_sw)
    0 <= inf(Ai) && sup(Ai) < 1 || throw(ArgumentError("need 0 ≤ A < 1"))
    D = (1 - Ai) * (1 - Ri * δi) - Bi * Ri * δi
    inf(D) > 0 || return (D = D, R = nothing)
    R = ((1 - Ai + Bi) * Ri * ((1 - Ai) * Ei + δi) / D + 1) / (1 - Ai)
    return (D = D, R = R)
end

@doc raw"""
    two_norm_fixed_point_bound(A, B; T = Float64) -> Interval

lem:h-bound of the Diffusion paper: in the setting of [`two_norm_resolvent_lift`](@ref), a
fixed point ``u = Lu`` has ``V(u) \le AV(u) + B\|u\|_{L^1}``, so
``\|u\|_s \le (1 + B/(1 - A))\|u\|_{L^1}``; for the invariant density, ``\|h\|_{L^1} = 1``.
"""
function two_norm_fixed_point_bound(A, B; T = Float64)
    Ai, Bi = as_interval(T, A), as_interval(T, B)
    0 <= inf(Ai) && sup(Ai) < 1 || throw(ArgumentError("need 0 ≤ A < 1"))
    return 1 + Bi / (1 - Ai)
end
