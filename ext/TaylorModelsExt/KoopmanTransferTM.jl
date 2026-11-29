# One step of the Koopman operator f ↦ f∘T and of the transfer operator L on
# CellTaylorModels, for a full-branch circle map; documented in src/CellTaylorModels.jl.
#
# Both steps cut each output cell J into pieces on which the operator is given by one
# input cell model (and, for L, one branch per term), form a Taylor model on each piece,
# and refit the pieces onto J with `refit`: one polynomial on J and a remainder covering
# every piece.

import RigorousInvariantMeasures: cell_taylor_models, koopman_step, koopman_iterate
import RigorousInvariantMeasures: transfer_step, cell_models_integral
using RigorousInvariantMeasures: CellTaylorModels, is_full_branch

_cell(::Type{T}, N, i) where {T} =
    (interval(T, i - 1) / interval(T, N), interval(T, i) / interval(T, N))
_cell_hull(::Type{T}, N, i) where {T} = hull(_cell(T, N, i)...)
_cell_centre(::Type{T}, N, i) where {T} = interval(T, mid(_cell_hull(T, N, i)))

function cell_taylor_models(f, N::Integer, p::Integer; T = Float64)
    N >= 1 && p >= 0 || throw(ArgumentError("need N ≥ 1 and p ≥ 0, got N = $N, p = $p"))
    models = [f(TaylorModel1(p, _cell_centre(T, N, i), _cell_hull(T, N, i))) for i = 1:N]
    return CellTaylorModels{T,eltype(models)}(N, p, models)
end

function _require_full_branch_circle_tm(D)
    D isa PwMap{<:OnCircle} && is_full_branch(D) && return nothing
    throw(ArgumentError(
        "need a full-branch circle map (PwMap{OnCircle}, see CircleMap); got $(typeof(D))"))
end

# The polynomial P(s), s = x - x0, rewritten in s' = x - x1: P(s' + (x1 - x0)), each
# coefficient an enclosure.
_recentre(P::Taylor1, x0, x1) = TaylorSeries.evaluate(P, Taylor1([x1 - x0, one(x0)], get_order(P)))

# The range of the polynomial E over s ∈ S, by Horner's rule in interval arithmetic.
function _poly_range(E::Taylor1, S::Interval)
    n = get_order(E)
    v = E[n]
    for j = (n-1):-1:0
        v = v * S + E[j]
    end
    return v
end

@doc raw"""
    refit(pieces, J, xJ, p) -> TaylorModel1

One Taylor model of order `p` on `J`, expanded at `xJ`, from `pieces`, a list of
`(piece = K, model = M)` whose pieces cover `J`, `M` a model on `K`.  The polynomial ``Q`` is
that of the piece containing `xJ`, rewritten in ``x - x_J``.  For every piece ``K`` with model
``(P_K, Δ_K)`` at ``x_K``, ``P_K(x - x_K) = \tilde P_K(x - x_J)`` with ``\tilde P_K`` the
rewritten polynomial (coefficients enclosed), so for ``x \in K``
``f(x) - Q(x - x_J) \in (\tilde P_K - Q)(K - x_J) + Δ_K``, the range of the difference
enclosed by Horner's rule.  The remainder is the hull of these over the pieces.  The choice
of ``Q`` is free; this is the step to change for another refit.
"""
function refit(pieces, J::Interval, xJ::Interval, p::Integer)
    centre = nothing
    for q in pieces
        if inf(q.piece) <= inf(xJ) && sup(xJ) <= sup(q.piece)
            centre = q
            break
        end
    end
    centre === nothing && (centre = pieces[argmax([diam(q.piece) for q in pieces])])
    Q = _recentre(polynomial(centre.model), expansion_point(centre.model), xJ)
    Δ = emptyinterval(xJ)
    for q in pieces
        Pt = _recentre(polynomial(q.model), expansion_point(q.model), xJ)
        Δ = hull(Δ, _poly_range(Pt - Q, q.piece - xJ) + remainder(q.model))
    end
    return TaylorModel1(Q, Δ, xJ, J)
end

# the cell whose closed cell contains Y, for Y already in [0, 1]
function _containing_cell(F::CellTaylorModels{T}, Y::Interval) where {T}
    for i = 1:F.N
        C = _cell_hull(T, F.N, i)
        inf(C) <= inf(Y) && sup(Y) <= sup(C) && return i
    end
    return nothing
end

# the range of f on Y ⊆ [0, 1] (Y may meet several cells): hull of the cell models on the
# parts of Y in their cells
function _range_on(F::CellTaylorModels{T}, Y::Interval) where {T}
    V = emptyinterval(Y)
    for i = 1:F.N
        Yi = intersect_interval(Y, _cell_hull(T, F.N, i))
        isempty_interval(Yi) && continue
        M = F.models[i]
        V = hull(V, M(Yi - expansion_point(M)))
    end
    return V
end

@doc raw"""
    koopman_step(D, F; ϵ = 0.0, max_iter = 100)

The argument, for one output cell ``J``.  The cuts are the preimages, under every branch, of
the mesh points ``0, 1/N, \dots, 1`` (RIM `preimage` enclosures); they include the endpoints
of the branch domains, the preimages of ``0`` and ``1``.  `J` is cut at those that meet it
(the cut of `TransferTaylorModels.jl`): on a piece ``K`` that is not a sliver the open interval
between two true preimages contains ``K``, so ``K`` lies in one branch domain and ``T(K)``,
reduced by one integer ``k``, lies in one input cell ``C_q``; both are read off at the
midpoint of ``K`` and checked.  There ``f(T(x)) = P_q(T(x) - k - x_q) + δ(x)``,
``δ(x) \in Δ_q``, and the model of ``f\circ T`` on ``K`` is ``P_q`` evaluated on the
Taylor model of ``T - k - x_q`` on ``K`` (the branch evaluated on `TaylorModel1(p, mid K, K)`),
plus ``Δ_q``.  On a sliver ``S``, the part of ``J`` inside a non-thin cut enclosure, the model
is the constant hull of the ranges of the input models on ``T(S \cap \mathrm{dom})`` modulo 1,
over the branches whose domain meets ``S``.  The pieces are then refitted onto ``J`` by
`refit`.
"""
function koopman_step(D::PwMap, F::CellTaylorModels{T}; ϵ = 0.0, max_iter = 100) where {T}
    _require_full_branch_circle_tm(D)
    N, p = F.N, F.p
    brs = branches(D)
    mesh = [interval(T, j) / interval(T, N) for j = 0:N]
    cuts = [preimage(y, br; ϵ, max_iter) for br in brs for y in mesh]
    models = map(1:N) do i
        J, xJ = _cell_hull(T, N, i), _cell_centre(T, N, i)
        pieces = map(_cut_pieces(J, cuts)) do (K, sliver)
            if sliver
                V = emptyinterval(K)
                for br in brs
                    X = intersect_interval(K, hull(br.X...))
                    isempty_interval(X) && continue
                    for Y in RigorousInvariantMeasures._pieces_mod1(br.f(X))
                        V = hull(V, _range_on(F, Y))
                    end
                end
                return (piece = K, model = _constant_model(V, K, p))
            end
            xK = _c(K, mid(K))
            b = findfirst(br -> inf(hull(br.X...)) <= inf(K) && sup(K) <= sup(hull(br.X...)), brs)
            b === nothing && error("the piece $K lies in no branch domain; this should not happen")
            br = brs[b]
            Tm = br.f(xK)
            k = floor(mid(Tm))
            q = _containing_cell(F, Tm - _c(K, k))
            q === nothing && error("T($xK) is not certified inside one cell; this should not happen")
            M = F.models[q]
            TK = br.f(TaylorModel1(p, xK, K)) - _c(K, k) - expansion_point(M)
            return (piece = K, model = M(TK) + remainder(M))
        end
        refit(pieces, J, xJ, p)
    end
    return CellTaylorModels{T,eltype(models)}(N, p, models)
end

function koopman_iterate(D::PwMap, F::CellTaylorModels, n::Integer; kwargs...)
    out = typeof(F)[]
    G = F
    for _ = 1:n
        G = koopman_step(D, G; kwargs...)
        push!(out, G)
    end
    return out
end

@doc raw"""
    transfer_step(D, F; ϵ = 0.0, max_iter = 100, newton_steps = 20)

The argument, for one output cell ``J`` and one branch ``T_b`` with inverse ``τ_b``.  ``J`` is
cut at the images ``T_b(c)`` of the mesh points ``c`` in the branch domain; on a piece that is
not a sliver ``τ_b`` maps it into one input cell, and the term ``f(τ_b)\,|τ_b'|`` is the input
model on the Taylor model of ``τ_b`` from the mean-value Newton step of
`transfer_taylor_model`, times ``\pm 1/T_b'(τ_b)``; on a sliver it is the constant model of
`TransferTaylorModels.jl`.  These are `_branch_term` of that file, with ``f`` read as one
continuity piece ``[0, 1]`` (a full-branch circle map and a continuous ``f``).  The pieces of
each branch are refitted onto ``J`` by `refit` and the branch models summed.
"""
function transfer_step(D::PwMap, F::CellTaylorModels{T}; ϵ = 0.0, max_iter = 100,
                       newton_steps::Integer = 20) where {T}
    _require_full_branch_circle_tm(D)
    N, p = F.N, F.p
    Fc = (piece = hull(interval(T, 0), interval(T, 1)),
          cells = [(piece = _cell_hull(T, N, i), model = F.models[i]) for i = 1:N])
    mesh = [interval(T, j) / interval(T, N) for j = 0:N]
    models = map(1:N) do i
        J, xJ = _cell_hull(T, N, i), _cell_centre(T, N, i)
        S = nothing
        for br in branches(D)
            dom = hull(br.X...)
            bounds = [br.f(c) for c in mesh if inf(dom) <= inf(c) && sup(c) <= sup(dom)]
            pieces = [(piece = K,
                       model = _branch_term(br, Fc, K, sliver, p, ϵ, max_iter, newton_steps))
                      for (K, sliver) in _cut_pieces(J, bounds)]
            Mb = refit(pieces, J, xJ, p)
            S = S === nothing ? Mb : S + Mb
        end
        S
    end
    return CellTaylorModels{T,eltype(models)}(N, p, models)
end

# ∫_a^b P(x - x0) dx = Σ_j P_j ((b - x0)^{j+1} - (a - x0)^{j+1})/(j + 1), plus Δ (b - a)
function cell_models_integral(F::CellTaylorModels{T}) where {T}
    total = interval(T, 0)
    for i = 1:F.N
        a, b = _cell(T, F.N, i)
        M = F.models[i]
        P, x0 = polynomial(M), expansion_point(M)
        for j = 0:get_order(P)
            total += P[j] * ((b - x0)^(j + 1) - (a - x0)^(j + 1)) / interval(T, j + 1)
        end
        total += remainder(M) * (b - a)
    end
    return total
end
