###############################################################################
# Periodic Hermite splines on the circle, and the transfer operators L_p and the Koopman
# operator applied to them through their nodal jets
#
# * `HermiteSpline(nodes, J)`: the C^m function on [0, 1]/{0 ~ 1} that on each cell is the
#   polynomial of degree 2m + 1 with the given jets of order m at the two end nodes;
# * `hermite_jet(s, y, p)`: certified jet of order p of s at a point or interval;
# * `transfer_spline(D, s; power)`: the spline with the same nodes whose nodal jets enclose
#   those of L_p s, from `transfer_jet`;
# * `koopman_spline(D, s)`: the same for s∘T.
#
# The arithmetic is Interval{T} for any float type T (Float64, BigFloat).
#
# checked: spline_jet -- the routine of that name in src/MatrixFree.jl is for PeriodicSpline (degree k from a piecewise constant k-th derivative, Interval{Float64} only), in a file that is untracked and not included, so it cannot be called or extended from here
# checked: _require_full_branch_circle -- same file, not included; the check here is _require_full_branch_circle_map
###############################################################################

export HermiteSpline, hermite_jet, spline_order, spline_nodes, transfer_spline, koopman_spline

@doc raw"""
    HermiteSpline(nodes::AbstractVector{Interval{T}}, J::AbstractMatrix{Interval{T}})
    HermiteSpline(J::AbstractMatrix{Interval{T}})          # uniform nodes i/n

A periodic Hermite spline ``s`` on the circle ``[0,1]/\{0\sim1\}``.  `nodes` are enclosures
of ``0 = x_0 < x_1 < \dots < x_n = 1`` (length ``n + 1``; the first and last must contain 0
and 1) and `J` is ``n \times (m + 1)``: `J[i, j+1]` contains ``s^{(j)}(x_{i-1})/j!``,
``0 \le j \le m``, the Taylor coefficients as in [`transfer_jet`](@ref).  The jets at
``x_n = 1`` are those at ``x_0``.  For the uniform constructor ``x_i = i/n``, each node the
enclosure `interval(T, i) / interval(T, n)`.

On the cell ``[x_{i-1}, x_i]``, of length ``h``, ``s(x) = \sum_{q=0}^{2m+1} c_q t^q`` with
``t = (x - x_{i-1})/h``, the unique polynomial of degree ``2m + 1`` with the jets of order
``m`` at both ends; so ``s`` is ``C^m`` on the circle.  With ``a_j``, ``b_j`` the Taylor
coefficients at the left and right node, the conditions are, for ``0 \le j \le m``,
``c_j = h^ja_j`` and ``\sum_{q=j}^{2m+1}\binom{q}{j}c_q = h^jb_j``.  The second set, for the
unknowns ``c_{m+1}, \dots, c_{2m+1}``, has the integer matrix
``M_{jr} = \binom{m+1+r}{j}``, ``0 \le j, r \le m``, invertible since the Hermite
interpolation problem has a unique solution; its inverse is computed exactly in
`Rational{BigInt}` and each entry enclosed by `interval(T, ·)`.  The coefficients `C[i, q+1]`
are then enclosures of the true ``c_q``, formed in `Interval{T}` from the enclosures of the
nodes and of the jets.
"""
struct HermiteSpline{T<:Real}
    nodes::Vector{Interval{T}}
    m::Int
    J::Matrix{Interval{T}}
    C::Matrix{Interval{T}}
end

spline_order(s::HermiteSpline) = s.m
spline_nodes(s::HermiteSpline) = s.nodes
_ncells(s::HermiteSpline) = size(s.J, 1)

# inverse of M_{jr} = binom(m + 1 + r, j), 0 ≤ j, r ≤ m, exactly in Rational{BigInt}
_hermite_inverse(m::Integer) =
    inv([Rational{BigInt}(binomial(big(m + 1 + r), j)) for j = 0:m, r = 0:m])

function HermiteSpline(nodes::AbstractVector{Interval{T}}, J::AbstractMatrix{Interval{T}}) where {T}
    n, m1 = size(J)
    m = m1 - 1
    m >= 0 || throw(ArgumentError("the jets need at least one column"))
    length(nodes) == n + 1 || throw(ArgumentError(
        "need n + 1 = $(n + 1) nodes for $n rows of jets, got $(length(nodes))"))
    in_interval(0, nodes[1]) && in_interval(1, nodes[end]) ||
        throw(ArgumentError("the first and last nodes must contain 0 and 1"))
    for i = 1:n
        sup(nodes[i]) < inf(nodes[i+1]) || throw(ArgumentError(
            "the nodes $(nodes[i]) and $(nodes[i+1]) are not certified increasing"))
    end
    Minv = [interval(T, x) for x in _hermite_inverse(m)]
    C = Matrix{Interval{T}}(undef, n, 2m + 2)
    for i = 1:n
        h = nodes[i+1] - nodes[i]
        ir = i == n ? 1 : i + 1
        c = [h^j * J[i, j+1] for j = 0:m]
        r = [h^j * J[ir, j+1] - sum(interval(T, binomial(q, j)) * c[q+1] for q = j:m)
             for j = 0:m]
        C[i, 1:(m+1)] .= c
        C[i, (m+2):(2m+2)] .= Minv * r
    end
    return HermiteSpline{T}(collect(nodes), m, Matrix(J), C)
end

HermiteSpline(J::AbstractMatrix{Interval{T}}) where {T} =
    HermiteSpline([interval(T, i) / interval(T, size(J, 1)) for i = 0:size(J, 1)], J)

# jet of order p of the polynomial of cell i on Y, a part of the cell's closed hull
function _hermite_cell_jet(s::HermiteSpline{T}, i::Integer, Y::Interval{T}, p::Integer) where {T}
    a, h = s.nodes[i], s.nodes[i+1] - s.nodes[i]
    t = Taylor1([(Y - a) / h, inv(h)], p)
    P = Taylor1([s.C[i, end]], p)
    for q = (2s.m+1):-1:1
        P = P * t + s.C[i, q]
    end
    return P
end

@doc raw"""
    hermite_jet(s::HermiteSpline{T}, y, p) -> Taylor1{Interval{T}}

Certified jet of order `p` of ``s`` on the point or interval `y`, read modulo 1: for every
``y`` in it the coefficient of ``u^j`` contains ``s^{(j)}(y)/j!``.  On each cell that `y`
meets, the cell taken closed with its endpoint enclosures, ``[\inf x_{i-1}, \sup x_i]``, the
cell polynomial is expanded on the part ``Y_i`` of `y` in it, in the variable
``t = (Y_i - x_{i-1})/h + u/h``, by Horner's rule on `Taylor1`; the jets of the cells are
joined by hull.  Every ``y`` lies in the true cell of one of them, and for ``p \le m`` the
true jets of the two cells at a node agree, so the hull encloses the jet of ``s``.  For
``p > m`` the jet of ``s`` exists only inside a cell, and `y` must meet no node enclosure
(`ArgumentError` otherwise).  A real `y` is read as `interval(T, y)`.
"""
function hermite_jet(s::HermiteSpline{T}, y, p::Integer) where {T}
    p >= 0 || throw(ArgumentError("need p ≥ 0, got $p"))
    Y = y isa Interval ? interval(T, inf(y), sup(y)) : interval(T, y)
    J = nothing
    for Yp in _pieces_mod1(Y)
        if p > s.m && any(x -> !isempty_interval(intersect_interval(Yp, x)), s.nodes)
            throw(ArgumentError(
                "the jet of order $p > m = $(s.m) is not defined at the node met by $Yp"))
        end
        for i = 1:_ncells(s)
            Yc = intersect_interval(Yp, hull(s.nodes[i], s.nodes[i+1]))
            isempty_interval(Yc) && continue
            Jc = _hermite_cell_jet(s, i, Yc, p).coeffs
            J = J === nothing ? Jc : hull.(J, Jc)
        end
    end
    return Taylor1(J, p)
end

# s(z) for a Taylor1 z: the jet of s on z[0] composed with z - z[0], which has zero constant
# term; for every true z with constant term in z[0] this encloses the series of s(z)
function (s::HermiteSpline)(z::Taylor1)
    J = hermite_jet(s, z[0], TaylorSeries.get_order(z))
    Δ = copy(z)
    Δ[0] = zero(z[0])
    return TaylorSeries.evaluate(J, Δ)
end
(s::HermiteSpline)(y::Union{Real,Interval}) = hermite_jet(s, y, 0)[0]

function _require_full_branch_circle_map(D)
    D isa PwMap{<:OnCircle} && is_full_branch(D) && return nothing
    throw(ArgumentError(
        "need a full-branch circle map (PwMap{OnCircle}, see CircleMap); got $(typeof(D))"))
end

@doc raw"""
    transfer_spline(D::PwMap, s::HermiteSpline; power = 1, ϵ = 0.0, max_iter = 100)
        -> HermiteSpline

The spline with the nodes and the order ``m`` of `s` whose nodal jets enclose those of
``L_ps``, ``(L_ps)(y) = \sum_τ s(τ(y))\,|τ'(y)|^p``, ``p`` = `power`; ``L_1 = L``.  `D` must
be a full-branch circle map.  Each row is [`transfer_jet`](@ref) of order ``m`` at the node,
with `s` evaluated on `Taylor1` arguments through [`hermite_jet`](@ref); its hypotheses are
those of `transfer_jet`, with `s` of class ``C^m`` and each branch of class ``C^{m+1}``.  The
result is the Hermite interpolant of ``L_ps`` at the nodes, not ``L_ps`` itself.

With `project = :mid` the result is `(spline, radii)`: the spline whose nodal jets are the
midpoints of those enclosures, thin intervals, and the ``n \times (m + 1)`` matrix `radii`
with `radii[i, j+1]` an upper bound on the distance from that midpoint to the true Taylor
coefficient of ``L_ps`` at the node, `sup(abs(J - mid J))` in interval arithmetic.  The midpoint spline is a
function in its own right, the Hermite interpolant of the midpoints.
"""
function transfer_spline(D::PwMap, s::HermiteSpline{T}; power::Integer = 1, ϵ = 0.0,
                         max_iter = 100, project::Symbol = :interval) where {T}
    _require_full_branch_circle_map(D)
    n, m = _ncells(s), s.m
    J = Matrix{Interval{T}}(undef, n, m + 1)
    for i = 1:n
        J[i, :] .= transfer_jet(D, s, s.nodes[i], m; power, ϵ, max_iter).coeffs
    end
    return _project_jets(s.nodes, J, project)
end

@doc raw"""
    koopman_spline(D::PwMap, s::HermiteSpline) -> HermiteSpline

The spline with the nodes and the order ``m`` of `s` whose nodal jets enclose those of
``s \circ T``.  `D` must be a full-branch circle map with `circle_smooth_of_order(D, m)`
(see [`CircleMap`](@ref)), so that ``s\circ T`` is ``C^m`` on the circle.  At a node ``x``,
for each branch whose closed domain meets the enclosure of ``x``, the branch is evaluated on
`Taylor1([x, 1], m)`, which encloses the jet of ``T`` at ``x``, and composed with ``s`` read
modulo 1 (`s(::Taylor1)`); the jets from the branches are joined by hull.  At a breakpoint
both branches give the jet of the circle map ``T``, by the ``C^m`` hypothesis.  The result
is the Hermite interpolant of ``s\circ T`` at the nodes.  `project = :mid` returns
`(spline, radii)` as for [`transfer_spline`](@ref).
"""
function koopman_spline(D::PwMap, s::HermiteSpline{T}; project::Symbol = :interval) where {T}
    _require_full_branch_circle_map(D)
    n, m = _ncells(s), s.m
    circle_smooth_of_order(D, m) || throw(ArgumentError(
        "koopman_spline needs D of class C^$m on the circle (circle_smoothness ≥ $m or :ω); " *
        "got $(circle_smoothness(D))"))
    J = Matrix{Interval{T}}(undef, n, m + 1)
    for i = 1:n
        x = s.nodes[i]
        Ji = nothing
        for br in branches(D)
            isempty_interval(intersect_interval(x, hull(br.X...))) && continue
            Jb = s(br.f(Taylor1([x, interval(T, 1)], m))).coeffs
            Ji = Ji === nothing ? Jb : hull.(Ji, Jb)
        end
        Ji === nothing && throw(ArgumentError("no branch of D contains the node $x"))
        J[i, :] .= Ji
    end
    return _project_jets(s.nodes, J, project)
end

# `:interval`: the spline of the enclosures J.  `:mid`: the spline of their midpoints, as
# thin intervals, and the radii, each sup |J - mid J| in interval arithmetic, an upper bound
# on the distance from the midpoint to every point of the enclosure.
function _project_jets(nodes, J::AbstractMatrix{Interval{T}}, project::Symbol) where {T}
    project === :interval && return HermiteSpline(nodes, J)
    project === :mid || throw(ArgumentError("project must be :interval or :mid, got :$project"))
    Jm = [interval(T, mid(x)) for x in J]
    radii = [sup(abs(x - xm)) for (x, xm) in zip(J, Jm)]
    return HermiteSpline(nodes, Jm), radii
end
