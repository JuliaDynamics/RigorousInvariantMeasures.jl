###############################################################################
# The weighted transfer operators L_k f(x) = sum_{T(y) = x} f(y)/|T'(y)|^k of Butterley,
# Kiamari and Liverani, "Locating Ruelle-Pollicott resonances", Nonlinearity 35 (2021),
# Section 3: their norms on L^1, L^infty and L^p, the derivatives of the iterates of L = L_1 in
# L^l, the Lasota-Yorke constants for the strong seminorm ||f^(k)||_{L^1} against the weak norm
# ||f||_w^2 = sum_{r<k} w_r ||f^(r)||_{L^2}^2, and the derivative bound for the operator of the
# measure of maximal entropy.
#
# Everything here takes the coefficient matrix p, p[j+1, i+1] >= sup|P_{j,i}|, where
# (Lf)^(j) = L(sum_{i<=j} P_{j,i} f^(i)); it is `dfly_coefficient_matrix(D, k)` of the
# Symbolics extension, and is the only input that needs Symbolics.
#
# Setting of every statement: T has full branches, each monotone and of class C^{M+1} on its
# interval, u := 1/|T'|, lambda >= sup u, lambda < 1, B >= sup|u'| (= p[2, 1] in the matrix),
# and L is the transfer operator for the Lebesgue measure. "periodic" means that L maps
# continuous periodic functions to continuous periodic functions, as for a circle map
# (`mod1_dynamic`); then a continuous g satisfies sup g - inf g <= ||g'||_{L^1}/2 instead of
# <= ||g'||_{L^1}.
###############################################################################

export weighted_operator_constants, lk_array, wk1_hk_constants, max_entropy_derivative_bound

@doc raw"""
    weighted_operator_constants(p; periodic, T = Float64, λ = p[2, 2]) -> (λ, B, C, Cl)

The constants of the norms of the weighted operators ``L_kf = \sum_{T(y) = x}f(y)/|T'(y)|^k``
([ButterleyEtAl2021; (3.1)](@cite)), from the coefficient matrix `p`:
``λ \ge \sup 1/|T'|`` (by default `p[2, 2]`, which bounds it), ``B = `` `p[2, 1]` ``\ge \sup|(1/T')'|``,
```math
C := 1 + \frac{B}{c(1 - λ)},\qquad c = 2 \text{ if `periodic`, } c = 1 \text{ otherwise},
```
and the function `Cl(l)` ``= C^{1 - 1/l}`` (``C_1 = 1``, ``C_\infty = C``). For ``k \ge 1``,
``n \ge 1`` and ``1 \le l \le \infty``,
```math
\|L_k^n\|_{L^1} \le λ^{(k-1)n},\qquad \|L_k^n\|_{L^\infty} \le λ^{(k-1)n}C,\qquad
\|L_k^n\|_{L^l} \le λ^{(k-1)n}C_l .
```

Proof. ``L_k^nf = L^n(u_n^{k-1}f)`` with ``u_n = 1/|(T^n)'| \le λ^n``, and ``L_k`` is positive.
In ``L^1``: ``\int|L_k^nf| \le \int L^n(u_n^{k-1}|f|) = \int u_n^{k-1}|f|``. In ``L^\infty``:
``|L_k^nf| \le \|f\|_\infty L_k^n1 \le \|f\|_\infty λ^{(k-1)n}L^n1``, and ``g = L^n1`` is continuous,
of integral 1, with ``\|g'\|_{L^1} \le B/(1 - λ)``: from ``(Lf)' = L(uf') + L(u'f)`` (BKL (3.2)
with ``k = 1``), ``\|(Lf)'\|_{L^1} \le λ\|f'\|_{L^1} + B\|f\|_{L^1}``, iterated from ``f = 1``. Since
``\inf g \le \int g = 1`` and ``\sup g - \inf g \le \|g'\|_{L^1}/c``, ``\sup g \le C``. In ``L^l``:
Hölder's inequality on the sum defining ``L_k^n``, ``|L_k^nf|^l \le L_k^n(|f|^l)(L_k^n1)^{l-1}``,
integrated, gives ``\|L_k^nf\|_{L^l}^l \le (λ^{(k-1)n}C)^{l-1}λ^{(k-1)n}\|f\|_{L^l}^l``.

The intervals are of type `T`.  The operators ``L_k`` and the recursion (3.2) are from [ButterleyEtAl2021](@cite);
the bounds here and their proofs are not in that paper.
"""
function weighted_operator_constants(p::AbstractMatrix; periodic::Bool, T = Float64,
                                     λ = p[2, 2])
    λi = as_interval(T, λ)
    sup(λi) < 1 || throw(ArgumentError("need λ < 1, got $λ"))
    B = as_interval(T, p[2, 1])
    C = 1 + B / ((periodic ? 2 : 1) * (1 - λi))
    Cl(l) = isinf(l) ? C : C^(1 - interval(T, 1) / interval(T, l))
    return (λ = λi, B = B, C = C, Cl = Cl)
end

@doc raw"""
    lk_array(p, λ, Cl, M) -> Matrix{Interval}

The constants `e[j+1, r+1]` ``= e_{j,r}``, ``0 \le r \le j \le M``, with
```math
\|(L^nf)^{(j)}\|_{L^l} \le C_lλ^{jn}\|f^{(j)}\|_{L^l} + \sum_{r<j}e_{j,r}λ^{r(n-1)}\|f^{(r)}\|_{L^l},
\qquad n \ge 1,
```
for ``f \in W^{M,l}``, where `Cl` ``= C_l`` bounds ``\|L_k\|_{L^l}/λ^{k-1}`` (see
[`weighted_operator_constants`](@ref)): ``e_{j,j} = C_l`` and, for ``r < j``,
```math
e_{j,r} = \frac{C_l^2}{1 - λ^{j-r}}\Bigl(C_lp_{j,r} + λ^{-r}\sum_{i=r+1}^{j-1}p_{j,i}e_{i,r}\Bigr).
```

Proof. With ``g^{(j)}_n := (L^nf)^{(j)}`` and ``L(P_{j,j}h) = L_{j+1}h``,
``g^{(j)}_n = L_{j+1}g^{(j)}_{n-1} + \sum_{i<j}L(P_{j,i}g^{(i)}_{n-1})``, so
``g^{(j)}_n = L_{j+1}^nf^{(j)} + \sum_{m=0}^{n-1}\sum_{i<j}L_{j+1}^mL(P_{j,i}g^{(i)}_{n-1-m})``, and
``\|L_{j+1}^mL(P_{j,i}h)\|_{L^l} \le C_l^2λ^{jm}p_{j,i}\|h\|_{L^l}``. By induction on ``j`` the bound
holds for every ``k \ge 0`` in place of ``n`` (for ``k = 0`` since ``C_l \ge 1``); the term ``(m, i)``
contributes to the coefficient of ``\|f^{(r)}\|`` at most ``C_l^2λ^{jm}p_{j,i}`` times
``C_lλ^{r(n-1-m)}`` if ``i = r`` and ``e_{i,r}λ^{r(n-2-m)}`` if ``i > r``, and
``\sum_{m<n}λ^{jm}λ^{r(n-1-m)} \le λ^{r(n-1)}/(1 - λ^{j-r})``.
"""
function lk_array(p::AbstractMatrix, λ::Interval{T}, Cl::Interval{T}, M::Integer) where {T}
    size(p, 1) >= M + 1 || throw(ArgumentError("p must have rows 0, …, $M"))
    e = fill(interval(T, 0), M + 1, M + 1)
    P(j, i) = as_interval(T, p[j+1, i+1])
    for j = 0:M
        e[j+1, j+1] = Cl
        for r = 0:j-1
            s = Cl * P(j, r)
            for i = r+1:j-1
                s += λ^(-r) * P(j, i) * e[i+1, r+1]
            end
            e[j+1, r+1] = Cl^2 / (1 - λ^(j - r)) * s
        end
    end
    return e
end

@doc raw"""
    wk1_hk_constants(p, k, w; periodic, onestep = true, T = Float64, λ = p[2, 2]) -> NamedTuple

The Lasota–Yorke constants of ``L`` for the seminorm ``V(f) = \|f^{(k)}\|_{L^1}`` on ``W^{k,1}``
against the weak norm ``\|f\|_w^2 = \sum_{r=0}^{k-1}w_r\|f^{(r)}\|_{L^2}^2`` on ``W^{k-1,2}``,
``w_r > 0``, for the branches of class ``C^{k+1}``:
```math
V(L^nf) \le AV(f) + B_w\|f\|_w,\qquad \|L^nf\|_w \le M_w\|f\|_w,\qquad
B_w = \Bigl(\sum_{r<k}\frac{b_r^2}{w_r}\Bigr)^{1/2},\quad M_w \ge \|W^{1/2}EW^{-1/2}\|_2,
```
``W = \operatorname{diag}(w_r)``, ``E`` lower triangular ``k\times k``.

With `onestep = true`, for ``n = 1``: ``A = p_{k,k}``, ``b_r = p_{k,r}``, ``E_{j,i} = C_2p_{j,i}``.
Proof: ``(Lf)^{(j)} = L(\sum_iP_{j,i}f^{(i)})`` and ``\|L\|_{L^l} \le C_l`` give
``\|(Lf)^{(j)}\|_{L^l} \le C_l\sum_ip_{j,i}\|f^{(i)}\|_{L^l}``; for ``l = 1``, ``j = k``, with
``\|f^{(r)}\|_{L^1} \le \|f^{(r)}\|_{L^2}`` and Cauchy–Schwarz, this is the first inequality; for
``l = 2``, ``j < k``, the vector ``y_r = \|f^{(r)}\|_{L^2}`` has ``\|(Lf)^{(j)}\|_{L^2} \le (Ey)_j``, and,
``Ey`` being nonnegative, ``\|Lf\|_w \le \|W^{1/2}Ey\|_2 \le \|W^{1/2}EW^{-1/2}\|_2\|W^{1/2}y\|_2``.

With `onestep = false`, for every ``n \ge 1``: ``A = λ^k`` stands for ``λ^{kn}``,
``b_r = e^{(1)}_{k,r}``, ``E_{j,j} = C_2``, ``E_{j,r} = e^{(2)}_{j,r}`` (``r < j``), the constants of
[`lk_array`](@ref) for ``C_1 = 1`` and ``C_2``, with ``λ^{r(n-1)} \le 1``; the proof is the same.

``M_w`` is `upper_bound_L2_opnorm` of BallArithmetic on the ball matrix of centre 0 and radii the
magnitudes of ``W^{1/2}EW^{-1/2}``, rounded up to `Float64`. Returns `(A, Bw, Mw, C, b, E)`, intervals
of type `T`.
"""
function wk1_hk_constants(p::AbstractMatrix, k::Integer, w::AbstractVector{<:Real};
                          periodic::Bool, onestep::Bool = true, T = Float64, λ = p[2, 2])
    k >= 1 || throw(ArgumentError("need k ≥ 1"))
    length(w) == k || throw(ArgumentError("need k = $k weights, got $(length(w))"))
    all(>(0), w) || throw(ArgumentError("the weights must be positive"))
    size(p, 1) >= k + 1 || throw(ArgumentError("p must have rows 0, …, $k"))
    c = weighted_operator_constants(p; periodic = periodic, T = T, λ = λ)
    C2 = c.Cl(2)
    P(j, i) = as_interval(T, p[j+1, i+1])
    zero_ = interval(T, 0)
    if onestep
        A = P(k, k)
        b = [P(k, r) for r = 0:k-1]
        E = [i <= j ? C2 * P(j, i) : zero_ for j = 0:k-1, i = 0:k-1]
    else
        A = c.λ^k
        e1 = lk_array(p, c.λ, interval(T, 1), k)
        b = [e1[k+1, r+1] for r = 0:k-1]
        e2 = lk_array(p, c.λ, C2, k - 1)
        E = [i <= j ? e2[j+1, i+1] : zero_ for j = 0:k-1, i = 0:k-1]
    end
    wi = [as_interval(T, x) for x in w]
    Bw = sqrt(sum(b[r+1]^2 / wi[r+1] for r = 0:k-1))
    X = [i < j ? sqrt(wi[j+1]) * E[j+1, i+1] / sqrt(wi[i+1]) : E[j+1, i+1]
         for j = 0:k-1, i = 0:k-1]
    R = [Float64(mag(x), RoundUp) for x in X]
    Mw = upper_bound_L2_opnorm(BallMatrix(zeros(k, k), R))
    return (A = A, Bw = Bw, Mw = interval(T, Mw), C = c.C, b = b, E = E)
end

@doc raw"""
    max_entropy_derivative_bound(p, d, l, n; periodic, T = Float64, λ = p[2, 2]) -> Interval

For ``P := L_0/d``, ``L_0f(x) = \sum_{T(y) = x}f(y)``, with ``d`` full branches, so that
``P1 = 1`` and ``\|P^n\|_{L^\infty} = 1``: the bound ``d^{-n}C_l`` in
```math
\|(P^nh)'\|_{L^l} \le d^{-n}C_l\|h'\|_{L^l},\qquad h \in W^{1,l},
```
the inequality in the proof of [ButterleyEtAl2021; Lemma 3.1](@cite), with their
constant replaced by ``C_l`` of [`weighted_operator_constants`](@ref). Proof: by their (3.2) with
``k = 0``, ``(L_0h)' = L_1h'``, hence ``(L_0^nh)' = L_1^nh'``, and ``\|L_1^n\|_{L^l} \le C_l``.
"""
function max_entropy_derivative_bound(p::AbstractMatrix, d::Integer, l::Real, n::Integer;
                                      periodic::Bool, T = Float64, λ = p[2, 2])
    d >= 2 || throw(ArgumentError("need d ≥ 2 branches"))
    n >= 0 || throw(ArgumentError("need n ≥ 0"))
    c = weighted_operator_constants(p; periodic = periodic, T = T, λ = λ)
    return c.Cl(l) / interval(T, d)^n
end
