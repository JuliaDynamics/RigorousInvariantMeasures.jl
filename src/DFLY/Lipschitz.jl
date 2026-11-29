@doc raw"""
    dfly(Lipschitz, L1, D) -> DFLYCoefficients

Galatolo, Monge, Nisoli and Poloni, *A general framework for the rigorous computation of
invariant densities and the coarse-fine strategy*, Chaos Solitons Fractals 170 (2023), 113329,
Theorem 7.2: for ``T \in C^2(S^1)`` with ``|T'| > 1`` and ``|T''/(T')^2| \le D``,
```math
\mathrm{Lip}(Lf) \le λ(2D + 1)\,\mathrm{Lip}(f) + D(D + 1)\,\|f\|_{L^1},\qquad λ = \sup 1/|T'| .
```
Proof (theirs): ``\mathrm{Lip}(Lf) \le λ\|L1\|_\infty\mathrm{Lip}(f) + D\|Lf\|_\infty``, and
``\|Lf\|_\infty \le \mathrm{Var}(Lf) + \|Lf\|_{L^1} \le λ\mathrm{Lip}(f) + (D + 1)\|f\|_{L^1}``
by the variation inequality with ``\mathrm{Var} \le \mathrm{Lip}`` on ``[0, 1]``, which for
``f = 1`` gives ``\|L1\|_\infty \le D + 1``.

``λ`` is `max_inverse_derivative(D)` and ``D`` is `max_distortion(D)`. The hypothesis that
``T`` is ``C^2`` on the circle, across the branch points, is not checked, since a `PwMap` does
not record it; only full branches are checked, and an `ArgumentError` is thrown otherwise.
"""
function dfly(::Type{Lipschitz}, ::Type{L1}, D::Dynamic)
    # The C^2 regularity across the branch points is a hypothesis of the docstring, not checked.
    is_full_branch(D) ||
        throw(ArgumentError("dfly(Lipschitz, L1, D) needs full branches (GMNP Theorem 7.2)"))

    dist = max_distortion(D)
    #@info dist
    lam = max_inverse_derivative(D)
    #@info lam

    return DFLYCoefficients(Lipschitz, L1, sup(lam * (2 * dist + 1)),
                            sup(dist * (dist + 1)))
end
