# We implement here the InducedLSV map using the new PwDynamics interface

"""
    ShootingLSV(n, y, α, rigstep = 10; T = Float64)

The orbit, as `n` intervals, of the point of the right branch ``[1/2, 1]`` of the
Liverani-Saussol-Vaienti map ``T(x) = x(1 + (2x)^α)`` on ``[0, 1/2]``, ``T(x) = 2x - 1`` on
``[1/2, 1]``, that falls on `y` after `n - 1` further steps in the left branch: `x[1]` is in
``[1/2, 1]``, `x[2], …, x[n]` are in ``[0, 1/2]``, ``T(x_j) = x_{j+1}`` and ``T(x_n) = y``.
The enclosures are `rigstep` interval Newton steps of `ShootingMethod` on that system,
started from the boxes of the two branches.
"""
function ShootingLSV(n, y, α, rigstep = 10; T = Float64)
    x = [interval(T, 0.5, 1); interval(T, 0, 0.5) * ones(Interval{T}, n - 1)]
    # IA 1.0 disallows `<=` / `==` between Interval and Real — extract the
    # upper bound explicitly so the chained comparison works for both Real and
    # Interval arguments.
    _ub(z::Real) = z
    _ub(z::Interval) = sup(z)
    f(x) = _ub(x) <= 0.5 ? x * (1 + (2 * x)^α) : 2x - 1
    fprime(x) = _ub(x) <= 0.5 ? 1 + (α + 1) * (2 * x)^α : 2.0
    return ShootingMethod(f, fprime, n, x, y, rigstep)
end

LSV_left(x; α) = x * (1 + (2 * x)^α)
LSV_right(x) = 2 * x - 1

function PwDynamicApproxInducedLSV(α, k; T = Float64, rescaled = false)
    right = Interval{T}(1.0)

    branches = MonotonicBranch[]

    f_left(x) = LSV_left(x; α)
    f_right = LSV_right

    f = f_right
    for i = 1:k
        left = ShootingLSV(i, 0.5, α; T = T)[1]
        push!(
            branches,
            MonotonicBranch(f, (left, right), (Interval{T}(0.5), Interval{T}(1.0))),
        )
        f = f_left ∘ f
        right = left
    end

    f = x -> 0.5 / (right - 0.5) * (x - 0.5) + 0.5
    push!(
        branches,
        MonotonicBranch(f, (Interval{T}(0.5), right), (Interval{T}(0.5), Interval{T}(1.0))),
    )
    if !rescaled
        @warn "This is the induced map on [0.5, 1.0]"
    end

    return PwMap(reverse(branches), full_branch = true)
end

CoordinateChangePwMap(; T = Float64) = PwMap(
    [
        MonotonicBranch(
            x -> 2 * x - 1,
            (Interval{T}(0.5), Interval{T}(1.0)),
            (Interval{T}(0.0), Interval{T}(1.0)),
        ),
    ];
    full_branch = true,
)
InvCoordinateChangePwMap(; T = Float64) = PwMap(
    [
        MonotonicBranch(
            x -> x / 2 + 0.5,
            (Interval{T}(0.0), Interval{T}(1.0)),
            (Interval{T}(0.5), Interval{T}(1.0)),
        ),
    ];
    full_branch = true,
)

function RescaledApproxInducedLSV(α, k; T = Float64)
    ϕ = CoordinateChangePwMap(; T = T)
    ψ = InvCoordinateChangePwMap(; T = T)
    D = PwDynamicApproxInducedLSV(α, k; T = T, rescaled = true)
    return ϕ ∘ D ∘ ψ
end
