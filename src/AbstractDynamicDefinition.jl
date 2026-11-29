export Dynamic,
    MarkovDynamic,
    preim,
    branches,
    nbranches,
    plottable,
    is_full_branch,
    domain,
    endpoints,
    branch,
    max_distortion,
    max_inverse_derivative,
    is_increasing

"""
    Dynamic

Abstract supertype of the dynamics, maps given branch by branch on an interval; concrete
subtypes include [`PwMap`](@ref) (returned, for instance, by [`mod1_dynamic`](@ref)),
`ComposedDynamic` (returned by `∘`) and [`ApproxInducedLSV`](@ref).
"""
abstract type Dynamic end
abstract type MarkovDynamic <: Dynamic end

"""
    domain(D::Dynamic)

The endpoints `(a, b)` of the domain of `D`.
"""
function domain end

"""
    nbranches(D::Dynamic)

The number of monotone branches of `D`.
"""
function nbranches end
function branch end

"""
    branches(D::Dynamic)

The vector of the monotone branches of `D`; for a [`PwMap`](@ref), its `MonotonicBranch`es.
"""
function branches end
function is_increasing end

"""
Return a non-interval version of the map as a function. This can be used, for instance, for plot(plottable(D)).
"""
function plottable end

@doc raw"""
	preim(S::Dynamic, k, y, ϵ)

Computes the preim of y in branch k of a dynamic, with accuracy ϵ
"""
function preim end

function is_full_branch end

"""
	endpoints(S::Dynamic)

Endpoints of the branches, in increasing order (returned as a vector of intervals)
"""
function endpoints end

@doc raw"""
Maximum of 

``|\frac{1}{T'}|``

over all branches
"""
function max_inverse_derivative end

@doc raw"""
Maximum of 

``\frac{|T''|}{(T')^2}`` 

over all branches
"""
function max_distortion end
