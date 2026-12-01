# This implements the contractions time estimator for the "platonic" 
# operator L, the original small matrix method in Galatolo-Nisoli-Saussol
# An elementary way to rigorously estimate convergence to equilibrium and escape rates

abstract type TrinormWeakCompare end

struct WeakStrongerTrinorm <: TrinormWeakCompare end
struct WeakTrinormUncomparable <: TrinormWeakCompare end


comparetrinormweak(Bas::Basis) = WeakTrinormUncomparable
comparetrinormweak(Bas::Ulam) = WeakStrongerTrinorm

#convergencerateabstract(Bas::Basis, D::Dynamic, norms) = _convergenceratesabstract(Bas, D, norms, comparetrinormweak(Bas))

#function _convergenceratesabstract(Bas::Basis, D::Dynamic, norms, ::WeakStrongerTrinorm)
#    boundL = bound_weak_norm_abstract(Bas)
#    A, B = basis_dfly(Bas, D)
#    m = length(coarse_norms)
#    
#    Kh =  weak_projection_error(coarse_basis)
#    
#    strong_norms = fill(NaN, m+1) 
#    weak_norms = fill(NaN, m+1) 

#    strong_norms[1] = 1.
#    weak_norms[1] = 1.

#    for i in 1:m

using LinearAlgebra

@doc raw"""
    eig_costants_small_matrix(A)

Return the dominant eigenvalue and associated left eigenvector of the small matrix
"""
function eig_costants_small_matrix(A)
    Aint = Interval.(A)
    #@info "1, 1 entry" A[1,1]
    #@info "2, 2 entry" A[1,2]

    # we rewrite this using the trace and the determinant
    # the characteristic polinomial is x^2 - T x +D =0
    # if the matrix is positive, the biggest root of 
    # this polynomial is ρ

    T = Aint[1, 1] + Aint[2, 2]
    D = Aint[1, 1] * Aint[2, 2] - Aint[1, 2] * Aint[2, 1]

    ρ = T / 2 + sqrt(T^2 / 4 - D)

    #ρ = Aint[1, 1]+Aint[2, 2]+sqrt((Aint[1,1]-Aint[2,2])^2- 4*Aint[2,1]*Aint[1, 2])

    B = Aint' - ρ * I

    v = [B[2, 1]; ρ - B[1, 1]]

    v = v / (v[1] + v[2])

    return ρ, v
end

@doc raw"""
    convergencerateabstract(Bas::Ulam, D::Dynamic, norms; dfly_coefficients = basis_dfly(Bas, D))

Estimate the strong norm of ``||L^n|_{U_0}||_s`` from `norms`,
the bounds on the weak norm of the discretized operator

``||L_{h}^n|_{U_0}||_w``

This method was developed in [GalatoloEtAl2015](@cite). `dfly_coefficients` is the one-step
Lasota-Yorke pair of the operator whose discretization `norms` bounds; pass it when the
default `basis_dfly(Bas, D)` does not apply (for instance `dfly_rychlik` for an iterate).
"""
function convergencerateabstract(Bas::Ulam, D::Dynamic, norms; dfly_coefficients = basis_dfly(Bas, D))
    boundL = bound_weak_norm_abstract(Bas)
    A, B = dfly_coefficients
    #@info A, B
    m = length(norms)
    Kh = weak_projection_error(Bas)

    C = (A ⊕₊ 1.0) / (1.0 ⊖₋ A)
    D = B ⊗₊ (A ⊕₊ 2.0)

    small_matrices = [[A^n B; Kh*C Kh*n*D+norms[n]] for n = 1:length(norms)]

    weak_norms = ones(length(norms)) ### This is specific to Ulam
    strong_norms = [A^i + B for i = 1:length(norms)]

    for i = 1:length(small_matrices)
        ρ, v = eig_costants_small_matrix(small_matrices[i])
        if ρ < 1 && !isempty_interval(ρ)
            #@info ρ
            strong_norms_here = [
                strong_norms[1:i-1]
                [sup((1 / v[1] + B / v[2]) * ρ^floor(j ÷ i)) for j = i:length(norms)]
            ]
            strong_norms = min.(strong_norms_here, strong_norms)
            weak_norms_here = [
                weak_norms[1:i-1]
                [sup((B / v[2]) * ρ^floor(j ÷ i)) for j = i:length(norms)]
            ]
            weak_norms = min.(weak_norms_here, weak_norms)
        end
    end
    weak_norms = refine_norms_of_powers(weak_norms, length(weak_norms))
    strong_norms = refine_norms_of_powers(strong_norms, length(strong_norms))
    return weak_norms, strong_norms
end
