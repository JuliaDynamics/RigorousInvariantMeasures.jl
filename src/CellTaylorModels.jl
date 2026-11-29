###############################################################################
# Functions on the circle as one Taylor model per cell of a uniform mesh, and one step
# of the Koopman and transfer operators of a full-branch circle map on them.  The
# operations are defined in the TaylorModels extension (load with `using TaylorModels`):
# ext/TaylorModelsExt/KoopmanTransferTM.jl.
###############################################################################

export CellTaylorModels, cell_taylor_models, koopman_step, koopman_iterate, transfer_step,
       cell_models_integral

@doc raw"""
    CellTaylorModels{T, M}

A function ``f`` on the circle ``[0,1]/\{0\sim1\}`` given on the uniform mesh of ``N`` cells
``C_i = [(i-1)/N, i/N]`` by one Taylor model of order ``p`` per cell: `models[i]` is a
`TaylorModels.TaylorModel1` ``(P_i, Δ_i)`` with expansion point the midpoint ``x_i`` of
``C_i`` and coefficients in `Interval{T}`, and ``f(x) - P_i(x - x_i) \in Δ_i`` for every
``x \in C_i``, the cell closed.  Build one with [`cell_taylor_models`](@ref).
"""
struct CellTaylorModels{T<:Real,M}
    N::Int
    p::Int
    models::Vector{M}
end

@doc raw"""
    cell_taylor_models(f, N, p; T = Float64) -> CellTaylorModels

The models of `f` on the ``N`` cells, each `f` evaluated on `TaylorModel1(p, x_i, C_i)`;
`f` must accept real `TaylorModel1` arguments.  Defined in the `TaylorModels` extension.
"""
function cell_taylor_models end

@doc raw"""
    koopman_step(D::PwMap, F::CellTaylorModels; ϵ = 0.0, max_iter = 100) -> CellTaylorModels

Models on the same mesh, of the same order, of ``f \circ T`` for a full-branch circle map
`D`.  Defined in the `TaylorModels` extension, where the argument is written out.
"""
function koopman_step end

"""
    koopman_iterate(D::PwMap, F::CellTaylorModels, n; kwargs...) -> Vector{CellTaylorModels}

The models of ``f \\circ T^j``, ``j = 1, …, n``, by `n` applications of [`koopman_step`](@ref).
"""
function koopman_iterate end

@doc raw"""
    transfer_step(D::PwMap, F::CellTaylorModels; ϵ = 0.0, max_iter = 100, newton_steps = 20)
        -> CellTaylorModels

Models on the same mesh, of the same order, of ``Lf = \sum_τ f(τ)\,|τ'|`` for a full-branch
circle map `D`.  Defined in the `TaylorModels` extension.
"""
function transfer_step end

@doc raw"""
    cell_models_integral(F::CellTaylorModels) -> Interval

An enclosure of ``\int_0^1 f``: on each cell the polynomial integrated exactly in interval
arithmetic plus the remainder times the length of the cell.  Defined in the `TaylorModels`
extension.
"""
function cell_models_integral end
