module MakieExt

# Draws a function written in a basis, and its error bound, with Makie. The data come from
# `basis_curve` and `error_display` in the main package, shared with PlotsExt; this module only
# turns them into Makie calls.

using RigorousInvariantMeasures: Basis, basis_curve, error_display
import RigorousInvariantMeasures: plotbasis, plotbasis!
using Makie

#COV_EXCL_START
function plotbasis!(ax, B::Basis, w; err = nothing, npoints::Integer = 512)
    plots = Any[]
    c = basis_curve(B, w; npoints)
    if c.step
        push!(plots, stairs!(ax, c.x, c.y; step = :post, label = "f_δ"))
    else
        push!(plots, lines!(ax, c.x, c.y; label = "f_δ"))
    end
    err === nothing && return plots
    e = error_display(B, err, w; npoints)
    if e.kind === :square
        s = e.upper[1]
        push!(plots, poly!(ax, Rect2f(0, 0, s, s); color = (:orange, 0.5), label = e.label))
    elseif e.kind === :band
        push!(plots, band!(ax, e.x, e.lower, e.upper; color = (:orange, 0.5), label = e.label))
    elseif e.kind === :label
        # an entry in the legend and nothing drawn
        push!(plots, lines!(ax, [NaN], [NaN]; color = :transparent, label = e.label))
    end
    return plots
end

function plotbasis(B::Basis, w; err = nothing, npoints::Integer = 512, legend::Bool = true)
    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = "x")
    plotbasis!(ax, B, w; err, npoints)
    legend && axislegend(ax; position = :rb)
    return fig
end
#COV_EXCL_STOP

end
