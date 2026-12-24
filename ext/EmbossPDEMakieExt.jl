module EmbossPDEMakieExt

import Makie

using EmbossPDE: PDESolution, boundingbox
using IntervalSets: width
using Polynomials: Polynomial

# The diagnostics describe a least squares solve, so they don't apply to eigenmodes
hasdiagnostics(u::PDESolution) = hasproperty(u.cache, :svals)

# plot(f ∘ u) plots f(u(x,y)), e.g. plot(abs ∘ u) or plot(sqrt ∘ u)
function Makie.plot(
    composed_u::ComposedFunction{T,<:PDESolution};
    divisions=256, levels=20, size=(1200, 600),
    aspect=width(first(boundingbox(composed_u.inner))) / width(last(boundingbox(composed_u.inner))),
    axis=(;), diagnostics=hasdiagnostics(composed_u.inner), mask=true,
    draw_boundary=false) where T

    Makie.plot(composed_u.inner; divisions, levels, size, aspect, axis, diagnostics, mask, draw_boundary, op_ = composed_u.outer)
end

function Makie.plot(
    u::PDESolution; divisions=256, levels=20, size=(1200, 600),
    aspect=width(first(boundingbox(u))) / width(last(boundingbox(u))),
    axis=(;), diagnostics=hasdiagnostics(u), mask=true,
    draw_boundary=false, op_ = identity
)
    if op_ === identity && eltype(u.c) <: Complex
        error("The solution is complex, so choose what to plot: plot(real(u)), plot(imag(u)) or plot(abs ∘ u).")
    end

    if length(divisions) == 1
        # Choose number of divisions in x and y to match the aspect ratio,
        # bounded by the passed divisions value
        if aspect > 1
            gsx, gsy = divisions, round(Int, divisions / aspect)
        else
            gsx, gsy = round(Int, divisions * aspect), divisions
        end
    else
        gsx, gsy = divisions
    end

    FloatType = real(eltype(u.c))
    bb = boundingbox(u)
    xgrid = range(first(bb).left, first(bb).right, length=gsx)
    ygrid = range(last(bb).left, last(bb).right, length=gsy)
    values = zeros(ComplexF64, gsx, gsy)
    Threads.@threads for i = 1:gsx
        for j = 1:gsy
            values[i, j] = op_(u(xgrid[i], ygrid[j]; mask))
        end
    end
    if any(!iszero ∘ imag, values)
        error("The values are complex, so choose what to plot, e.g. plot(real ∘ f ∘ u) or plot(abs ∘ f ∘ u).")
    end
    Z = real(values)
    fig = Makie.Figure(; size)
    ax, hm = Makie.heatmap(fig[1:3, 1:3], xgrid, ygrid, Z; axis)
    ax.aspect = aspect
    Makie.contour!(fig[1:3, 1:3], xgrid, ygrid, Z; color=:white, levels)
    if draw_boundary
        draw_boundaries_(u.dom, u.boundingbox, max(gsx,gsy))
    end
    Makie.Colorbar(fig[1:3, 4], hm)
    if hasproperty(u.cache, :eigenvalue) && !haskey(axis, :title)
        ax.title = "λ = " * string(round(u.cache.eigenvalue, sigdigits=8))
    end
    if hasproperty(u.cache, :time) && !haskey(axis, :title)
        ax.title = "t = " * string(round(u.cache.time, sigdigits=5))
    end
    if diagnostics && hasdiagnostics(u)
        ax.title = "max |rₖ| / max |bₖ| = " * string(Float32(u.cache.maxresidual))
        N = length(u.c)
        n = round(Int, sqrt(1 / 4 + 2 * N) - 3 / 2)
        ax3, hm3 = Makie.scatter(fig[1, 5], abs.(u.c) .+ eps(FloatType), markersize=6, axis=(xlabel="𝑘", ylabel="|𝐶ₖ|", yscale=log10))
        ax3.title = "n = " * string(n) * ";  " * string(N) * " terms"
        ax2, hm2 = Makie.scatter(fig[2, 5], u.cache.svals .+ eps(FloatType), markersize=6, axis=(xlabel="𝑘", ylabel="𝑆ₖ", yscale=log10))
        if u.cache.cutoff != 0
            Makie.lines!(fig[2, 5], [0, N], u.cache.cutoff * [1, 1]; color=:red)
        end
        ax2.title = "cond(A) ≈ " * string(Float32(u.cache.svals[1] / u.cache.svals[end]))
        num_equations = length(u.cache.residual) ÷ N
        resxgrid = range(1, num_equations+1, length=length(u.cache.residual))
        ax4, hm4 = Makie.stem(fig[3, 5], resxgrid, abs.(u.cache.residual); markersize=0, axis=(xticks=1:num_equations, xlabel="Equation number", ylabel="|rₖ|"))
        ymax = maximum(abs, u.cache.residual)
        ax4.title = "max |rₖ| = " * string(Float32(ymax))
    end
    fig
end

function draw_boundaries_(dom, boundingbox, divisions) # quick and hacky
    for b = dom
        if b.x isa Tuple
            interval = b.x[2]
            var = b.x[1][1]
            fun = b.x[1][2]
        else
            var = b.x[1]
            fun = b.x[2]
            if var == Polynomial(:x₁)
                interval = boundingbox[2]
            else
                interval = boundingbox[1]
            end
        end
        if fun isa Number
            bfun = t -> fun
        else
            bfun = t -> fun(t)
        end
        t = range(interval, divisions)
        if var == Polynomial(:x₁)
            Makie.lines!(bfun.(t), t, color=:red, linewidth=3)
        else
            Makie.lines!(t, bfun.(t), color=:red, linewidth=3)
        end
    end
end

end # module EmbossPDEMakieExt
