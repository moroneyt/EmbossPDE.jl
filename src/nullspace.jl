# Solve a steady problem with homogeneous boundary conditions using only polynomials that satisfy them, and
# enforcing the PDE only inside the domain. Unlike :leastsquares, this works for domains with holes.
# For other domains :leastsquares is faster, and more accurate as it can better balance the errors near corners.
function solve_nullspace(raweqns...; domain, decomp=:qr, cutoff=nothing, show_info=true)

    check_equations(raweqns)
    is_bc = [first(eqn) isa MatrixAndFunction for eqn in raweqns]
    count(!, is_bc) == 1 || error("Must specify one PDE and its boundary conditions.")
    L, f = raweqns[findfirst(!, is_bc)]

    H, U, V = reduce_operator(L, raweqns[is_bc], domain)
    y, _ = solve_reduced(H, U \ f; decomp, cutoff)
    c = U.C * y

    values = [sample(f, x, y) for (x,y) in U.points]
    maxresidual = norm(V*(L*c) - values) / max(norm(values), eps(real(eltype(H))))
    if show_info
        @info "" size(H) maxresidual
    end
    reconstitute(c, U.boundingbox, domain; cache=(; maxresidual))
end

# Solve H*y = f, and also return the numerical rank of H. It's singular if the solution is only determined up
# to a constant, as when all the boundaries are insulated. H \ f could then have an arbitrarily large constant.
function solve_reduced(H, f; decomp=:qr, cutoff=nothing)
    rtol = isnothing(cutoff) ? eps(real(eltype(H)))^(2/3) : cutoff
    F, svals = factorise!(copy(H); decomp)
    linsolve(F, f; decomp, rtol), count(≥(svals[1]*rtol), svals)
end
