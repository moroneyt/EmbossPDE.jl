"""
    eigenmodes(L, bcs...; domain, nev=10, show_info=true)

Find eigenvalues `λ` and eigenmodes `u` satisfying `L*u = λ*u` in the domain, subject to homogeneous
boundary conditions such as `B(left) => 0` or `B(left)*∂x => 0`.

Returns `(λ, modes)`, holding the `nev` eigenvalues of smallest magnitude and their modes. Each mode can
be evaluated and plotted like the solution returned by `solve`, and is scaled so that its largest value in
the domain is about 1. `mode.cache.maxresidual` measures how well it satisfies the equation in the domain.

    ∂x, ∂y, B = operators(30)
    x, y = variables()
    bottom, right, hypot = y => -1, x => 1, y => x
    domain = (≥(bottom), ≤(right), ≤(hypot))
    λ, modes = eigenmodes(∂x^2 + ∂y^2, B(bottom) => 0, B(right) => 0, B(hypot) => 0; domain)
"""
function eigenmodes(L, bcs...; domain, nev::Integer=10, show_info=true)

    H, U, V = reduce_operator(L, ungroup(bcs), domain)
    E = eigen(H)
    λ, y = real_modes(E.values, E.vectors, nev)

    λscale = length(E.values) > 1 ? partialsort(abs.(E.values), 2) : abs(E.values[1])  # as λ[1] may be zero
    modes = map(eachindex(λ)) do j
        c = U.C * y[:, j]
        c ./= argmax(abs, V*c)  # largest value becomes +1
        residual = V*(L*c) - λ[j]*(V*c)
        maxresidual = norm(residual) / (max(abs(λ[j]), λscale) * norm(V*c))
        reconstitute(c, U.boundingbox, domain; cache=(; eigenvalue=λ[j], maxresidual))
    end

    if show_info
        @info "" size(H) maxresidual=maximum(u -> u.cache.maxresidual, modes; init=zero(eltype(H)))
    end
    λ, modes
end

# TODO: support complex modes, e.g. for advection by a rotating flow. The eigenvalues are already computed
# correctly, but real_modes stops at the first complex one. What's needed:
#   * separate type parameters in PDESolution for the coefficients and the bounding box
#   * let truly complex eigenpairs through real_modes unchanged (still tidying up repeated real ones)
#   * real(u) and imag(u) returning real PDESolutions, for plotting; plot(u) could default to the real part
# Unresolved high modes can also be complex. They would then be returned too, with a large maxresidual,
# so the warning in real_modes would go.

# The nev eigenvalues of smallest magnitude, and real eigenvectors for them. Rounding can split a repeated
# eigenvalue into a complex pair, or give nearly parallel vectors, so clusters are given orthonormal vectors.
function real_modes(λ, y, nev)
    FloatType = real(eltype(λ))
    order = sortperm(λ, by=abs)
    nev = min(nev, length(λ))
    tol = eps(FloatType)^(3/8) * abs(λ[order[nev]])

    values = FloatType[]
    vectors = Vector{FloatType}[]
    first_idx = 1
    while length(values) < nev && first_idx ≤ length(order)
        last_idx = first_idx
        while last_idx < length(order) && abs(λ[order[last_idx+1]] - λ[order[last_idx]]) ≤ tol
            last_idx += 1
        end
        cluster = order[first_idx:last_idx]
        if any(abs(imag(λ[i])) > tol for i in cluster)
            @warn "Only $(length(values)) of the $nev modes requested are returned, because the next eigenvalue is complex: $(λ[cluster[1]]). If that's unexpected, increase the polynomial degree."
            break
        end
        # The real and imaginary parts together span the same space as the original vectors
        parts = eltype(y) <: Real ? y[:, cluster] : [real(y[:, cluster]) imag(y[:, cluster])]
        U = svd(parts).U
        for (j,i) in enumerate(cluster)
            push!(values, real(λ[i]))
            push!(vectors, U[:, j])
        end
        first_idx = last_idx + 1
    end
    nfound = min(nev, length(values))
    values[1:nfound], reduce(hcat, vectors[1:nfound]; init=zeros(FloatType, size(y,1), 0))
end
