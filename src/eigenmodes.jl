"""
    eigenmodes(L, bcs...; domain, nev=10, show_info=true)

Find eigenvalues `λ` and eigenmodes `u` satisfying `L*u = λ*u` in the domain, subject to homogeneous
boundary conditions such as `B(left) => 0` or `B(left)*∂x => 0`.

Returns `(λ, modes)`, holding the `nev` eigenvalues of smallest magnitude and their modes. Each mode can
be evaluated and plotted like the solution returned by `solve`, and is scaled so that its largest value in
the domain is about 1. `mode.cache.maxresidual` measures how well it satisfies the equation in the domain, and
there's a warning if any modes are poorly resolved.

Eigenvalues and modes can be complex, even if `L` is real. To plot a complex mode use e.g. `plot(real(mode))`. If `L`
and the boundary conditions are real then complex modes come in pairs, so one extra may be returned to complete a pair.

    ∂x, ∂y, B = operators(30)
    x, y = variables()
    bottom, right, hypot = y => -1, x => 1, y => x
    domain = (≥(bottom), ≤(right), ≤(hypot))
    λ, modes = eigenmodes(∂x^2 + ∂y^2, B(bottom) => 0, B(right) => 0, B(hypot) => 0; domain)
"""
function eigenmodes(L, bcs...; domain, nev::Integer=10, show_info=true)

    H, U, V = reduce_operator(L, ungroup(bcs), domain)
    E = eigen(H)
    λ, y = tidy_modes(E.values, E.vectors, nev, eltype(H) <: Real)

    λscale = length(E.values) > 1 ? partialsort(abs.(E.values), 2) : abs(E.values[1])  # as λ[1] may be zero
    modes = map(eachindex(λ)) do j
        c = U.C * y[j]
        c ./= argmax(abs, V*c)  # largest value becomes +1
        residual = V*(L*c) - λ[j]*(V*c)
        maxresidual = norm(residual) / (max(abs(λ[j]), λscale) * norm(V*c))
        reconstitute(c, U.boundingbox, domain; cache=(; eigenvalue=λ[j], maxresidual))
    end

    poor = findall(u -> u.cache.maxresidual > 0.1, modes)
    if !isempty(poor)
        @warn "$(length(poor)) of the $(length(modes)) modes are poorly resolved, starting with mode $(first(poor)). They have maxresidual > 0.1, and may not be genuine. Increasing the polynomial degree may help, or ask for fewer modes with `nev`."
    end
    if show_info
        @info "" size(H) maxresidual=maximum(u -> u.cache.maxresidual, modes; init=zero(real(eltype(H))))
    end
    λ, modes
end

# The nev eigenvalues of smallest magnitude, and their eigenvectors, which are real where possible. Rounding can split a repeated
# eigenvalue into a complex pair, or give nearly parallel vectors, so clusters are given orthonormal vectors.
function tidy_modes(λ, y, nev, isreal)
    FloatType = real(eltype(λ))
    order = sortperm(λ, by=abs)
    nev = min(nev, length(λ))
    tol = eps(FloatType)^(3/8) * abs(λ[order[nev]])

    values = eltype(λ)[]
    vectors = Vector[]
    first_idx = 1
    while length(values) < min(nev+1, length(λ)) && first_idx ≤ length(order)
        last_idx = first_idx
        while last_idx < length(order) && abs(λ[order[last_idx+1]] - λ[order[last_idx]]) ≤ tol
            last_idx += 1
        end
        cluster = order[first_idx:last_idx]
        if isreal && all(abs(imag(λ[i])) ≤ tol for i in cluster)
            # The real and imaginary parts together span the same space as the original vectors
            Y = svd([real(y[:, cluster]) imag(y[:, cluster])]).U
            append!(values, real(λ[cluster]))
        else
            Y = length(cluster) == 1 ? y[:, cluster] : svd(y[:, cluster]).U
            append!(values, λ[cluster])
        end
        append!(vectors, Y[:, j] for j in eachindex(cluster))
        first_idx = last_idx + 1
    end
    if isreal && !iszero(imag(values[nev])) && conj(values[nev]) ∉ values[1:nev] && nev < length(values)
        nev += 1  # complete the pair
    end
    values, vectors = values[1:nev], vectors[1:nev]
    all(v -> eltype(v) <: Real, vectors) ? real(values) : values, vectors
end
