struct TimeDerivative end

"""
    ∂t

The time derivative, for writing time-dependent PDEs such as `∂t - (∂x^2 + ∂y^2) => 1`. Give `solve` such a
PDE first, then its boundary conditions, and an initial condition:

    u = solve(∂t - (∂x^2 + ∂y^2) => 1, bcs; domain, initial=u₀)

Here `u₀` can be a function of `(x,y)`, a solution, a polynomial in `x` or `y`, or a number. The coefficients,
right hand side and boundary conditions can't depend on time.

`u(t)` is the solution at time `t ≥ 0`, which can be evaluated and plotted like any other. Each call computes
a matrix exponential, so for many evaluations at the same time use `v = u(t)` and then `v(x,y)`.
`u(0:0.01:1)` gives a vector of solutions, and needs only one or two matrix exponentials altogether.

The problem needs some damping, such as diffusion. There's an error if the solution would be swamped by spurious growth.
"""
const ∂t = TimeDerivative()

# Represents ∂t + A
struct TimeOperator{T}
    A::T
end

const SpaceOperator = Union{AbstractMatrix, LinearAlgebra.UniformScaling}
(Base.:+)(::TimeDerivative, A::SpaceOperator) = TimeOperator(A)
(Base.:-)(::TimeDerivative, A::SpaceOperator) = TimeOperator(-A)
(Base.:+)(A::SpaceOperator, ::TimeDerivative) = TimeOperator(A)
(Base.:+)(P::TimeOperator, A::SpaceOperator) = TimeOperator(P.A + A)
(Base.:-)(P::TimeOperator, A::SpaceOperator) = TimeOperator(P.A - A)
(Base.:+)(A::SpaceOperator, P::TimeOperator) = TimeOperator(A + P.A)

(Base.:-)(::SpaceOperator, ::Union{TimeDerivative, TimeOperator}) = error("Write the PDE so that ∂t has a positive sign, e.g. ∂t - (∂x^2 + ∂y^2) => f.")
(Base.:*)(::Union{Number, AbstractMatrix}, ::TimeDerivative) = error("Write the PDE so that ∂t has no coefficient.")
(Base.:*)(::MatrixAndFunction, ::TimeDerivative) = error("Boundary conditions can't involve ∂t.")
(Base.:^)(::TimeDerivative, ::Integer) = error("Only first derivatives in time are supported.")
(Base.:*)(::TimeDerivative, ::TimeDerivative) = ∂t^2  # same error

# The solution is steady + U*y(t), where y' = H*y + f
struct TimeDependentSolution{FloatType, Basis, Steady}
    H::Matrix{FloatType}
    U::Basis
    f::Vector{FloatType}
    y₀::Vector{FloatType}
    steady::Steady
end

function solve(pde::Pair{<:TimeOperator}, bcs...; domain, initial, show_info=true)

    A, f = first(pde).A, last(pde)
    if f isa Function && !applicable(f, 0.0, 0.0)
        error("The right hand side of the PDE must be a function of (x,y).")
    end
    bcs = ungroup(bcs)
    check_boundary_conditions(bcs)
    if A isa LinearAlgebra.UniformScaling
        A = Matrix(A, size(first(first(bcs)).A)...)
    end

    # ∂u/∂t = -A*u + f
    H, U, V = reduce_operator(-A, Tuple(first(bc) => 0 for bc in bcs), domain)
    check_growth(H, U, V, -A)

    if all(iszerorhs, last.(bcs))
        # Subtracting the steady solution is more accurate if there's forcing, but it isn't always possible.
        # There isn't one if H is singular, and solve can't find it if the domain has a hole.
        steady = nothing
        if !iszerorhs(f) && last(solve_reduced(H, zeros(eltype(H), size(H, 1)))) == size(H, 1)
            candidate = solve(A => f, bcs...; domain, show_info=false)
            if candidate.cache.maxresidual < 0.01
                steady = candidate
            end
        end
    else
        # Remove the nonzero boundary values, and the forcing, by subtracting the steady solution
        steady = solve(A => f, bcs...; domain, show_info=false)
        if steady.cache.maxresidual > 0.1
            # Can't tell a problem with no steady solution from one that's only poorly resolved
            @warn "The steady solution needed for the nonzero boundary values is inaccurate, so this solution will be too (maxresidual = $(steady.cache.maxresidual)). Boundary values that clash at a corner can cause this, and increasing the polynomial degree may help. It won't help if the domain has a hole, or if there's no steady solution, e.g. because of a net flux through the boundary."
        end
    end

    if isnothing(steady)
        u₀ = initial
        forcing = U \ f
    else
        u₀ = (x,y) -> sample(initial, x, y) - steady(x, y; mask=false)
        forcing = zeros(eltype(H), size(H, 1))
    end
    y₀ = U \ u₀

    if show_info
        # How closely the initial condition can be represented. Large if it violates the boundary conditions.
        values = [sample(u₀, x, y) for (x,y) in U.points]
        initial_misfit = norm(U.Q*y₀ - values) / max(norm(values), eps(real(eltype(H))))
        steady_maxresidual = isnothing(steady) ? nothing : steady.cache.maxresidual
        @info "" size(H) initial_misfit steady_maxresidual
    end
    T = promote_type(eltype(H), eltype(forcing), eltype(y₀))
    TimeDependentSolution(T.(H), U, T.(forcing), T.(y₀), steady)
end

# Modes that are too fine to be resolved can have eigenvalues with the wrong real part. That's harmless if they decay,
# but if not they can swamp the solution. They're unphysical if they grow faster than every resolved mode.
function check_growth(H, U, V, L)
    λ = eigvals(H)
    slowest = length(λ) > 1 ? partialsort(abs.(λ), 2) : abs(λ[1])  # as one may be zero
    maximum(real, λ) > slowest/100 || return

    E = eigen(H)
    resolved = map(eachindex(E.values)) do j
        c = U.C * E.vectors[:, j]
        norm(V*(L*c) - E.values[j]*(V*c)) < 0.1 * max(abs(E.values[j]), slowest) * norm(V*c)
    end
    growth(which) = maximum(real, E.values[which]; init=zero(real(eltype(H))))
    if growth(.!resolved) > growth(resolved) + slowest/100
        error("This problem can't be solved reliably, because modes too fine to be resolved would grow without bound. ",
            "This happens for problems with little or no damping, such as Schrödinger's equation, unless the domain is a rectangle. ",
            "Otherwise, increasing the polynomial degree may help.")
    end
end

iszerorhs(rhs) = rhs isa Union{Number, Polynomial} && iszero(rhs)

(u::TimeDependentSolution)(t::Real) = solution_at(u, t, (propagator(u, t) * [u.y₀; 1])[1:end-1])

function (u::TimeDependentSolution)(times::AbstractRange{<:Real})
    if length(times) < 2 || step(times) < 0
        return [u(t) for t in times]
    end
    z = propagator(u, first(times)) * [u.y₀; 1]
    E = propagator(u, step(times))
    map(enumerate(times)) do (i, t)
        i > 1 && (z = E*z)
        solution_at(u, t, z[1:end-1])
    end
end
(u::TimeDependentSolution)(times::AbstractVector{<:Real}) = [u(t) for t in times]

# Maps [y(0); 1] to [y(t); 1]. The extra row and column account for the forcing, even if H is singular.
function propagator(u::TimeDependentSolution{FloatType}, t) where FloatType
    t ≥ 0 || error("The time must not be negative.")
    k = length(u.y₀)
    exp(real(FloatType)(t) * [u.H u.f; zeros(FloatType, 1, k+1)])
end

function solution_at(u::TimeDependentSolution, t, y)
    c = u.U.C * y
    if !isnothing(u.steady)
        c += u.steady.c
    end
    reconstitute(c, u.U.boundingbox, u.U.domain; cache=(; time=t))
end

Base.show(io::IO, ::TimeDependentSolution) = print(io, "Time-dependent solution u. Use u(t) for the solution at time t.")
