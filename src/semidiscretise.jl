"""
    H, U = semidiscretise(L, bcs...; domain)

Reduce the time-dependent problem `∂u/∂t = L*u`, with homogeneous boundary conditions such as `B(left) => 0`
or `B(left)*∂x => 0`, to a system of ordinary differential equations `y' = H*y`.

`H` is a square `Matrix`. `U` acts like a matrix whose columns are functions on the domain:

  * `U \\ u₀` gives the vector `y` that best fits `u₀` in the domain. Here `u₀` can be a function of `(x,y)`,
    a solution, a polynomial in `x` or `y`, or a number. If `u₀` doesn't satisfy the boundary conditions, the
    fit is to the closest function that does.
  * `U * y` gives the corresponding solution, which can be evaluated and plotted.

For example, the solution of the heat equation at time `t` is

    H, U = semidiscretise(∂x^2 + ∂y^2, bcs; domain)
    u = U * exp(t*H) * (U \\ u₀)

A steady forcing term `f` gives `y' = H*y + U\\f`.
"""
function semidiscretise(L, bcs...; domain)
    H, U, _ = reduce_operator(L, ungroup(bcs), domain)
    H, U
end

# The functions with Chebyshev coefficients C*R. The columns of Q are the values of the functions with
# coefficients C at points inside the domain, and are orthonormal.
struct FunctionBasis{FloatType, Transform, Points, BoundingBox, Domain}
    C::Matrix{FloatType}
    Q::Matrix{FloatType}
    R::Transform
    points::Points
    boundingbox::BoundingBox
    domain::Domain
end

(Base.:*)(U::FunctionBasis, M::AbstractMatrix) = FunctionBasis(U.C, U.Q, U.R*M, U.points, U.boundingbox, U.domain)
(Base.:*)(U::FunctionBasis, y::AbstractVector) = reconstitute(U.C*(U.R*y), U.boundingbox, U.domain; cache=(;))
(Base.:*)(::FunctionBasis, ::AbstractVector{<:Complex}) = error("Complex solutions aren't supported. Use real(y) or imag(y).")

function (Base.:\)(U::FunctionBasis, f)
    values = [sample(f, x, y) for (x,y) in U.points]
    all(isfinite, values) || error("The function must be finite everywhere in the domain.")
    U.R \ (U.Q' * values)
end
sample(f, x, y) = f(x, y)
sample(val::Number, x, y) = val
sample(p::Polynomial{T, :x₁}, x, y) where T = p(x)
sample(p::Polynomial{T, :x₂}, x, y) where T = p(y)

function Base.show(io::IO, U::FunctionBasis)
    nfunctions = U.R isa AbstractMatrix ? size(U.R, 2) : size(U.C, 2)
    print(io, "FunctionBasis with ", nfunctions, " functions")
end

# Returns H and U as above, and the matrix V that evaluates a polynomial at the points in the domain
function reduce_operator(L, bcs, domain)

    check_homogeneous_problem(L, bcs)
    boundingbox = first(first(bcs)).boundingbox
    FloatType = eltype(L)
    FloatType <: Union{Float32, Float64} || error("Only Float32 and Float64 are supported here.")
    N = size(L, 1)
    n = round(Int, sqrt(1/4 + 2*N) - 3/2)
    tol = eps(FloatType)^(5/8)

    # The PDE operator acts on the whole bounding box, but the boundary conditions say nothing about the
    # part of the box outside the domain. Modes that live there are spurious, and may even grow.
    # So: keep only polynomials that satisfy the boundary conditions...
    Z = boundary_nullspace(first.(bcs), tol)

    # ... and of those, only the combinations that are visible from inside the domain
    V, points = sample_matrix(FloatType, n, boundingbox, domain)
    F = svd(V*Z)
    k = count(>(tol*F.S[1]), F.S)
    Q = F.U[:, 1:k]
    C = Z * (F.V[:, 1:k] ./ F.S[1:k]')  # so that V*C = Q

    H = Q' * (V * (L*C))
    H, FunctionBasis(C, Q, LinearAlgebra.I, points, boundingbox, domain), V
end

function check_homogeneous_problem(L, bcs)
    L isa Pair && error("Pass the operator on its own, without a right hand side.")
    check_boundary_conditions(bcs)
    if !all(iszerorhs, last.(bcs))
        error("Boundary conditions for this kind of problem must have zero on the right hand side.")
    end
end

function check_boundary_conditions(bcs)
    isempty(bcs) && error("Must specify at least one boundary condition.")
    for bc in bcs
        if !(bc isa Pair && first(bc) isa MatrixAndFunction)
            error("Each boundary condition must be of the form B(boundary) => 0, or another right hand side where allowed. To collect them, use a tuple.")
        end
    end
end

# Orthonormal basis for the coefficients of polynomials that satisfy the boundary conditions
function boundary_nullspace(boundary_operators, tol)
    blocks = map(boundary_operators) do mf
        rows = [i for i in axes(mf.A, 1) if !all(iszero, @view mf.A[i,:])]
        mf.A[rows,:] / norm(mf.A)  # put values and derivatives on an equal footing
    end
    F = svd(reduce(vcat, blocks), full=true)
    F.V[:, count(>(tol*F.S[1]), F.S)+1:end]
end

# Matrix that evaluates a polynomial, given its coefficients, at the points of a Chebyshev grid on the
# bounding box that lie inside the domain, and the points themselves
function sample_matrix(FloatType, n, boundingbox, domain)
    ax, bx = endpoints(first(boundingbox))
    ay, by = endpoints(last(boundingbox))
    boundaries = domget.(domain)
    x(s) = (ax+bx)/2 + s*(bx-ax)/2
    y(t) = (ay+by)/2 + t*(by-ay)/2
    inside(s, t) = !isnan(nanwrapeval((x,y) -> one(x), x(s), y(t), boundaries, boundingbox))

    N = (n+1)*(n+2)÷2
    m = 2*(n+1)
    local θ, points
    while true
        θ = [FloatType(π)*(2*k-1)/(2*m) for k = 1:m]
        points = [(k,l) for k = 1:m for l = 1:m if inside(cos(θ[k]), cos(θ[l]))]
        # a domain that's only a small part of its bounding box needs a finer grid
        (length(points) ≥ 3*N || m ≥ 16*(n+1)) && break
        m *= 2
    end
    isempty(points) && error("No points of the bounding box are inside the domain.")

    T = [cos(i*θ[k]) for k = 1:m, i = 0:n]
    V = zeros(FloatType, length(points), N)
    for (col, (i,j)) in enumerate((i,j) for i=0:n for j=0:n if i+j ≤ n)
        for (row, (k,l)) in enumerate(points)
            V[row,col] = T[k,i+1]*T[l,j+1]
        end
    end
    V, [(x(cos(θ[k])), y(cos(θ[l]))) for (k,l) in points]
end
