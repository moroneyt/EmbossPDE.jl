module EmbossPDE

import GenericLinearAlgebra
import IntervalSets
import LinearAlgebra
import Polynomials

using IntervalSets: endpoints, (..)
using LinearAlgebra: svd, svd!, qr!, eigen, eigvals, diag, norm
using Polynomials: Polynomial, ChebyshevT

import Base: +, -, *, \

export operators, variables, solve, eigenmodes, semidiscretise, ∂t, (..)

struct PDESolution{FloatType, Iter, CacheNamedTuple, Box} <: Function
    n::Int
    c::Vector{FloatType}
    boundingbox::Box
    dom::Iter
    cache::CacheNamedTuple
end
coeffs(u::PDESolution) = u.c
# Operations that give another solution. For anything else use composition, e.g. abs ∘ u
Base.real(u::PDESolution) = PDESolution(u.n, real(u.c), u.boundingbox, u.dom, u.cache)
Base.imag(u::PDESolution) = PDESolution(u.n, imag(u.c), u.boundingbox, u.dom, u.cache)
Base.conj(u::PDESolution) = PDESolution(u.n, conj(u.c), u.boundingbox, u.dom, (;))

# Keep the solution innermost, so f ∘ (g ∘ u) becomes (f ∘ g) ∘ u and plotting can always find it
Base.:∘(f, g::ComposedFunction{<:Any,<:PDESolution}) = (f ∘ g.outer) ∘ g.inner

# Apply an operator to a solution, e.g. ∂x*u or (∂x^2 + ∂y^2)*u
function (Base.:*)(A::AbstractMatrix, u::PDESolution)
    if size(A, 2) != length(u.c)
        error("The operator and the solution have different polynomial degrees. Use the operators that the solution was computed with.")
    end
    reconstitute(A*u.c, u.boundingbox, u.dom; cache=(;))
end

(Base.:*)(a::Number, u::PDESolution) = reconstitute(a*u.c, u.boundingbox, u.dom; cache=(;))
(Base.:*)(u::PDESolution, a::Number) = a*u
(Base.:/)(u::PDESolution, a::Number) = reconstitute(u.c/a, u.boundingbox, u.dom; cache=(;))
(Base.:-)(u::PDESolution) = -1*u
(Base.:+)(u::PDESolution, v::PDESolution) = combine(+, u, v)
(Base.:-)(u::PDESolution, v::PDESolution) = combine(-, u, v)

function combine(op, u, v)
    if u.n != v.n || u.boundingbox != v.boundingbox
        error("Solutions can only be combined if they have the same polynomial degree and bounding box.")
    end
    dom = u.dom == v.dom ? u.dom : (u.dom..., v.dom...)  # where both are defined
    reconstitute(op(u.c, v.c), u.boundingbox, dom; cache=(;))
end
domain(u::PDESolution) = domget.(u.dom)
boundingbox(u::PDESolution) = u.boundingbox
domget(d::Base.Fix2) = (d.f, d.x)   # convert ≤(blah) to (≤, blah)
domget(d) = d

struct SubstitutionOperator{FloatType}
    n::Int
    nodes::Vector{FloatType}
    boundingbox::Tuple{IntervalSets.ClosedInterval{FloatType}, IntervalSets.ClosedInterval{FloatType}}
end
(B::SubstitutionOperator)(s) = subs(s, B.n, B.nodes; prefun=identity, boundingbox=B.boundingbox) # y => f(x)
function (B::SubstitutionOperator)(s::Tuple) # x => f(y), a..b  or  y => f(x), a..b
    var = first(first(s))
    if var == Polynomial(:x₁)
        aa, bb = endpoints(last(B.boundingbox))  # careful here, if x is the variable, then the bounds are for y
    elseif var == Polynomial(:x₂)
        aa, bb = endpoints(first(B.boundingbox))
    else
        error("Internal error: Confused by variable substitution.")
    end

    to_minus_one_one = var -> (bb + aa - 2*var)/(-bb + aa)

    a,b = to_minus_one_one.(endpoints(last(s)))
    prefun = node -> (node+1)/2 * (b-a) + a  # map (-1,1) to (a,b)
    subs(first(s), B.n, B.nodes; prefun, boundingbox=B.boundingbox)
end

struct MatrixAndFunction{FloatType, FunctionType, Box}
    A::Matrix{FloatType}
    f::FunctionType
    var::Symbol  # the variable that f is a function of
    boundingbox::Box
end
MatrixAndFunction(A, f, var, boundingbox) = MatrixAndFunction{eltype(A), typeof(f), typeof(boundingbox)}(A, f, var, boundingbox)

function (Base.:*)(mf::MatrixAndFunction, other::Union{Number, AbstractMatrix}) # e.g. B(blah)*∂x
    MatrixAndFunction(mf.A*other, mf.f, mf.var, mf.boundingbox)
end
(Base.:*)(a::Number, mf::MatrixAndFunction) = mf*a # e.g. 2*B(blah) + B(blah)*∂x
function (Base.:-)(mf::MatrixAndFunction, mf2::MatrixAndFunction) # e.g. B(blah) - B(bleh)
    @assert mf.f == mf2.f
    @assert mf.var == mf2.var
    @assert mf.boundingbox == mf2.boundingbox
    MatrixAndFunction(mf.A-mf2.A, mf.f, mf.var, mf.boundingbox)
end
function (Base.:-)(mf::MatrixAndFunction) # e.g. -B(blah)
    MatrixAndFunction(-mf.A, mf.f, mf.var, mf.boundingbox)
end
function (Base.:+)(mf::MatrixAndFunction, mf2::MatrixAndFunction) # e.g. B(blah) + B(bleh)  (but why?)
    @assert mf.f == mf2.f
    @assert mf.var == mf2.var
    @assert mf.boundingbox == mf2.boundingbox
    MatrixAndFunction(mf.A+mf2.A, mf.f, mf.var, mf.boundingbox)
end

chebT(FloatType, n) = ChebyshevT(FloatType.(LinearAlgebra.I(n+1)[n+1,:]))
chebT(FloatType, n, symbol) = ChebyshevT(FloatType.(LinearAlgebra.I(n+1)[n+1,:]), symbol)

function diffx(FloatType, n; degree::Integer=1)
    D1d = D1dmat(FloatType, n)^degree
    D = kron(D1d,LinearAlgebra.I(n+1))
    idx = (i+j for i=0:n for j=0:n) .≤ n
    D[idx, idx]
end

function diffy(FloatType, n; degree::Integer=1)
    D1d = D1dmat(FloatType, n)^degree
    D = kron(LinearAlgebra.I(n+1),D1d)
    idx = (i+j for i=0:n for j=0:n) .≤ n
    D[idx, idx]
end

function mulx(FloatType, n)
    X1d = X1dmat(FloatType, n)
    X = kron(X1d,LinearAlgebra.I(n+1))
    idx = (i+j for i=0:n for j=0:n) .≤ n
    X[idx, idx]
end

function muly(FloatType, n)
    Y1d = X1dmat(FloatType, n)
    Y = kron(LinearAlgebra.I(n+1),Y1d)
    idx = (i+j for i=0:n for j=0:n) .≤ n
    Y[idx, idx]
end

# Multiply by f(x,y). With x = cos(θ) and y = cos(φ), f = ∑ G[|p|,|q|] cos(pθ) cos(qφ) over all integers p, q,
# and the products with Tᵢ(x) = cos(iθ) and Tⱼ(y) = cos(jφ) follow from cos(a)cos(b) = (cos(a+b) + cos(a-b))/2.
function mulf(FloatType, f, n, boundingbox)
    np = 4*n
    θ = [(2 * FloatType(k) - 1) * FloatType(π) / (2 * FloatType(np)) for k = 1:np]
    xs, ys = (((a, b) = endpoints(i); (a + b)/2 .+ (b - a)/2 .* cos.(θ)) for i in boundingbox)
    f = unmasked(f)
    values = [f(x, y) for x in xs, y in ys]
    if !all(isfinite, values)
        error("The function in F(f) must be finite over the whole bounding box, not just the domain.")
    end
    C = [cos(p*t) for p = 0:2*n, t in θ] / np
    G = C * values * transpose(C)

    degrees = [(i, j) for i = 0:n for j = 0:n-i]
    M = Matrix{eltype(G)}(undef, length(degrees), length(degrees))
    Threads.@threads for col in eachindex(degrees)
        i, j = degrees[col]
        for (row, (r, s)) in pairs(degrees)
            m = G[abs(r-i)+1, abs(s-j)+1] + G[r+i+1, abs(s-j)+1] + G[abs(r-i)+1, s+j+1] + G[r+i+1, s+j+1]
            M[row, col] = m / ((r == 0 ? 2 : 1) * (s == 0 ? 2 : 1))
        end
    end
    M
end

# The PDE is enforced over the whole bounding box, so a solution that appears in one is needed outside its domain too
unmasked(f) = f
unmasked(u::Union{PDESolution, ComposedFunction{<:Any,<:PDESolution}}) = (x, y) -> u(x, y; mask=false)

function D1dmat(FloatType, n)
    D = zeros(FloatType, n+1,n+1)
    for j = 1:n+1
        p = chebT(FloatType, j-1)
        cd2p = Polynomials.coeffs(Polynomials.derivative(p))
        D[1:length(cd2p),j] = cd2p
    end
    round.(D)   # exact values are integers
end

function X1dmat(FloatType, n)
    X = zeros(FloatType, n+1,n+1)
    for j = 1:n+1
        p = chebT(FloatType, j-1)
        cxp = Polynomials.coeffs(ChebyshevT((0,1))*p)
        len = min(n+1, length(cxp))
        X[1:len,j] = cxp[1:len]
    end
    X
end

function project(FloatType, f::Function, n, var, prefun, boundingbox)
    np = 2*n
    prenodes = [(2 * FloatType(k) - 1) * FloatType(π) / (2 * FloatType(np)) for k = np:-1:1]
    nodes = cos.(prenodes)
    project(f, n, nodes, var, prefun, boundingbox)
end

# f could be a function of x or y or x and y
function project(f::Function, n::Integer, nodes, var, prefun, boundingbox)
    @debug "project(function)"
    f = unmasked(f)
    T(n,x) = cos(n*acos(x))
    W = reduce(hcat, T.(i,nodes) for i=0:n)
    rows = 1 .+ [0;cumsum(n+1:-1:2)]

    ax, bx = endpoints(first(boundingbox))
    x_from_minus_one_one = x -> ax - (1 + x)*(-bx/2 + ax/2)
    x_to_minus_one_one = x -> (bx + ax - 2*x)/(-bx + ax)

    ay, by = endpoints(last(boundingbox))
    y_from_minus_one_one = y -> ay - (1 + y)*(-by/2 + ay/2)
    y_to_minus_one_one = y -> (by + ay - 2*y)/(-by + ay)

    if var == :x₁₂ # f(x,y)
        F = [f(x_from_minus_one_one(xᵢ), y_from_minus_one_one(yⱼ)) for xᵢ in nodes, yⱼ in nodes]
        C = 4*(W' * F * W)/length(nodes)^2  # double integral over x,y, one variable at a time
        c = [C[i+1,j+1] for i=0:n for j=0:n if i+j ≤ n]
        c[1:n+1] /= 2   # for y
        c[rows] /= 2    # for x
    elseif var == :x₁ # f(x), cheap way
        cx = 2*W'*f.(x_from_minus_one_one.(prefun.(nodes)))/length(nodes)
        cx[1] /= 2
        c = zeros(eltype(cx), (n+2)*(n+1)÷2)
        c[rows] .= cx
    elseif var == :x₂ # f(y), cheap way
        cy = 2*W'*f.(y_from_minus_one_one.(prefun.(nodes)))/length(nodes)
        cy[1] /= 2
        c = zeros(eltype(cy), (n+2)*(n+1)÷2)
        c[1:n+1] .= cy
    else
        error("Internal error: confused about variable of substitution.")
    end
    c
end

function project(FloatType, p::Polynomial{T, :x₁}, n, var, prefun, boundingbox) where T
    @debug "project(poly(x)) fast path"
    if var == :x₂  # but we can see that the polynomial is in terms of x₁
        error("The function should be of :x₂")
    end
    @assert length(p) ≤ n

    ax, bx = endpoints(first(boundingbox))
    x_from_minus_one_one = x -> ax - (1 + x)*(-bx/2 + ax/2)
    x_to_minus_one_one = x -> (bx + ax - 2*x)/(-bx + ax)

    rows = 1 .+ [0;cumsum(n+1:-1:2)]
    N = (n+1)*(n+2)÷2
    pp = p(x_from_minus_one_one(prefun(Polynomial(:x₁))))
    pc = convert(ChebyshevT{FloatType, :x₁}, pp)
    c = Polynomials.coeffs(pc)
    C = zeros(eltype(c), N)
    len = min(length(c),n+1)
    C[rows[1:len]] .= c[1:len]
    C
end

function project(FloatType, p::Polynomial{T, :x₂}, n, var, prefun, boundingbox) where T
    @debug "project(poly(y)) fast path"
    if var == :x₁  # but we can see that the polynomial is in terms of x₂
        error("The function should be of :x₁")
    end
    @assert length(p) ≤ n

    ay, by = endpoints(last(boundingbox))
    y_from_minus_one_one = y -> ay - (1 + y)*(-by/2 + ay/2)
    y_to_minus_one_one = y -> (by + ay - 2*y)/(-by + ay)

    N = (n+1)*(n+2)÷2
    pp = p(y_from_minus_one_one(prefun(Polynomial(:x₂))))
    pc = convert(ChebyshevT{FloatType, :x₂}, pp)
    c = Polynomials.coeffs(pc)
    C = zeros(eltype(c), N)
    len = min(length(c),n+1)
    C[1:len] .= c[1:len]
    C
end

function project(FloatType, val::Number, n, var, prefun, boundingbox)
    @debug "project(number) fast path"
    N = (n+1)*(n+2)÷2
    C = zeros(FloatType, N)
    C[1] = val
    C
end

# Convenience function so you can do x => f instead of :x₁ => f
function subs(s::Pair{Polynomial{T, :x₁}, F}, n, nodes; prefun, boundingbox) where {T,F}
    if s[1] == Polynomials.variable(:x₁)  # and not, say, x^2 or something
        subs(:x₁=>s[2], n, nodes; prefun, boundingbox)
    else
        error("You can only substitute for x₁ or x₂.")
    end
end

# Convenience function so you can do y => f instead of :x₂ => f
function subs(s::Pair{Polynomial{T, :x₂}, F}, n, nodes; prefun, boundingbox) where {T,F}
    if s[1] == Polynomials.variable(:x₂)  # and not, say, y^2 or something
        subs(:x₂=>s[2], n, nodes; prefun, boundingbox)
    else
        error("You can only substitute for x₁ or x₂.")
    end
end

check_var_constency(var::Symbol, ::Polynomial{T, :x₁}) where T = var == :x₂
check_var_constency(var::Symbol, ::Polynomial{T, :x₂}) where T = var == :x₁
check_var_constency(var::Symbol, _) = true  # for all we know

function subs(s::Pair{Symbol, F}, n, nodes; prefun, boundingbox) where F
    if !check_var_constency(s[1], s[2])
        error("Invalid variable substitution: same variable on either side.")
    end
    if s[1] == :x₁
        subsx(s[2], n, nodes; prefun, boundingbox)
    elseif s[1] == :x₂
        subsy(s[2], n, nodes; prefun, boundingbox)
    else
        error("Symbol must be :x₁ or :x₂.")
    end
end

# Boundaries are evaluated at points mapped to [-1,1]. Tidy up any that are outside by rounding error
# only, and otherwise explain the problem in terms of the user's own coordinates.
function check_inside_box(points, interval, message)
    worst = argmax(p -> abs(primal(p)), points)
    if abs(primal(worst)) > 1 + sqrt(eps(typeof(primal(worst))))
        a, b = endpoints(interval)
        value = Float64(primal(a + (1 + worst)*(b - a)/2))
        error(message, " (it reaches ", round(value, sigdigits=4), ", outside ", Float64(primal(a)), "..", Float64(primal(b)), "). ",
            "Enlarge the bounding box passed to `operators`, or restrict the boundary to a range, e.g. (y => f, a..b).")
    end
    [abs(primal(p)) > 1 ? oftype(p, sign(primal(p))) : p for p in points]
end

function subsx(funy, n, nodes; prefun, boundingbox)
    @debug "subsx(funy)"

    ax, bx = endpoints(first(boundingbox))
    x_from_minus_one_one = x -> ax - (1 + x)*(-bx/2 + ax/2)
    x_to_minus_one_one = x -> (bx + ax - 2*x)/(-bx + ax)

    ay, by = endpoints(last(boundingbox))
    y_from_minus_one_one = y -> ay - (1 + y)*(-by/2 + ay/2)
    y_to_minus_one_one = y -> (by + ay - 2*y)/(-by + ay)

    funywrap = y -> x_to_minus_one_one(funy(y_from_minus_one_one(y)))

    N = (n+1)*(n+2)÷2
    FloatType = typeof(nodes[1]*prefun(nodes[1])*funywrap(prefun(nodes[1])))
    A = zeros(FloatType, N,N)
    T(n,x) = cos(n*acos(x))
    W = reduce(hcat, T.(i,nodes) for i=0:n)
    ynodes = check_inside_box(prefun.(nodes), last(boundingbox), "The range of y for a boundary x = f(y) extends outside the bounding box")
    xnodes = check_inside_box(funywrap.(ynodes), first(boundingbox), "A boundary x = f(y) leaves the bounding box in x")
    V = reduce(hcat, T.(i,ynodes) for i=0:n)
    Y = reduce(hcat, T.(i,xnodes) for i=0:n)
    # S = reduce(hcat, Y[:,i+1] .* V[:,j+1] for i=0:n for j=0:n if i+j ≤ n)  # too slow
    idx = [(i,j) for i=0:n for j=0:n if i+j ≤ n]
    S = zeros(FloatType, length(nodes), length(idx))
    Threads.@threads for k in eachindex(idx)
        (i,j) = idx[k]
        @views S[:,k] .= Y[:,i+1] .* V[:,j+1]
    end
    A[1:n+1, :] .= 2*W'*S/length(nodes)
    A[1,:] ./= 2
    MatrixAndFunction(A, prefun, :x₂, boundingbox)
end

function subsy(funx, n, nodes; prefun, boundingbox)
    @debug "subsy(funx)"

    ax, bx = endpoints(first(boundingbox))
    x_from_minus_one_one = x -> ax - (1 + x)*(-bx/2 + ax/2)
    x_to_minus_one_one = x -> (bx + ax - 2*x)/(-bx + ax)

    ay, by = endpoints(last(boundingbox))
    y_from_minus_one_one = y -> ay - (1 + y)*(-by/2 + ay/2)
    y_to_minus_one_one = y -> (by + ay - 2*y)/(-by + ay)

    funxwrap = x -> y_to_minus_one_one(funx(x_from_minus_one_one(x)))

    N = (n+1)*(n+2)÷2
    FloatType = typeof(nodes[1]*prefun(nodes[1])*funxwrap(prefun(nodes[1])))
    A = zeros(FloatType, N,N)
    rows = 1 .+ [0;cumsum(n+1:-1:2)]
    T(n,x) = cos(n*acos(x))
    W = reduce(hcat, T.(i,nodes) for i=0:n)
    xnodes = check_inside_box(prefun.(nodes), first(boundingbox), "The range of x for a boundary y = f(x) extends outside the bounding box")
    ynodes = check_inside_box(funxwrap.(xnodes), last(boundingbox), "A boundary y = f(x) leaves the bounding box in y")
    V = reduce(hcat, T.(i,xnodes) for i=0:n)
    Y = reduce(hcat, T.(i,ynodes) for i=0:n)
    # S = reduce(hcat, V[:,i+1] .* Y[:,j+1] for i=0:n for j=0:n if i+j ≤ n) # too slow
    idx = [(i,j) for i=0:n for j=0:n if i+j ≤ n]
    S = zeros(FloatType, length(nodes), length(idx))
    Threads.@threads for k in eachindex(idx)
        (i,j) = idx[k]
        @views S[:,k] .= V[:,i+1] .* Y[:,j+1]
    end
    A[rows, :] .= 2*W'*S/length(nodes)
    A[1,:] ./= 2

    MatrixAndFunction(A, prefun, :x₁, boundingbox)
end

function subsx(val::Number, n, nodes; prefun, boundingbox)
    @debug "subsx(number) fast path"
    FloatType = eltype(nodes)
    floatval = FloatType(val)
    subsx(y->floatval, n, nodes; prefun, boundingbox)
end

function subsy(val::Number, n, nodes; prefun, boundingbox)
    @debug "subsy(number) fast path"
    FloatType = eltype(nodes)
    floatval = FloatType(val)
    subsy(x->floatval, n, nodes; prefun, boundingbox)
end

"""
    ∂x, ∂y, B, X, Y, F = operators(n; maxdegree=1)
    ∂x, ∂y, B, X, Y, F = operators(boundingbox, n; maxdegree=1)
    ∂x, ∂y, B, X, Y, F = operators(FloatType, boundingbox, n; maxdegree=1)

The building blocks for writing down a PDE and its boundary conditions, using polynomials of degree `n`.
Take as many as you need, e.g. `∂x, ∂y, B = operators(30)`.

The bounding box is `[-1..1, -1..1]` by default, and the number type is `Float64`. The box must contain the domain, and should fit it tightly for the
best accuracy.

  * `∂x`, `∂y` are the derivatives. They're matrices, so use `∂x^2 + ∂y^2`, `∂x*∂y` and so on.
  * `B(boundary)` restricts to a boundary: `B(bottom) => 0` fixes the value there, `B(bottom)*∂y => 0` the normal
    derivative, and `B(bottom) + B(bottom)*∂y => 0` a combination.
  * `X`, `Y` multiply by `x` and `y`.
  * `F(f)` multiplies by the function `f(x,y)`, e.g. `F((x,y) -> exp(x*y))`, which must be finite over the whole bounding
    box. It can involve a solution, e.g. `F(u)*∂x` or `F(exp ∘ u)`, for solving nonlinear problems by iteration.

Many functions can also be written directly in terms of `X` and `Y`, e.g. `sin(X)` or `inv(2I + X)`. Don't use dots:
`sin.(X)` is something else, and gives the wrong answer.

A boundary is `y => f(x)` or `x => f(y)`, where the right hand side is a number, a polynomial or a function. If it
doesn't span the bounding box, give a range too:

    x, y = variables()
    bottom = y => -1
    left   = x => (y-3)/4
    arc    = y => x -> sqrt(1-x^2)
    top    = y => 1, -1/2..1/2     # only for x between -1/2 and 1/2

With `maxdegree=k`, `∂x` and `∂y` are instead tuples of the derivatives up to order `k`, so that `∂x[2]` is the
second derivative.

See also [`variables`](@ref), [`solve`](@ref).
"""
function operators(FloatType, boundingbox_, n; maxdegree::Integer=1)
    np = 2*n
    prenodes = [(2 * FloatType(k) - 1) * FloatType(π) / (2 * FloatType(np)) for k = np:-1:1]
    nodes = cos.(prenodes)

    # promote bounding box to FloatType
    boundingbox = Tuple(..(FloatType.(endpoints(i))...) for i in boundingbox_) # any tidier way?

    ax, bx = endpoints(first(boundingbox))
    scalex = (bx - ax) / 2
    shiftx = (bx + ax) / 2

    ay, by = endpoints(last(boundingbox))
    scaley = (by - ay) / 2
    shifty = (by + ay) / 2

    Dx = diffx(FloatType, n) / scalex
    Dy = diffy(FloatType, n) / scaley

    if maxdegree > 1
        Dx = tuple(Dx, (diffx(FloatType, n; degree=k) / scalex^k for k=2:maxdegree)...)
        Dy = tuple(Dy, (diffy(FloatType, n; degree=k) / scaley^k for k=2:maxdegree)...)
    end

    B = SubstitutionOperator{FloatType}(n, nodes, boundingbox)

    X = mulx(FloatType, n) * scalex + LinearAlgebra.I * shiftx
    Y = muly(FloatType, n) * scaley + LinearAlgebra.I * shifty

    F = f -> mulf(FloatType, f, n, boundingbox)

    Dx, Dy, B, X, Y, F
end

operators(boundingbox, n; maxdegree=1) = operators(Float64, boundingbox, n; maxdegree)
operators(n; maxdegree=1) = operators(Float64, [-1..1, -1..1], n; maxdegree)

"""
    x, y = variables()

The variables `x` and `y`, for writing down boundaries such as `y => (x+1)/2` and boundary values such as
`B(bottom) => x^2`. They're polynomials, so for anything else use a function, e.g. `B(bottom) => x -> exp(x)`.

See also [`operators`](@ref).
"""
variables() = Polynomials.variable.((:x₁, :x₂))

# TODO: think more about how best to do this type promotion stuff
getrhstype(T, x::Number, var, prefun, boundingbox) = typeof(x)
getrhstype(T, p::Polynomial, var, prefun, boundingbox) = T
function getrhstype(T_, f::Function, var, prefun, boundingbox)
T = real(T_)
f = unmasked(f)

ax, bx = endpoints(first(boundingbox))
x_from_minus_one_one = x -> ax - (1 + x)*(-bx/2 + ax/2)

ay, by = endpoints(last(boundingbox))
y_from_minus_one_one = y -> ay - (1 + y)*(-by/2 + ay/2)

    if var == :x₁₂
        typeof(f(x_from_minus_one_one(zero(T)), y_from_minus_one_one(zero(T))))
    elseif var == :x₁
        typeof(f(x_from_minus_one_one(prefun(zero(T)))))
    else
        typeof(f(y_from_minus_one_one(prefun(zero(T)))))
    end
end

function isemptyrow(row, b)
    iszero(b) && all(iszero, row)
end

function isemptyrow(row, b, rowtol, btol)
    abs(b) ≤ btol && maximum(abs, row) ≤ rowtol
end

# a bit hacky
stripeqns(A) = A, :x₁₂, identity, nothing
stripeqns(mfp::Pair{MatrixAndFunction{M,F,X}, T}) where {M,F,X,T} = first(mfp).A => last(mfp), first(mfp).var, first(mfp).f, first(mfp).boundingbox
# somehow we also need this next one too, in case the boundary conditions are passed by the user in a vector rather than a tuple
stripeqns(mfp::Pair{MatrixAndFunction{M}, T}) where {M,T} = first(mfp).A => last(mfp), first(mfp).var, first(mfp).f, first(mfp).boundingbox

# Equations can be collected in tuples, e.g. solve(pde, bcs; domain) with bcs = (bc1, bc2)
ungroup(eqns...) = mapreduce(ungroup, (a,b) -> (a..., b...), eqns; init=())
ungroup(eqn) = (eqn,)
ungroup(eqns::Tuple) = ungroup(eqns...)

# Catch equations that weren't passed in a form that stripeqns recognises
function check_equations(raweqns)
    for eqn in raweqns
        if eqn isa AbstractVector
            error("Equations must be collected in a tuple, not a vector, e.g. solve(pde, bcs; domain) with bcs = (bc1, bc2).")
        elseif !(eqn isa Pair)
            error("Each equation must be of the form lhs => rhs.")
        elseif first(eqn) isa Union{TimeDerivative, TimeOperator}
            error("A time-dependent PDE must come first, and must involve derivatives in space, e.g. solve(∂t - (∂x^2 + ∂y^2) => 0, bcs; domain, initial).")
        elseif first(eqn) isa MatrixAndFunction && isnothing(last(stripeqns(eqn)))
            # Collecting the PDE and boundary conditions in a vector converts them all to a common type
            error("The PDE and boundary conditions can't be collected in a vector. Use a tuple, e.g. solve(pde, bcs; domain) with bcs = (bc1, bc2).")
        end
    end
end

# Typical size of an operator, used to balance the equations in a way that doesn't depend on the units.
# The size on the whole basis grows rapidly with the degree, which would leave the PDE with too little weight,
# so contributions from degree d are divided by 4^(d-1). Then u, and its derivatives, all have a size of about 1
# (up to 3 for fourth derivatives) if the bounding box is [-1,1]×[-1,1].
function operator_size(A)
    T = real(eltype(A))
    n = round(Int, sqrt(1/4 + 2*size(A,2)) - 3/2)
    degrees = (i+j for i=0:n for j=0:n-i)
    s = maximum(maximum(abs, col) * T(1/4)^max(d-1, 0) for (d, col) in zip(degrees, eachcol(A)))
    iszero(s) ? one(T) : s
end

function assemble(raweqns...)

    # the code just sort of evolved to this point, which looks a bit hacky
    eqns_and_prefuns_and_boundingboxes = stripeqns.(raweqns)
    eqns = getindex.(eqns_and_prefuns_and_boundingboxes, 1)
    vars = getindex.(eqns_and_prefuns_and_boundingboxes, 2)
    prefuns = getindex.(eqns_and_prefuns_and_boundingboxes, 3)
    boundingboxes = getindex.(eqns_and_prefuns_and_boundingboxes, 4)

    ubb = unique(boundingboxes)
    # We expect to get [nothing, boundingbox] from the PDE and its boundary conditions.
    # The PDE tells you nothing about bounding box, whereas the boundary conditions
    # each smuggle in a copy of the bounding box, which should all agree.

    if length(ubb) == 1
        error("Must specify a PDE and boundary conditions.")
    end

    if length(ubb) == 2
        if !isnothing(ubb[1]) && !isnothing(ubb[2]) # one should be the PDE
            error("Internal error: confused about bounding boxes.")
        end
    end

    if length(ubb) > 2 # somehow we have more than one distinct bounding box
        error("Internal error: confused about bounding boxes.")
    end

    boundingbox = something(ubb[1], ubb[2])

    N = size(first(eqns[1]), 1)  # all matrices are the same size
    n = round(Int, sqrt(1/4 + 2*N) - 3/2)
    neq = length(eqns)

    # TODO: think more about how best to do this type promotion stuff
    MatrixFloatType = typeof(sum(zero.(eltype.(first.(eqns)))))
    RHSTypes = getrhstype.(MatrixFloatType, last.(eqns), vars, prefuns, (boundingbox,))
    RHSFloatType = typeof(zero(MatrixFloatType) + sum(zero.(RHSTypes)))

    # Assemble right hand side first, because...
    B = zeros(RHSFloatType, N, length(eqns))
    for (j,fun) in pairs(last.(eqns))
        B[:,j] = project(RHSFloatType, fun, n, vars[j], prefuns[j], boundingbox)
    end

    # ...we might want to omit rows from [A b] that are entirely zeros
    keeprow = ones(Bool, N, neq)
    # keeprow = trues(N, neq)   # BitMatrix, not thread-safe
    for j = 1:neq
        Aj = first(eqns[j])
        # Each equation is judged against its own scale, and its matrix and right hand side
        # separately, so that a large PDE operator or forcing term can't swamp genuine rows.
        Acutoff = eps(real(MatrixFloatType)) * maximum(abs, Aj)
        bcutoff = eps(real(MatrixFloatType)) * maximum(abs, @view B[:,j])
        Threads.@threads for i = 1:N
            @views if isemptyrow(Aj[i,:], B[i,j], Acutoff, bcutoff)
                keeprow[i,j] = false
            end
        end
    end

    # Scale each equation so that the balance between them doesn't depend on the units
    scales = [1 / operator_size(first(eqns[j])) for j = 1:neq]

    # Now copy across the rows that we want to keep.
    nkeepeq = sum(keeprow)
    A = Matrix{MatrixFloatType}(undef, nkeepeq, N)
    b = Vector{RHSFloatType}(undef, nkeepeq)
    blockidxs = [0; cumsum(sum(keeprow, dims=1)[:])]
    @assert blockidxs[end] == nkeepeq
    for j = 1:neq
        Aj = first(eqns[j])
        @views A[blockidxs[j]+1:blockidxs[j+1], :] = Aj[keeprow[:,j], :]
        @views b[blockidxs[j]+1:blockidxs[j+1]] = B[keeprow[:,j], j]
        A[blockidxs[j]+1:blockidxs[j+1], :] .*= scales[j]
        b[blockidxs[j]+1:blockidxs[j+1]] .*= scales[j]
        B[:,j] .*= scales[j]  # keep the full right hand side consistent with A and b
    end

    # Check we didn't stuff up the indexing
    # @assert isequal(reduce(vcat, M for M in first.(eqns))[keeprow[:],:], A)
    # @assert isequal(B[keeprow[:]], b)

A, b, keeprow[:], boundingbox, B[:], scales

end

function factorise!(A; decomp)
    if decomp == :qr
        F = qr!(A, LinearAlgebra.ColumnNorm())
        svals = abs.(diag(F.R))  # sort of not really
    elseif decomp == :svd
        F = svd!(A)
        svals = F.S
    else
        error("Bad decomp.")
    end
    F, svals
end

function linsolve(F, b; decomp, rtol)
    if decomp == :qr
        qrsolve(F, b; rtol)
    elseif decomp == :svd
        svdsolve(F, b; rtol)
    else
        error("Bad decomp.")
    end
end

function qrsolve(F, b; rtol)
    # truncated pivoted QR solve; Julia Base doesn't support custom rtol
    m,n = size(F)
    @assert m ≥ n
    k = searchsortedlast(abs.(diag(F.R)), abs(F.R[1])*rtol, rev=true)
    y = (F.Q' * b)[1:k]
    z = @views [F.R[1:k,1:k] \ y; zeros(Int, n-k)]   # Int so we don't promote by mistake
    z[invperm(F.p)]
end

function svdsolve(F, b; rtol)
    # truncated SVD solve; Julia Base doesn't support custom rtol
    k = searchsortedlast(F.S, F.S[1]*rtol, rev=true)
    @views F.Vt[1:k,:]' * (F.S[1:k] .\ (F.U[:,1:k]' * b))
end

# Relative cutoff below which singular values are discarded. Some combinations of the basis functions
# are nearly zero on the domain but not on the rest of the bounding box. The equations barely see them,
# so their coefficients are mostly amplified rounding error. The cutoff must sit safely above the
# rounding level, but low enough not to discard anything that a smooth solution needs.
default_cutoff(FloatType) = eps(FloatType)^(3/4)

# If the first argument is a tuple, unpack it first to find out if the problem is time-dependent
solve(eqns::Tuple, more...; kwargs...) = solve(ungroup(eqns, more...)...; kwargs...)

"""
    u = solve(pde, bcs...; domain, method=:leastsquares, decomp=:qr, cutoff=nothing, show_info=true)

Solve a linear PDE with boundary conditions, each written as `lhs => rhs`:

    ∂x, ∂y, B = operators(30)
    x, y = variables()
    bottom, right, hypot = y => -1, x => 1, y => x

    pde = ∂x^2 + ∂y^2 => 0
    bcs = (B(bottom) => x^2, B(right) => -y, B(hypot)*(∂x-∂y) => 0)
    u = solve(pde, bcs; domain=(≥(bottom), ≤(right), ≤(hypot)))

The right hand side of the PDE can be a number or a function of `(x,y)`. For a boundary condition it can be a
number, a polynomial, or a function of the variable along the boundary: `x` for `y => f(x)`, and `y` for `x => f(y)`.
Boundary conditions can be separate arguments or collected in tuples, but not in vectors.

`u(x,y)` evaluates the solution, giving `NaN` outside the domain, and `plot(u)` plots it if a Makie backend is loaded.

Operators can be applied to a solution, giving another that can be evaluated and plotted: `∂x*u`, `(∂x^2 + ∂y^2)*u` and so
on. Use the same operators as in the PDE. Those for a different bounding box would give the wrong answer. Solutions
can also be added, subtracted and scaled, e.g. `u - v` or `2u`.

The PDE and boundary conditions can be complex, e.g. `B(right)*∂x - im*k*B(right) => 0`. To plot a complex solution
use `plot(real(u))`, `plot(imag(u))` or `plot(abs ∘ u)`.

Every part of the boundary needs a boundary condition, and boundary values must be continuous, including where
boundaries meet. A missing boundary condition may go unnoticed.

# Options

  * `domain`: a tuple of conditions that hold inside the domain. Each is a boundary with `≤` or `≥`, or a function such
    as `(x,y) -> x^2 + y^2 ≤ 1`.
  * `method`: with `:leastsquares`, the PDE is enforced on the whole bounding box. With `:nullspace`, it's enforced only
    inside the domain, using polynomials that satisfy the boundary conditions, which must have zero right hand sides. Use
    `:nullspace` if the domain has a hole, or the right hand side is singular outside the domain. Otherwise
    `:leastsquares` is faster and usually more accurate.
  * `decomp`: the matrix decomposition, `:qr` or `:svd`. `:svd` is slower and rarely makes a difference.
  * `cutoff`: singular values smaller than this, relative to the largest, are treated as zero. It rarely needs changing.
  * `show_info`: whether to print information about the solve. This includes `maxresidual`, which measures how well the
    equations are satisfied. It's a guide, not a bound on the error. It's also available as `u.cache.maxresidual`.

For time-dependent problems, see [`∂t`](@ref). See also [`operators`](@ref), [`eigenmodes`](@ref).
"""
function solve(raweqns...; domain, method=:leastsquares, decomp=:qr, cutoff=nothing, show_info=true)

    if method ∉ (:leastsquares, :nullspace)
        error("Invalid method.  Must be :leastsquares or :nullspace")
    elseif decomp ∉ (:qr, :svd)
        error("Invalid decomp.  Must be :qr or :svd")
    end

    raweqns = ungroup(raweqns)

    if method == :nullspace  # for domains with holes
        return solve_nullspace(raweqns...; domain, decomp, cutoff, show_info)
    end

    check_equations(raweqns)
    A,b,idx,boundingbox,bfull,scales = assemble(raweqns...)

    if decomp == :qr && size(A,1) < size(A,2)
        error("Not enough equations to determine the solution (", size(A,1), " equations for ", size(A,2), " unknowns). ",
            "Is there a boundary condition on every part of the boundary?")
    end

    eqns = first.(stripeqns.(raweqns))

    FloatType = eltype(A)
    rtol = isnothing(cutoff) ? default_cutoff(real(FloatType)) : cutoff

    # Scale the columns, so that the cutoff doesn't discard low degree polynomials. Their columns are small
    # because derivatives barely see them, but they matter the most.
    colnorms = norm.(eachcol(A))
    colnorms[iszero.(colnorms)] .= 1  # e.g. the constant mode in a pure Neumann problem
    A ./= colnorms'

    F, svals = factorise!(A; decomp)
    c = linsolve(F, b; decomp, rtol) ./ colnorms

    # compute fitted b based on the full inputs as a further check we didn't stuff up
    bfit = reduce(vcat, (scales[i]*(M*c) for (i,M) in pairs(first.(eqns))))
    # bfit = reduce(vcat, (M*c for M in first.(eqns))) # no omitting zero rows here

    # @assert all(iszero, bfit[.!idx])   # TODO: re-enable this check with a suitable tolerance

    N = sum(size(M,1) for M in first.(eqns))
    N1 = size(first(eqns[1]), 1)
    n = round(Int, sqrt(1/4 + 2*N1) - 3/2)
    maxresidual = maximum(abs, b - bfit[idx]) / maximum(abs, b) # relative to scale of b
    if show_info
        @info "" n N size(A) cond(A)=svals[1]/svals[end] maxresidual
    end
    cache = (; svals, maxresidual, residual=bfull-bfit, cutoff=svals[1]*rtol)

    reconstitute(c, boundingbox, domain; cache)
end

function reconstitute(c, boundingbox_, domain; cache)
    N = length(c)
    n = round(Int, sqrt(1/4 + 2*N) - 3/2)

    # promote bounding box to FloatType
    FloatType = real(eltype(c))
    boundingbox = Tuple(..(FloatType.(endpoints(i))...) for i in boundingbox_) # ugh

    PDESolution(n, c, boundingbox, domain, cache)
end

function check_condition(op, var1, var2, fun, range)
    var2 ∉ range || op(var1, fun(var2))
end

function check_condition(op, var1, var2, value::Number, range)
    var2 ∉ range || op(var1, value)
end

function raweval(u, x, y)

    ax, bx = endpoints(first(u.boundingbox))
    x_to_minus_one_one = x -> (bx + ax - 2*x)/(-bx + ax)

    ay, by = endpoints(last(u.boundingbox))
    y_to_minus_one_one = y -> (by + ay - 2*y)/(-by + ay)

    evalcheb2(u.c, u.n, x_to_minus_one_one(x), y_to_minus_one_one(y))
end

# Evaluate ∑ c[k] Tᵢ(x) Tⱼ(y) over i+j ≤ n by nested Clenshaw recurrences (in y, then in x).
# Unlike cos(i*acos(x)), this is differentiable at x = ±1.
# Coefficients are ordered with j varying fastest, and are consumed here from last to first.
function evalcheb2(c, n, x, y)
    @assert length(c) == (n+1)*(n+2)÷2
    z = zero(eltype(c)) * zero(x) * zero(y)
    k = length(c)
    a1 = a2 = z
    for i = n:-1:0
        b1 = b2 = z
        for j = n-i:-1:1
            b1, b2 = 2*y*b1 - b2 + c[k], b1
            k -= 1
        end
        rowsum = y*b1 - b2 + c[k]  # ∑ⱼ c[i,j] Tⱼ(y)
        k -= 1
        i == 0 && return x*a1 - a2 + rowsum
        a1, a2 = 2*x*a1 - a2 + rowsum, a1
    end
end

function destructure_boundary(fun::Function, boundingbox)  # hacky way to support arbitrary mask
    fun, nothing, nothing, nothing
end

function destructure_boundary(boundary, boundingbox)
    op, varfunrange = boundary

    if varfunrange isa Tuple
        var, fun = first(varfunrange)
        range = last(varfunrange)
    else
        var, fun = varfunrange
        if var == Polynomials.variable(:x₁)
            range = last(boundingbox)
        else
            range = first(boundingbox)
        end
    end
    op, var, fun, range
end

function inrange_within_eps(x, range)
    x > range.left - eps(range.left) && x < range.right + eps(range.right)
end

# The plain value of a number, without any derivative information it carries. Whether a point is in
# the domain must depend only on this. Number types that carry derivatives overload it (see ext/).
primal(x) = x

function nanwrapeval(f, x, y, domain, boundingbox)

    # if x ∉ first(boundingbox) || y ∉ last(boundingbox)
    #     return NaN
    # end

    nanval = NaN * x * y  # same type as the inputs, so that any derivatives are NaN too
    xval, yval = primal(x), primal(y)

    if !inrange_within_eps(xval, first(boundingbox)) || !inrange_within_eps(yval, last(boundingbox))
        return nanval
    end

    for boundary in domain
        op, var, fun, range = destructure_boundary(boundary, boundingbox)
        if var == Polynomials.variable(:x₁)
            if !check_condition(op, xval, yval, fun, range)
                return nanval
            end
        elseif var == Polynomials.variable(:x₂)
            if !check_condition(op, yval, xval, fun, range)
                return nanval
            end
        elseif isnothing(var) # hacky way to support arbitrary mask op(x,y)
            if !op(xval, yval)
                return nanval
            end
        else
            error("Boundary must be in terms of a single variable only.")
        end
    end

    f(x, y)
end

function (u::PDESolution{FloatType})(x,y; mask=true) where FloatType
    if mask
        nanwrapeval((x,y)->raweval(u, x, y), x, y, domain(u), boundingbox(u))
    else
        raweval(u, x, y)
    end
end

include("semidiscretise.jl")
include("nullspace.jl")
include("eigenmodes.jl")
include("timedependent.jl")

end # module EmbossPDE
