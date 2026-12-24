using EmbossPDE
using DoubleFloats: Double64
using Test
import CairoMakie
import ForwardDiff

const x, y = variables()

# The square [-1,1]²
const bottom = y => -1
const top    = y => 1
const left   = x => -1
const right  = x => 1
const square = (≥(bottom), ≤(top), ≥(left), ≤(right))

relerr(a, b) = abs(a - b) / abs(b)

# Manufactured solution of Poisson's equation on the square
uexact(x, y) = exp(x) * sin(2y)
forcing(x, y) = -3 * uexact(x, y)
const samples = [(a, b) for a in -0.9:0.3:0.9 for b in -0.9:0.3:0.9]
maxerror(u) = maximum(abs(u(p...) - uexact(p...)) for p in samples)

function manufactured(T=Float64; n=24, kwargs...)
    ∂x, ∂y, B = operators(T, [-1..1, -1..1], n)
    solve(∂x^2 + ∂y^2 => forcing,
        B(bottom) => x -> uexact(x, -1), B(top) => x -> uexact(x, 1),
        B(left) => y -> uexact(-1, y), B(right) => y -> uexact(1, y);
        domain=square, show_info=false, kwargs...)
end

@testset "EmbossPDE.jl" begin

    @testset "Manufactured solution" begin
        @test maxerror(manufactured()) < 1e-12
        @test maxerror(manufactured(decomp=:svd)) < 1e-12
        @test maxerror(manufactured(Double64)) < 1e-12
    end

    @testset "Masking" begin
        u = manufactured(n=12)
        @test isnan(u(2, 0))
        @test isfinite(u(1, 1))
    end

    @testset "Evaluation" begin
        # Compare with the definition of the Chebyshev polynomials
        direct(c, n, x, y) = sum(c .* [cos(i*acos(x)) * cos(j*acos(y)) for i=0:n for j=0:n if i+j ≤ n])
        for n in (0, 1, 2, 7, 30)
            c = [(-1)^k / k for k = 1:(n+1)*(n+2)÷2]
            for (a, b) in ((0.3, -0.7), (-1.0, 1.0), (1.0, 0.0), (0.999, -0.999))
                @test EmbossPDE.evalcheb2(c, n, a, b) ≈ direct(c, n, a, b) atol=1e-11
            end
        end

        # Derivatives, including on the edges and corners of the bounding box
        u = manufactured()
        for (a, b) in ((0.3, 0.4), (1.0, 0.0), (0.2, -1.0), (-1.0, 1.0))
            @test ForwardDiff.gradient(z -> u(z...), [a, b]) ≈ [uexact(a, b), 2exp(a)*cos(2b)] atol=1e-9
        end
        @test all(isnan, ForwardDiff.gradient(z -> u(z...), [2.0, 0.0]))  # outside the domain
        H = ForwardDiff.hessian(z -> u(z...), [1.0, 0.0])
        @test H ≈ [0 2exp(1); 2exp(1) 0] atol=1e-7
        @test manufactured(Double64; n=8)(0.1, 0.2) isa Double64
    end

    @testset "Multiplication operators" begin
        n = 12
        # low enough degree that the products are still represented exactly
        c = [i+j ≤ 6 ? 1/(1+i+2j) : 0.0 for i=0:n for j=0:n if i+j ≤ n]
        for box in ([-1..1, -1..1], [0..2, -1..1], [-1..1, 0..2], [-1.0..2.5, -0.5..3.0])
            _, _, B, X, Y, F = operators(box, n)
            u(c) = EmbossPDE.reconstitute(c, B.boundingbox, (); cache=(;))
            (ax, bx), (ay, by) = EmbossPDE.endpoints.(B.boundingbox)
            points = [(ax + s*(bx-ax), ay + t*(by-ay)) for s in 0.1:0.2:0.9 for t in 0.1:0.2:0.9]
            for (M, f) in ((X, (x,y) -> x), (Y, (x,y) -> y), (F((x,y) -> x^2), (x,y) -> x^2), (F((x,y) -> y^3 - y), (x,y) -> y^3 - y))
                @test all(isapprox(u(M*c)(p...), f(p...)*u(c)(p...); atol=1e-11) for p in points)
            end
        end
    end

    @testset "Applying operators to solutions" begin
        ∂x, ∂y, B, X, Y = operators([0..2, -1..1], 24)
        l, r = x => 0, x => 2
        g(x, y) = exp(x)*cos(y)
        domain = (≥(bottom), ≤(top), ≥(l), ≤(r), (x,y) -> x + y < 2.5)
        bcs = (B(bottom) => x -> g(x,-1), B(top) => x -> g(x,1), B(l) => y -> g(0,y), B(r) => y -> g(2,y))
        u = solve(∂x^2 + ∂y^2 => 0, bcs; domain, show_info=false)
        points = [(a, b) for a in 0.0:0.5:2.0 for b in -1.0:0.5:0.0]
        agrees(v, f) = all(isapprox(v(p...), f(p...); atol=1e-9) for p in points)

        @test agrees(∂x*u, g)
        @test agrees(∂y*u, (x,y) -> -exp(x)*sin(y))
        @test agrees(∂y*(∂x*u), (x,y) -> -exp(x)*sin(y))
        @test agrees((∂x^2 + ∂y^2)*u, (x,y) -> 0)
        @test agrees((X*∂x + Y*∂y)*u, (x,y) -> x*g(x,y) - y*exp(x)*sin(y))
        @test agrees(im*∂x*u, (x,y) -> im*g(x,y))
        @test isnan((∂x*u)(1.9, 0.9)) && !isnan((∂x*u)(1.4, 0.9))

        v = ∂y*u
        @test agrees(u + v, (x,y) -> exp(x)*(cos(y) - sin(y)))
        @test agrees(2u - v/2, (x,y) -> exp(x)*(2cos(y) + sin(y)/2))
        @test agrees(-u*3, (x,y) -> -3g(x,y))
        w = solve(∂x^2 + ∂y^2 => 0, bcs; domain=((x,y) -> x > 1,), show_info=false)
        @test isnan((u - w)(0.5, 0)) && isnan((u - w)(1.9, 0.9)) && abs((u - w)(1.5, 0)) < 1e-9

        @test_throws "different polynomial degrees" first(operators([0..2, -1..1], 10))*u
        @test_throws "same polynomial degree and bounding box" u - manufactured(n=24)
        heat = solve(∂t - (∂x^2 + ∂y^2) => 0, bcs; domain, initial=g, show_info=false)
        @test agrees(∂x*heat(0.1), g)
    end

    @testset "Multiplying by functions" begin
        ∂x, ∂y, B, X, Y, F = operators([0..2, -1..2], 14)
        low = [i + j <= 8 for i = 0:14 for j = 0:14-i]  # columns whose products aren't cut off
        @test F((x,y) -> 1) ≈ one(X)
        @test F((x,y) -> x^2*y^3 - x*y)[:,low] ≈ (X^2*Y^3 - X*Y)[:,low]
        @test eltype(F((x,y) -> im*x)) == ComplexF64
        @test_throws "finite over the whole bounding box" F((x,y) -> x > 1 ? NaN : 1.0)

        # A solution is used over the whole box, not just its domain
        bot, top = y => x -> -sqrt(max(0, 1-x^2)), y => x -> sqrt(max(0, 1-x^2))
        disc = (≥(bot), ≤(top))
        ∂x, ∂y, B, X, Y, F = operators(20)
        bcs = (B(bot), B(top)) .=> 0
        quiet = (domain=disc, show_info=false)
        u = solve(∂x^2 + ∂y^2 => -4, bcs; quiet...)  # 1 - x^2 - y^2
        @test F(u) ≈ one(X) - F((x,y) -> x^2 + y^2) atol=1e-8
        @test F(exp ∘ u) ≈ F((x,y) -> exp(1 - x^2 - y^2)) atol=1e-7
        for rhs in (u, abs2 ∘ u)
            v = solve(∂x^2 + ∂y^2 => rhs, bcs; quiet...)
            w = solve(∂x^2 + ∂y^2 => (x,y) -> rhs(x, y; mask=false), bcs; quiet...)
            @test v(0.3, 0.4) ≈ w(0.3, 0.4) && isfinite(v(0.3, 0.4))
        end

        # Newton's method for ∇²u + exp(u) = 0, which has an exact solution
        b = 3 - 2sqrt(2)
        u = solve(∂x^2 + ∂y^2 => -1, bcs; quiet...)
        for _ = 1:4
            u = solve(∂x^2 + ∂y^2 + F(exp ∘ u) => (u -> exp(u)*(u-1)) ∘ u, bcs; quiet...)
        end
        @test all(isapprox(u(r*cos(t), r*sin(t)), 2log((1+b)/(1+b*r^2)); atol=1e-10) for r in 0:0.3:0.9, t in 0:6)
    end

    @testset "Composing with solutions" begin
        u = manufactured(n=12)
        for f in (exp ∘ u, exp ∘ (cos ∘ u), exp ∘ (cos ∘ (sin ∘ abs ∘ u)), (exp ∘ cos) ∘ (sin ∘ u))
            @test f.inner === u
        end
        @test (exp ∘ (cos ∘ abs ∘ u))(0.3, 0.2) == exp(cos(abs(u(0.3, 0.2))))
        @test !any(pair -> any(m -> m.name === :∘, pair), detect_ambiguities(EmbossPDE))
    end

    @testset "Differentiating through solve" begin
        ∂x, ∂y, B = operators(16)
        # ∇²u + k*u = f, with u = g on the bottom and zero on the other sides
        function sample(p)
            k, f, g = p  # may be dual numbers
            u = solve(∂x^2 + ∂y^2 + k*one(∂x) => f, B(bottom) => g, B(top) => 0, B(left) => 0, B(right) => 0;
                domain=square, show_info=false)
            u(0.1, 0.2)
        end
        p = [1.0, 2.0, 3.0]
        h = 1e-4
        differences = [(sample(p + h*e) - sample(p - h*e)) / 2h for e in ([1,0,0], [0,1,0], [0,0,1])]
        @test ForwardDiff.gradient(sample, p) ≈ differences rtol=1e-7
    end

    # Benchmark values are from the corresponding files in examples/
    @testset "Benchmark: Laplace triangle" begin
        ∂x, ∂y, B = operators(40)
        hypot = y => x
        u = solve(∂x^2 + ∂y^2 => 0, B(bottom) => x^2, B(right) => -y, B(hypot)*(∂x-∂y) => 0;
            domain=(≥(bottom), ≤(right), ≤(hypot)), show_info=false)
        @test relerr(u(0.5, -0.25), 0.14436602901) < 1e-6
        @test isnan(u(-0.5, 0.5))
    end

    @testset "Benchmark: Laplace trapezium" begin
        ∂x, ∂y, B = operators(40)
        lid = y => 1, -1/2..1/2
        l = x => (y-3)/4
        r = x => (3-y)/4
        u = solve(∂x^2 + ∂y^2 => 0, B(bottom)*∂y => 0, B(lid) => 4x^2, B(l) => y, B(r) => 1;
            domain=(≥(bottom), ≤(lid), ≥(l), ≤(r)), show_info=false)
        @test relerr(u(0.5, -0.25), 0.77954470798) < 1e-5
    end

    @testset "Benchmark: Laplace bullet" begin
        ∂x, ∂y, B = operators(40)
        b = y => -1, -1..0
        t = y => 1, -1..0
        nose = x => y -> sqrt(1-y^2)
        u = solve(∂x^2 + ∂y^2 => 0, B(b) => x, B(t) => x, B(left)*∂x => 0, B(nose) => y -> sqrt(1-y^2);
            domain=(≥(b), ≤(t), ≥(left), ≤(nose)), show_info=false)
        @test relerr(u(0.5, -0.25), 0.54953078508) < 1e-3
    end

    @testset "Benchmark: lid-driven cavity" begin
        ∂x, ∂y, B, X, Y = operators(40)
        b = y => -1, 0..1
        l = x => -1, 0..1
        curve = y => x -> -1 + sqrt(1-(x+1)^2), -1..0
        # (X∂x + ∂x) + (Y∂y + ∂y) is the normal derivative on the circular arc
        normal = X*∂x + ∂x + Y*∂y + ∂y
        u = solve((∂x^2 + ∂y^2)^2 => 0,
            B(b) => 0, B(top) => 0, B(l) => 0, B(right) => 0, B(curve) => 0,
            B(b)*∂y => 0, B(top)*∂y => 1, B(l)*∂x => 0, B(right)*∂x => 0, B(curve)*normal => 0;
            domain=(≥(b), ≤(top), ≥(l), ≤(right), ≥(curve)), show_info=false)
        @test relerr(u(0, 0), -0.0599323802) < 1e-2
    end

    @testset "Robin conditions" begin
        ∂x, ∂y, B = operators(24)
        others = (B(bottom) => x -> uexact(x, -1), B(top) => x -> uexact(x, 1), B(left) => y -> uexact(-1, y))
        ranged = (x => 1, -1..1)
        # ∂u/∂x + 2u = 3u for this solution
        for lhs in (2*B(right) + B(right)*∂x, B(right)*(∂x + 2*one(∂x)), 2*B(ranged) + B(ranged)*∂x)
            u = solve(∂x^2 + ∂y^2 => forcing, lhs => y -> 3uexact(1, y), others...; domain=square, show_info=false)
            @test maxerror(u) < 1e-12
        end
    end

    @testset "Error messages" begin
        ∂x, ∂y, B = operators(8)
        pde = ∂x^2 + ∂y^2 => 1
        bcs = (B(bottom), B(top), B(left), B(right)) .=> 0
        trysolve(eqns...) = solve(eqns...; domain=square, show_info=false)

        @test_throws "leaves the bounding box in y (it reaches" B(y => 2x)
        @test_throws "leaves the bounding box in x (it reaches 3.0, outside -1.0..1.0)" B(x => 3)
        @test_throws "range of x for a boundary y = f(x) extends outside" B((y => 0, -2..0))
        @test_throws "range of y for a boundary x = f(y) extends outside" B((x => 0, 0..2))
        @test B(y => x -> 1 + 1e-15) isa EmbossPDE.MatrixAndFunction  # only rounding error

        @test_throws "Not enough equations" trysolve(pde, bcs[1])
        @test_throws "can't be collected in a vector" trysolve([pde, bcs...]...)
        @test_throws "collected in a tuple" trysolve([pde, bcs...])
        @test_throws "collected in a tuple" trysolve(pde, [bcs...])
        @test_throws "lhs => rhs" trysolve(pde, B(bottom))
        @test_throws "Must specify a PDE and boundary conditions" trysolve(pde)
    end

    @testset "Default cutoff" begin
        for T in (Float32, Float64, Double64)
            @test eps(T) < EmbossPDE.default_cutoff(T) < sqrt(eps(T))
        end

        # Nearly singular: without a sensible cutoff the coefficients blow up (to about 10^6)
        ∂x, ∂y, B = operators(60)
        hypot = y => x
        laplace(; kwargs...) = solve(∂x^2 + ∂y^2 => 0, B(bottom) => x^2, B(right) => -y, B(hypot)*(∂x-∂y) => 0;
            domain=(≥(bottom), ≤(right), ≤(hypot)), show_info=false, kwargs...)
        u = laplace()
        @test maximum(abs, u.c) < 1e4
        @test relerr(u(0.5, -0.25), 0.14436602901) < 2e-7
        # An explicit cutoff is still respected
        @test maximum(abs, laplace(cutoff=eps()/2).c) > 1e5
    end

    @testset "Independence of units" begin
        # The same problem on boxes of very different sizes. Mixed boundary conditions, second and fourth order.
        function scaled(w, order)
            ∂x, ∂y, B = operators([-w..w, -w..w], 20)
            b, r, h = y => -w, x => w, y => x
            g(x, y) = exp(x/w)*cos(y/w)
            gx(x, y) = g(x, y)/w
            gy(x, y) = -exp(x/w)*sin(y/w)/w
            L = ∂x^2 + ∂y^2
            slopes = (B(r)*∂x => y -> gx(w,y), B(h)*(∂x-∂y) => x -> gx(x,x) - gy(x,x))
            if order == 2
                eqns = (L => 0, B(b) => x -> g(x,-w), slopes...)
            else
                eqns = (L^2 => 0, B(b) => x -> g(x,-w), B(r) => y -> g(w,y), B(h) => x -> g(x,x), B(b)*∂y => x -> gy(x,-w), slopes...)
            end
            u = solve(eqns...; domain=(≥(b), ≤(r), ≤(h)), show_info=false)
            maximum(abs(u(w*p, w*q) - g(w*p, w*q)) for (p,q) in samples if q ≤ p)
        end
        for w in (1e-3, 1, 1e4), order in (2, 4)
            @test scaled(w, order) < 1e-12
        end

        # A problem with corners, where the balance between the equations affects the answer
        function corners(w)
            ∂x, ∂y, B = operators([-w..w, -w..w], 24)
            b, r, h = y => -w, x => w, y => x
            u = solve(∂x^2 + ∂y^2 => 0, B(b) => x -> (x/w)^2, B(r) => y -> -y/w, B(h)*(∂x-∂y) => 0; domain=(≥(b), ≤(r), ≤(h)), show_info=false)
            [u(w*p, w*q) for (p,q) in samples if q ≤ p]
        end
        @test corners(1e-3) ≈ corners(1) rtol=1e-10
        @test corners(1e4) ≈ corners(1) rtol=1e-10
    end

    @testset "Equations collected in tuples" begin
        ∂x, ∂y, B = operators(12)
        L = ∂x^2 + ∂y^2
        walls = (B(left) => 0, B(right) => 0)
        lids = (B(bottom) => 0, B(top) => x -> 1-x^2)
        zero_bcs = (B(bottom), B(top), B(left), B(right)) .=> 0
        quiet = (; domain=square, show_info=false)
        same(f, args...) = all(f(a...) == f(first(args)...) for a in args)

        steady(eqns...) = solve(eqns...; quiet...)(0.1, 0.2)
        @test same(steady, (L => 0, walls..., lids...), (L => 0, walls, lids), (L => 0, (walls, lids)), ((L => 0, walls...), lids...), ((L => 0, walls, lids),))
        evolving(eqns...) = solve(eqns...; initial=0, quiet...)(0.1)(0.1, 0.2)
        @test same(evolving, (∂t - L => 0, walls..., lids...), (∂t - L => 0, walls, lids), ((∂t - L => 0, walls, lids),))
        nullspace(eqns...) = solve(eqns...; method=:nullspace, quiet...)(0.1, 0.2)
        @test same(nullspace, (L => 1, zero_bcs...), (L => 1, zero_bcs))
        lowest(L, bcs...) = first(first(eigenmodes(L, bcs...; quiet...)))
        @test same(lowest, (L, zero_bcs...), (L, zero_bcs))
        @test semidiscretise(L, zero_bcs; domain=square)[1] == semidiscretise(L, zero_bcs...; domain=square)[1]
        # brackets around a single condition don't make a tuple
        single = (B(bottom) => 0)
        @test size(semidiscretise(L, single; domain=square)[1], 1) > 0
    end

    @testset "Residuals" begin
        u = manufactured()
        @test u.cache.maxresidual < 1e-12
        @test maximum(abs, u.cache.residual) < 1e-11
    end

    @testset "Pure Neumann" begin
        # u = x² - y², determined only up to a constant
        ∂x, ∂y, B = operators(20)
        for decomp in (:qr, :svd)
            u = solve(∂x^2 + ∂y^2 => 0, B(bottom)*∂y => 2, B(top)*∂y => -2, B(left)*∂x => -2, B(right)*∂x => 2;
                domain=square, show_info=false, decomp)
            @test u(0.5, 0.2) - u(0, 0) ≈ 0.21
        end
    end

    @testset "Empty row removal respects each equation's scale" begin
        ∂x, ∂y, B = operators(24)
        poisson(s) = solve(∂x^2 + ∂y^2 => s, ((B(bottom), B(top), B(left), B(right)) .=> 0)...;
            domain=square, show_info=false)
        reference = poisson(1.0)(0.1, 0.2)
        for s in (1e-20, 1e16, 1e20)
            @test poisson(s)(0.1, 0.2) / s ≈ reference
        end

        # Clamped plate: in Float32 the biharmonic operator dwarfs the boundary conditions
        function plate(T, n)
            ∂x, ∂y, B = operators(T, [-1..1, -1..1], n)
            solve((∂x^2 + ∂y^2)^2 => one(T),
                ((B(bottom), B(top), B(left), B(right)) .=> zero(T))...,
                ((B(bottom)*∂y, B(top)*∂y, B(left)*∂x, B(right)*∂x) .=> zero(T))...;
                domain=square, show_info=false)(zero(T), zero(T))
        end
        @test plate(Float32, 24) ≈ plate(Float64, 24) rtol=1e-3
    end

    @testset "Nullspace method" begin
        ∂x, ∂y, B, X, Y = operators(30)
        L = ∂x^2 + ∂y^2
        quiet = (; show_info=false)
        circle(ρ) = x -> sqrt(max(0.0, ρ^2-x^2))
        boundary = (y => circle(1), y => x -> -circle(1)(x), (y => circle(0.5), -0.5..0.5), (y => x -> -circle(0.5)(x), -0.5..0.5))
        domain = ((x,y) -> 0.5^2 ≤ x^2 + y^2 ≤ 1,)
        ring = [(ρ*cos(θ), ρ*sin(θ)) for ρ in 0.55:0.1:0.95 for θ in 0:0.5:6]

        exact(ρ) = (1-ρ^2)/4 + 0.75/4/log(2)*log(ρ)
        for decomp in (:svd, :qr)
            u = solve(L => -1, (B.(boundary) .=> 0)...; domain, method=:nullspace, decomp, quiet...)
            @test all(abs(u(p...) - exact(hypot(p...))) < 1e-5 for p in ring)
        end

        # Insulated, so H is singular and the solution is only determined up to a constant
        insulated = (b -> B(b)*(X*∂x + Y*∂y) => 0).(boundary)
        f(x, y) = (ρ = hypot(x, y); -4π^2*cos(2π*ρ) - 2π*sin(2π*ρ)/ρ)
        for decomp in (:svd, :qr)
            u = solve(L => f, insulated...; domain, method=:nullspace, decomp, quiet...)
            errors = [u(p...) - cos(2π*hypot(p...)) for p in ring]
            @test maximum(errors) - minimum(errors) < 1e-5
            @test maximum(abs(u(p...)) for p in ring) < 10
            @test u.cache.maxresidual < 1e-5
            @test isnan(u(0, 0))
        end
        u = solve(L => 1, insulated...; domain, method=:nullspace, quiet...)  # no solution
        @test u.cache.maxresidual > 0.5
        @test maximum(abs(u(p...)) for p in ring) < 10

        @test_throws "zero on the right hand side" solve(L => 0, B(boundary[1]) => 1; domain, method=:nullspace)
        @test_throws "one PDE" solve(B(boundary[1]) => 0; domain, method=:nullspace)
        @test_throws "Invalid method" solve(L => 0, B(boundary[1]) => 0; domain, method=:lu)
        @test_throws "Invalid decomp" solve(L => 0, B(boundary[1]) => 0; domain, decomp=:lu)
    end

    @testset "Eigenmodes" begin
        quiet = (; show_info=false)
        within(λ, exact, rtol) = all(isapprox.(λ, exact; rtol))

        @testset "Dirichlet triangle" begin
            ∂x, ∂y, B = operators(24)
            hypot = y => x
            domain = (≥(bottom), ≤(right), ≤(hypot))
            λ, modes = eigenmodes(∂x^2 + ∂y^2, B(bottom) => 0, B(right) => 0, B(hypot) => 0; domain, quiet...)
            @test within(λ, -(π/2)^2 * [5, 10, 13, 17, 20, 25, 26, 29, 34, 37], 1e-7)
            for (μ, u) in zip(λ, modes)
                @test u.cache.eigenvalue == μ
                @test u.cache.maxresidual < 1e-4
                @test abs(u(0.3, 0.3)) < 1e-6 && abs(u(0.3, -1.0)) < 1e-6 && abs(u(1.0, 0.2)) < 1e-6
                H = ForwardDiff.hessian(z -> u(z...), [0.4, -0.3])
                @test H[1,1] + H[2,2] ≈ μ*u(0.4, -0.3) atol=1e-4*abs(μ)
            end
            @test maximum(modes[1](a, b) for (a, b) in samples if b ≤ a) ≈ 1 atol=0.1
            @test isnan(modes[1](-0.5, 0.5))
        end

        @testset "Neumann disc" begin
            ∂x, ∂y, B, X, Y = operators(24)
            upper = y => x ->  sqrt(1-x^2)
            lower = y => x -> -sqrt(1-x^2)
            ∂n = X*∂x + Y*∂y
            λ, modes = eigenmodes(∂x^2 + ∂y^2, ((B(upper)*∂n, B(lower)*∂n) .=> 0)...; domain=(≥(lower), ≤(upper)), nev=6, quiet...)
            @test abs(λ[1]) < 1e-5
            @test modes[1](0.2, 0.3) ≈ modes[1](-0.5, 0.1) atol=1e-5
            @test within(λ[2:end], -[1.8411837813, 1.8411837813, 3.0542369282, 3.0542369282, 3.8317059702].^2, 1e-6)
            # The modes of a repeated eigenvalue are independent
            u, v = modes[2:3]
            @test abs(u(0.5, 0)*v(0, 0.5) - u(0, 0.5)*v(0.5, 0)) > 0.1
        end

        @testset "Clamped plate" begin
            ∂x, ∂y, B = operators(24)
            bcs = (B(bottom), B(top), B(left), B(right), B(bottom)*∂y, B(top)*∂y, B(left)*∂x, B(right)*∂x) .=> 0
            λ, _ = eigenmodes((∂x^2 + ∂y^2)^2, bcs...; domain=square, nev=1, quiet...)
            @test within(λ, [1294.93397959/16], 1e-6)
        end

        @testset "Float32, and a box other than [-1,1]²" begin
            ∂x, ∂y, B = operators(Float32, [0..2, 0..1], 14)
            sides = (y => 0, y => 1, x => 0, x => 2)
            domain = (≥(sides[1]), ≤(sides[2]), ≥(sides[3]), ≤(sides[4]))
            λ, modes = eigenmodes(∂x^2 + ∂y^2, (B.(sides) .=> 0)...; domain, nev=3, quiet...)
            @test within(λ, -π^2 * [1.25, 2, 3.25], 1e-3)
            @test eltype(λ) == Float32 && modes[1](1f0, 0.5f0) isa Float32
        end

        @testset "Misuse" begin
            ∂x, ∂y, B = operators(8)
            L = ∂x^2 + ∂y^2
            @test_throws "must have zero on the right hand side" eigenmodes(L, B(bottom) => 1; domain=square)
            @test_throws "must have zero on the right hand side" eigenmodes(L, B(bottom) => x^2; domain=square)
            @test_throws "operator on its own" eigenmodes(L => 0, B(bottom) => 0; domain=square)
            @test_throws "at least one boundary condition" eigenmodes(L; domain=square)
            @test_throws "of the form B(boundary)" eigenmodes(L, B(bottom); domain=square)
            @test_throws "No points" eigenmodes(L, B(bottom) => 0; domain=(≥(y => 1), ≤(y => -1)))
        end
    end

    @testset "Semidiscretise" begin
        @testset "Heat equation on a triangle" begin
            ∂x, ∂y, B = operators(24)
            hypot = y => x
            domain = (≥(bottom), ≤(right), ≤(hypot))
            H, U = semidiscretise(∂x^2 + ∂y^2, B(bottom) => 0, B(right) => 0, B(hypot) => 0; domain)
            @test H isa Matrix{Float64}
            # Two exact modes
            s(x) = π*(1-x)/2
            r(y) = π*(y+1)/2
            exact(t) = (x,y) -> exp(-5*(π/2)^2*t) * (sin(2s(x))*sin(r(y)) + sin(s(x))*sin(2r(y))) +
                          0.5 * exp(-13*(π/2)^2*t) * (sin(3s(x))*sin(2r(y)) + sin(2s(x))*sin(3r(y)))
            y₀ = U \ exact(0)
            inside = [(a, b) for (a, b) in samples if b ≤ a]
            for t in (0, 0.01, 0.1)
                u = U * exp(t*H) * y₀
                @test maximum(abs(u(p...) - exact(t)(p...)) for p in inside) < 1e-7
                @test isnan(u(-0.5, 0.5))
            end
            @test U \ (U*y₀) ≈ y₀
            M = [i == j ? 2.0 : 1/(i+j)^2 for i in axes(H,1), j in axes(H,2)]
            @test (U*M) \ (U*M*y₀) ≈ y₀
        end

        @testset "Steady state agrees with solve" begin
            ∂x, ∂y, B = operators(30)
            bcs = (B(bottom) => 0, B(top)*∂y => 0, B(left) => 0, B(right)*∂x => 0)
            H, U = semidiscretise(∂x^2 + ∂y^2, bcs...; domain=square)
            for f in (1, 1-y^2, x, (x,y) -> exp(x*y))
                u = U * -(H \ (U \ f))
                v = solve(∂x^2 + ∂y^2 => (f isa Number ? -f : f isa Function ? (x,y) -> -f(x,y) : -1*f), bcs...; domain=square, show_info=false)
                @test maximum(abs(u(p...) - v(p...)) for p in samples) < 1e-4
            end
            @test maximum(real, EmbossPDE.eigen(H).values) < 0
        end

        @testset "Annulus" begin
            ∂x, ∂y, B = operators(30)
            circle(ρ) = x -> sqrt(max(0.0, ρ^2-x^2))
            outer = (y => circle(1), y => x -> -circle(1)(x))
            inner = ((y => circle(0.5), -0.5..0.5), (y => x -> -circle(0.5)(x), -0.5..0.5))
            domain = ((x,y) -> 0.5^2 ≤ x^2 + y^2 ≤ 1,)
            H, U = semidiscretise(∂x^2 + ∂y^2, (B.((outer..., inner...)) .=> 0)...; domain)
            u = U * -(H \ (U \ 1))
            exact(ρ) = (1-ρ^2)/4 + 0.75/4/log(2)*log(ρ)
            @test all(abs(u(ρ*cos(θ), ρ*sin(θ)) - exact(ρ)) < 1e-5 for ρ in 0.55:0.1:0.95, θ in 0:0.5:6)
            @test isnan(u(0, 0))
        end

        @testset "Misuse" begin
            ∂x, ∂y, B = operators(8)
            L = ∂x^2 + ∂y^2
            @test_throws "must have zero on the right hand side" semidiscretise(L, B(bottom) => 1; domain=square)
            H, U = semidiscretise(L, B(bottom) => 0; domain=square)
            @test_throws "must be finite" U \ ((x,y) -> NaN)
        end
    end

    @testset "Time-dependent solve" begin
        ∂x, ∂y, B = operators(24)
        hypot = y => x
        domain = (≥(bottom), ≤(right), ≤(hypot))
        quiet = (; show_info=false)
        inside = [(a, b) for (a, b) in samples if b ≤ a]
        difference(u, v) = maximum(abs(u(p...) - v(p...)) for p in inside)
        # An exact mode of the triangle, zero on its boundary, and a harmonic function
        mode(x, y) = sin(π*(1-x))*sin(π*(y+1)/2) + sin(π*(1-x)/2)*sin(π*(y+1))
        λ = -5*(π/2)^2
        g(x, y) = exp(x)*cos(y)

        @testset "Nonzero boundary values" begin
            bcs = (B(bottom) => x -> g(x,-1), B(right) => y -> g(1,y), B(hypot) => x -> g(x,x))
            initial(x, y) = g(x,y) + mode(x,y)
            exact(t) = (x,y) -> g(x,y) + exp(λ*t)*mode(x,y)
            u = solve(∂t - (∂x^2 + ∂y^2) => 0, bcs...; domain, initial, quiet...)
            for t in (0, 0.01, 0.1, 1)
                @test difference(u(t), exact(t)) < 1e-7
            end
            @test isnan(u(0.1)(-0.5, 0.5))
            @test difference(u(0.1), u(0.1)) == 0  # no hidden state
            for times in (0:0.05:0.2, 0.1:0.05:0.2, [0.3, 0.1], 0.2:-0.1:0, 0.1:0.1:0.1)
                frames = u(times)
                @test length(frames) == length(times)
                @test all(difference(v, exact(t)) < 1e-7 for (v, t) in zip(frames, times))
            end
        end

        @testset "Steady state with forcing" begin
            bcs = (B(bottom), B(right), B(hypot)) .=> 0
            steady = solve(∂x^2 + ∂y^2 => -1, bcs...; domain, quiet...)
            u = solve(∂t - (∂x^2 + ∂y^2) => 1, bcs...; domain, initial=0, quiet...)
            @test difference(u(10), steady) < 1e-10
            @test difference(u(0), (x,y) -> 0) < 1e-3
            # A small net heating must not be mistaken for a steady state
            insulated = (B(bottom)*∂y => 0, B(right)*∂x => 0, B(hypot)*(∂x-∂y) => 0)
            wave(x, y) = cos(π*x) + cos(π*y)
            u = solve(∂t - (∂x^2 + ∂y^2) => (x,y) -> π^2*wave(x,y) + 1e-3, insulated...; domain, initial=wave, quiet...)
            @test difference(u(100), (x,y) -> wave(x,y) + 0.1) < 1e-4
        end

        @testset "Forcing" begin
            bcs = (B(bottom), B(right), B(hypot)) .=> 0
            # ∂u/∂t = ∇²u + mode, starting from zero
            u = solve(∂t - ∂x^2 - ∂y^2 => mode, bcs...; domain, initial=0, quiet...)
            @test difference(u(0.1), (x,y) -> (exp(0.1λ) - 1)/λ * mode(x,y)) < 1e-7
            # No steady state: insulated and heated uniformly
            insulated = (B(bottom)*∂y => 0, B(right)*∂x => 0, B(hypot)*(∂x-∂y) => 0)
            u = solve(∂t - (∂x^2 + ∂y^2) => 1, insulated...; domain, initial=2, quiet...)
            @test difference(u(3), (x,y) -> 5) < 1e-5
        end

        @testset "Ways to write the operator" begin
            bcs = (B(bottom), B(right), B(hypot)) .=> 0
            I = EmbossPDE.LinearAlgebra.I
            decayed(x, y) = exp(0.1*(λ-2))*mode(x,y)
            for P in (∂t - (∂x^2 + ∂y^2) + 2I, ∂t + 2I - ∂x^2 - ∂y^2, -∂x^2 - ∂y^2 + 2I + ∂t, 2I + (∂t - ∂x^2) - ∂y^2)
                @test difference(solve(P => 0, bcs...; domain, initial=mode, quiet...)(0.1), decayed) < 1e-7
            end
        end

        @testset "Misuse" begin
            ∂x, ∂y, B = operators(10)
            L = ∂x^2 + ∂y^2
            zerobcs = (B(bottom), B(top), B(left), B(right)) .=> 0
            keywords = (; domain=square, initial=0, quiet...)
            @test_throws "first derivatives in time" ∂t^2
            @test_throws "first derivatives in time" ∂t*∂t
            @test_throws "positive sign" L - ∂t
            @test_throws "no coefficient" 2*∂t
            @test_throws "can't involve ∂t" B(bottom)*∂t
            @test_throws "function of (x,y)" solve(∂t - L => (x,y,t) -> t, zerobcs...; keywords...)
            @test_throws "must come first" solve(zerobcs..., ∂t - L => 0; domain=square)
            @test_throws "must not be negative" solve(∂t - L => 0, zerobcs...; keywords...)(-1)
            flux = (B(bottom)*∂y => 0, B(top)*∂y => 1, B(left)*∂x => 0, B(right)*∂x => 0)
            @test_logs (:warn, r"steady solution .* is inaccurate") solve(∂t - L => 0, flux...; keywords...)
            hot = (B(top) => 1, B(bottom) => 0, B(left)*∂x => 0, B(right)*∂x => 0)
            @test_logs solve(∂t - L => 0, hot...; keywords...)  # no warning
        end
    end

    @testset "Complex problems" begin
        ∂x, ∂y, B = operators(30)
        L = ∂x^2 + ∂y^2
        id = one(L)
        quiet = (; show_info=false)
        inside = [(a, b) for a in -0.6:0.3:0.6 for b in -0.6:0.3:0.6]
        difference(u, v) = maximum(abs(u(p...) - v(p...)) for p in inside)
        zerobcs = (B(bottom), B(top), B(left), B(right)) .=> 0
        standing(x, y) = cospi(x/2)*cospi(y/2)
        λ = -π^2/2

        @testset "Steady" begin
            k, p, q = 6, 0.6, 0.8
            wave(x, y) = cis(k*(p*x + q*y))
            values = (B(bottom) => x -> wave(x,-1), B(top) => x -> wave(x,1), B(left) => y -> wave(-1,y), B(right) => y -> wave(1,y))
            absorbing = B(right)*∂x - im*k*B(right) => y -> im*k*(p-1)*wave(1,y)
            for decomp in (:qr, :svd)
                @test difference(solve(L + k^2*id => 0, values; domain=square, decomp, quiet...), wave) < 1e-10
                @test difference(solve(L + k^2*id => 0, values[1:3], absorbing; domain=square, decomp, quiet...), wave) < 1e-10
                @test difference(solve(L + (k^2+3im)*id => (x,y) -> 3im*wave(x,y), values; domain=square, decomp, quiet...), wave) < 1e-10
            end
            u = solve(L + k^2*id => 0, values; domain=square, quiet...)
            @test real(u)(0.1, 0.2) ≈ real(wave(0.1, 0.2))
            @test imag(u)(0.1, 0.2) ≈ imag(wave(0.1, 0.2))
            @test (abs ∘ u)(0.1, 0.2) ≈ 1
            @test conj(u)(0.1, 0.2) ≈ conj(wave(0.1, 0.2))
            @test isnan(u(2, 0))
            u = solve(L + (3+2im)*id => (x,y) -> (3+2im+λ)*standing(x,y), zerobcs; domain=square, method=:nullspace, quiet...)
            @test difference(u, standing) < 1e-10
        end

        @testset "Eigenmodes" begin
            # v'' = -κ²v with v(-1) = 0 and v'(1) = i*v(1)
            κ = 1.0 + 0.1im
            for _ = 1:100
                κ -= (κ*cos(2κ) - im*sin(2κ)) / (cos(2κ) - 2κ*sin(2κ) - 2im*cos(2κ))
            end
            values, modes = eigenmodes(L, zerobcs[1:3], B(right)*∂x - im*B(right) => 0; domain=square, nev=6, quiet...)
            @test minimum(abs.(values .- (-κ^2 - (π/2)^2))) < 1e-8
        end

        @testset "Rotating flow on a disc" begin
            # Real operators with complex eigenvalues
            local ∂x, ∂y, B, X, Y = operators(20)
            upper = y => x -> sqrt(max(0.0, 1-x^2))
            lower = y => x -> -sqrt(max(0.0, 1-x^2))
            rotating(nev) = eigenmodes(∂x^2 + ∂y^2 + 5*(X*∂y - Y*∂x), B(upper) => 0, B(lower) => 0; domain=(≥(lower), ≤(upper)), nev, quiet...)
            values, modes = rotating(6)
            j = [2.404825557695773, 3.831705970207512, 3.831705970207512, 5.135622301840683, 5.135622301840683, 5.520078110286311]
            @test all(z -> minimum(abs.(values .- z)) < 1e-6, -j.^2 + 5im*[0, 1, -1, 2, -2, 0])
            @test all(u -> u.cache.maxresidual < 1e-6, modes)
            @test eltype(modes[1].c) == Float64 && eltype(modes[2].c) == ComplexF64
            @test length(first(rotating(2))) == 3  # completes the pair
            @test length(first(rotating(3))) == 3
        end

        @testset "Poorly resolved modes" begin
            local ∂x, ∂y, B = operators(12)
            triangle(nev) = eigenmodes(∂x^2 + ∂y^2, B(bottom) => 0, B(right) => 0, B(y => x) => 0; domain=(≥(bottom), ≤(right), ≤(y => x)), nev, quiet...)
            @test_logs triangle(2)
            values, modes = @test_logs (:warn, r"modes are poorly resolved") triangle(40)
            @test length(values) in (40, 41)
        end

        @testset "Time-dependent" begin
            evolve(pde, initial) = solve(pde, zerobcs; domain=square, initial, quiet...)
            @test difference(evolve(∂t - L => 0, (x,y) -> im*standing(x,y))(0.1), (x,y) -> im*exp(0.1λ)*standing(x,y)) < 1e-10
            u = evolve(∂t - (1+im)*L => 0, standing)
            @test difference(u(0.1), (x,y) -> exp((1+im)*0.1λ)*standing(x,y)) < 1e-10
            @test difference(u(0:0.1:0.2)[3], u(0.2)) < 1e-10
            # Schrödinger's equation, which only works on rectangles
            @test difference(evolve(∂t - im*L => 0, standing)(1), (x,y) -> exp(im*λ)*standing(x,y)) < 1e-9
            tri = (≥(bottom), ≤(right), ≤(y => x))
            tribcs = (B(bottom), B(right), B(y => x)) .=> 0
            @test_throws "can't be solved reliably" solve(∂t - im*L => 0, tribcs; domain=tri, initial=0, quiet...)
            # Genuine growth is fine
            mode(x, y) = sin(π*(1-x))*sin(π*(y+1)/2) + sin(π*(1-x)/2)*sin(π*(y+1))
            u = solve(∂t - L - 30id => 0, tribcs; domain=tri, initial=mode, quiet...)
            growth = exp(0.2*(30 - 5*(π/2)^2))
            @test growth > 30
            @test all(isapprox(u(0.2)(p...), growth*mode(p...); atol=1e-5) for p in inside if p[2] < p[1])
        end
    end

    @testset "Plotting extension" begin
        u = manufactured(n=12)
        ∂x, ∂y, B = operators(12)
        H, U = semidiscretise(∂x^2 + ∂y^2, ((B(bottom), B(top), B(left), B(right)) .=> 0)...; domain=square)
        _, modes = eigenmodes(∂x^2 + ∂y^2, ((B(bottom), B(top), B(left), B(right)) .=> 0)...; domain=square, nev=1, show_info=false)
        complex_u = solve(∂x^2 + ∂y^2 + im*one(∂x) => 1, (B(bottom), B(top), B(left), B(right)) .=> 0; domain=square, show_info=false)
        @test_throws "The solution is complex" CairoMakie.plot(complex_u; divisions=32)
        evolving = solve(∂t - (∂x^2 + ∂y^2) => 0, B(bottom) => 0, B(top) => 1, B(left)*∂x => 0, B(right)*∂x => 0; domain=square, initial=0, show_info=false)
        for fig in (CairoMakie.plot(u; divisions=32),
                    CairoMakie.plot(U * (U \ 1); divisions=32),
                    CairoMakie.plot(modes[1]; divisions=32),
                    CairoMakie.plot(evolving(0.1); divisions=32),
                    CairoMakie.plot(∂x*u; divisions=32),
                    (CairoMakie.plot(f(complex_u); divisions=32) for f in (real, imag, conj ∘ real))...,
                    CairoMakie.plot(abs ∘ complex_u; divisions=32),
                    CairoMakie.plot(u; divisions=32, diagnostics=false, draw_boundary=true),
                    CairoMakie.plot(sqrt ∘ abs ∘ u; divisions=32, mask=false),
                    CairoMakie.plot(sqrt ∘ abs ∘ (∂x*u + im*(∂y*u)); divisions=32))
            @test fig isa CairoMakie.Figure
            @test !isempty(sprint(show, MIME("image/png"), fig))
        end

        @test_throws "The values are complex" CairoMakie.plot(exp ∘ complex_u; divisions=32)

        # What's plotted is what evaluating gives
        for f in (∂x*u, exp ∘ u, abs ∘ complex_u, sqrt ∘ abs ∘ complex_u, exp ∘ (sqrt ∘ abs ∘ complex_u), (exp ∘ sqrt) ∘ (cos ∘ abs ∘ complex_u))
            heatmap = first(p for p in CairoMakie.plot(f; divisions=8).content[1].scene.plots if p isa CairoMakie.Heatmap)
            grid = range(-1, 1, length=8)
            @test heatmap[3][] ≈ [f(a, b) for a in grid, b in grid]
        end
    end
end
