using EmbossPDE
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
        @test maxerror(manufactured(method=:svd)) < 1e-12
        @test maxerror(manufactured(refine=true)) < 1e-12
        @test maxerror(manufactured(EmbossPDE.Double64)) < 1e-12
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
        @test manufactured(EmbossPDE.Double64; n=8)(0.1, 0.2) isa EmbossPDE.Double64
    end

    @testset "Differentiating through solve" begin
        ∂x, ∂y, B = operators(16)
        # ∇²u + k*u = f, with u = g on the bottom and zero on the other sides
        function sample(p; refine)
            k, f, g = p  # may be dual numbers
            u = solve(∂x^2 + ∂y^2 + k*one(∂x) => f, B(bottom) => g, B(top) => 0, B(left) => 0, B(right) => 0;
                domain=square, show_info=false, refine)
            u(0.1, 0.2)
        end
        p = [1.0, 2.0, 3.0]
        h = 1e-4
        for refine in (false, true)
            differences = [(sample(p + h*e; refine) - sample(p - h*e; refine)) / 2h for e in ([1,0,0], [0,1,0], [0,0,1])]
            @test ForwardDiff.gradient(p -> sample(p; refine), p) ≈ differences rtol=1e-7
        end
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
        @test_throws "separate arguments" trysolve([pde, bcs...])
        @test_throws "separate arguments" trysolve(pde, bcs)
        @test_throws "lhs => rhs" trysolve(pde, B(bottom))
        @test_throws "Must specify a PDE and boundary conditions" trysolve(pde)
    end

    @testset "Default cutoff" begin
        for T in (Float32, Float64, EmbossPDE.Double64)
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

    @testset "pde_scaling" begin
        for pde_scaling in (0.1, 10), refine in (false, true)
            u = manufactured(; pde_scaling, refine)
            @test maxerror(u) < 1e-12
            @test u.cache.maxresidual < 1e-12
            @test maximum(abs, u.cache.residual) < 1e-11
        end
    end

    @testset "Pure Neumann" begin
        # u = x² - y², determined only up to a constant
        ∂x, ∂y, B = operators(20)
        for method in (:qr, :svd), scale_columns in (true, false)
            u = solve(∂x^2 + ∂y^2 => 0, B(bottom)*∂y => 2, B(top)*∂y => -2, B(left)*∂x => -2, B(right)*∂x => 2;
                domain=square, show_info=false, method, scale_columns)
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

    @testset "Plotting extension" begin
        u = manufactured(n=12)
        doubled(u) = (x, y; kwargs...) -> 2u(x, y; kwargs...)
        for fig in (CairoMakie.plot(u; divisions=32),
                    CairoMakie.plot(u; divisions=32, diagnostics=false, draw_boundary=true),
                    CairoMakie.plot(doubled ∘ u; divisions=32, mask=false))
            @test fig isa CairoMakie.Figure
            @test !isempty(sprint(show, MIME("image/png"), fig))
        end
    end
end
