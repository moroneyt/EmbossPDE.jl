using EmbossPDE
using Test
import CairoMakie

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
