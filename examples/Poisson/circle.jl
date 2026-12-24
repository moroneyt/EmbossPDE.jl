using EmbossPDE
using GLMakie

n = 40

∂x, ∂y, B = operators(n)
x,y = variables()

# Domain
top    = y => x-> sqrt(1-x^2)
bottom = y => x->-sqrt(1-x^2)

domain = (≥(bottom), ≤(top))

# Equations
pde = ∂x^2 + ∂y^2 => 1
bcs = (B(bottom), B(top)) .=> 0

# Solution
u = solve(pde, bcs; domain)
@show sample = u(0.5,-0.25) # arbitrary point
benchmark = (0.5^2 + 0.25^2 - 1)/4  # u = (x^2 + y^2 - 1)/4
@show abs(sample-benchmark) / abs(benchmark)
plot(u)
