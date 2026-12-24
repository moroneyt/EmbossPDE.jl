using EmbossPDE
using GLMakie

n = 40

∂x, ∂y, B = operators(n)
x,y = variables()

# Domain
bottom = y =>-1
top    = y => 1
left   = x =>-1
right  = x => 1

domain = (≥(bottom), ≤(top), ≥(left), ≤(right))

# Equations: deflection of a plate under a uniform load, with its edges held flat
pde = (∂x^2 + ∂y^2)^2 => 1
bcs1 = (B(bottom), B(top), B(left), B(right)) .=> 0
bcs2 = (B(bottom)*∂y, B(top)*∂y, B(left)*∂x, B(right)*∂x) .=> 0

# Solution
u = solve(pde, bcs1, bcs2; domain)
@show sample = u(0,0)
benchmark = 0.00126531908 * 2^4  # known value for a plate of side 1, scaled to side 2
@show abs(sample-benchmark) / abs(benchmark)
plot(u)
