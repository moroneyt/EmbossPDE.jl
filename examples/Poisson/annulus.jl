using EmbossPDE
using GLMakie

n = 40

∂x, ∂y, B = operators(n)
x,y = variables()

# Domain
outertop    = y => x-> sqrt(1-x^2)
outerbottom = y => x->-sqrt(1-x^2)
innertop    = y => x-> sqrt(0.5^2-x^2), -0.5..0.5
innerbottom = y => x->-sqrt(0.5^2-x^2), -0.5..0.5

domain = ((x,y) -> 0.5^2 ≤ x^2+y^2 ≤ 1,)

# Equations
pde = ∂x^2 + ∂y^2 => -1
bcs = (B(outertop), B(outerbottom), B(innertop), B(innerbottom)) .=> 0

# Solution (the default, method=:leastsquares, can't deal with the hole)
u = solve(pde, bcs; domain, method=:nullspace)
r = sqrt(0.6^2 + 0.4^2)
benchmark = (1-r^2)/4 + 0.75/4/log(2)*log(r)
@show abs(u(0.6,0.4) - benchmark) / abs(benchmark)
plot(u)
