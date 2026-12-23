using EmbossPDE
using GLMakie

# The PDE can't be enforced inside the hole, so solve doesn't work here.
# Instead, find the steady state of ∂u/∂t = (∂x^2 + ∂y^2)u + 1

n = 40

∂x, ∂y, B = operators(n)
x,y = variables()

# Domain
outertop    = y => x-> sqrt(1-x^2)
outerbottom = y => x->-sqrt(1-x^2)
innertop    = y => x-> sqrt(0.5^2-x^2), -0.5..0.5
innerbottom = y => x->-sqrt(0.5^2-x^2), -0.5..0.5

domain = ((x,y) -> 0.5^2 ≤ x^2+y^2 ≤ 1,)

bcs = (B(outertop), B(outerbottom), B(innertop), B(innerbottom)) .=> 0
H, U = semidiscretise(∂x^2 + ∂y^2, bcs...; domain)

# Solution
u = U * -(H \ (U \ 1))
exact(r) = (1-r^2)/4 + 0.75/4/log(2)*log(r)
@show abs(u(0.6,0.4) - exact(hypot(0.6,0.4))) / exact(hypot(0.6,0.4))
plot(u)
