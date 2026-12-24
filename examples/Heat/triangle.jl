using EmbossPDE
using GLMakie

n = 30

∂x, ∂y, B = operators(n)
x,y = variables()

# Domain
bottom = y =>-1
right  = x => 1
hypot  = y => x

domain = (≥(bottom), ≤(right), ≤(hypot))

# Equations: insulated on the hypotenuse
pde = ∂t - (∂x^2 + ∂y^2) => 0
bcs = (B(bottom) => x^2, B(right) => -y, B(hypot)*(∂x-∂y) => 0)

# Initial condition: a hot spot. It doesn't match the boundary values, so the edges are suddenly heated at t = 0.
u₀(x,y) = 5*exp(-20*((x-0.4)^2 + (y+0.4)^2))

# Solution
u = solve(pde, bcs; domain, initial=u₀)
plot(u(0.05))

# Several times at once
# frames = u(0:0.01:0.5)
