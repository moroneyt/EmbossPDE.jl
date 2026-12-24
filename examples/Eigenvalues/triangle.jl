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

# Eigenvalue problem (∂x^2 + ∂y^2)u = λu
bcs = (B(bottom), B(right), B(hypot)) .=> 0
# bcs = (B(bottom)*∂y, B(right)*∂x, B(hypot)*(∂x-∂y)) .=> 0   # Neumann

# Solution
λ, modes = eigenmodes(∂x^2 + ∂y^2, bcs; domain)
benchmark = -(π/2)^2 * [5, 10, 13, 17, 20, 25, 26, 29, 34, 37]
@show maximum(abs.(λ - benchmark) ./ abs.(benchmark))
plot(modes[1])
