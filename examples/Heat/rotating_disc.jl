using EmbossPDE
using GLMakie

n = 30
κ = 0.01  # diffusion
c = 2π    # rotation speed: one turn per unit time

∂x, ∂y, B, X, Y = operators(n)
x,y = variables()

# Domain
bottom = y => x->-sqrt(1-x^2)
top    = y => x-> sqrt(1-x^2)

domain = (≥(bottom), ≤(top))

# Equations: heat carried around by a rotating flow, with no heat lost through the boundary
pde = ∂t + c*(X*∂y - Y*∂x) - κ*(∂x^2 + ∂y^2) => 0
bcs = (B(bottom)*(X*∂x + Y*∂y) => 0, B(top)*(X*∂x + Y*∂y) => 0)

# Initial condition: a hot spot
u₀(x,y) = exp(-20*((x-0.5)^2 + y^2))

# Solution
u = solve(pde, bcs; domain, initial=u₀)
times = 0:0.02:2
frames = u(times)

# Animation
grid = range(-1, 1, length=100)
images = [[v(a,b) for a in grid, b in grid] for v in frames]

image = Observable(images[1])
title = Observable("t = 0.0")
fig, ax, hm = heatmap(grid, grid, image; colorrange=(0,1), axis=(; aspect=1, title))
Colorbar(fig[1,2], hm)
display(fig)

for i in eachindex(times)  # to save it instead: record(fig, "rotating_disc.mp4", eachindex(times)) do i
    image[] = images[i]
    title[] = "t = $(times[i])"
    sleep(1/30)
end
