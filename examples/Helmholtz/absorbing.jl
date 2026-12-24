using EmbossPDE
using GLMakie
using LinearAlgebra

n = 60
k = 20

∂x, ∂y, B = operators(n)
x,y = variables()

# Domain
bottom = y =>-1
top    = y => 1
left   = x =>-1
right  = x => 1

domain = (≥(bottom), ≤(top), ≥(left), ≤(right))

# Equations: waves from a small source, absorbed (approximately) by the boundary
source(x,y) = exp(-50*((x+0.3)^2 + (y-0.2)^2))
pde = ∂x^2 + ∂y^2 + k^2*I => source
bcs = (-B(bottom)*∂y - im*k*B(bottom) => 0,
        B(top)*∂y    - im*k*B(top)    => 0,
       -B(left)*∂x   - im*k*B(left)   => 0,
        B(right)*∂x  - im*k*B(right)  => 0)

# Solution
u = solve(pde, bcs; domain)
plot(real(u))
# plot(abs ∘ u)
