using EmbossPDE
using GLMakie

n = 60
ε = 0.02  # diffusion; the smaller it is, the thinner the layer and the larger n needs to be

∂x, ∂y, B = operators(n)
x,y = variables()

# Domain
bottom = y =>-1
top    = y => 1
left   = x =>-1
right  = x => 1

domain = (≥(bottom), ≤(top), ≥(left), ≤(right))

# Equations: carried to the right by a flow, with a thin layer where it's forced to zero
pde = ∂x - ε*(∂x^2 + ∂y^2) => 0
bcs = (B(bottom) => 0, B(top) => 0, B(left) => y->cospi(y/2), B(right) => 0)

# Solution
u = solve(pde, bcs; domain)
@show sample = u(0.98,0.25) # inside the layer

# Separation of variables: u = X(x)*cos(πy/2), where X is a combination of exp(r₁*x) and exp(r₂*x)
r₁ = (1 + sqrt(1 + (π*ε)^2)) / 2ε
r₂ = (1 - sqrt(1 + (π*ε)^2)) / 2ε
benchmark = (exp(r₂*1.98) - exp(2r₂ - r₁*0.02)) / (1 - exp(2r₂ - 2r₁)) * cospi(0.25/2)
@show abs(sample-benchmark) / abs(benchmark)
plot(u)
