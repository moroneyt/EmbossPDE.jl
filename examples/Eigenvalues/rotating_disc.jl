using EmbossPDE
using GLMakie

n = 20
c = 5  # rotation speed

∂x, ∂y, B, X, Y = operators(n)
x,y = variables()

# Domain
bottom = y => x->-sqrt(1-x^2)
top    = y => x-> sqrt(1-x^2)

domain = (≥(bottom), ≤(top))

# Diffusion in a rotating flow. The operator is real, but most of its eigenvalues aren't.
L = ∂x^2 + ∂y^2 + c*(X*∂y - Y*∂x)
bcs = (B(bottom), B(top)) .=> 0

# Solution
λ, modes = eigenmodes(L, bcs; domain, nev=6)

# λ = -j² ± i*c*m, where j is a zero of the Bessel function Jₘ
zeros_of_J = [2.404825557695773, 3.831705970207512, 3.831705970207512, 5.135622301840683, 5.135622301840683, 5.520078110286311]
benchmark = -zeros_of_J.^2 + im*c*[0, -1, 1, -2, 2, 0]
@show maximum(minimum(abs.(λ .- b)) / abs(b) for b in benchmark)  # either of a pair can come first
plot(real(modes[2]))
