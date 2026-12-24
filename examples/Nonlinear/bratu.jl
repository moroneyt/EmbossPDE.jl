using EmbossPDE
using GLMakie

n = 30
c = 1  # there's no solution above c = 2

∂x, ∂y, B, X, Y, F = operators(n)
x,y = variables()

# Domain
bottom = y => x->-sqrt(1-x^2)
top    = y => x-> sqrt(1-x^2)

domain = (≥(bottom), ≤(top))

# Equations: ∇²u + c*exp(u) = 0, which is nonlinear (the Bratu problem, from combustion).
# Replacing exp(v) by exp(u) + exp(u)*(v-u) gives a linear PDE for a better solution v than the current one u:
#   ∇²v + c*exp(u)*v = c*exp(u)*(u-1)
∇² = ∂x^2 + ∂y^2
rhs(u) = c*exp(u)*(u-1)
bcs = (B(bottom), B(top)) .=> 0

benchmark = 2log(2*(2 - sqrt(4-2c))/c)  # exact solution at the centre

# Solution: start from exp(u) ≈ 1, then repeat (Newton's method)
u = solve(∇² => -c, bcs; domain)
for k = 1:4
    global u = solve(∇² + c*F(exp ∘ u) => rhs ∘ u, bcs; domain, show_info=false)
    @show abs(u(0,0) - benchmark) / abs(benchmark)
end
plot(u)
