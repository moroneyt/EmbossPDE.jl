# EmbossPDE

EMbedded BOundary Spectral Solver for PDEs in two dimensions.

⚠️This is a work in progress.

## Example
Laplace's equation on a triangle with Dirichlet and Neumann boundary conditions.
```
# Only needed the first time
using Pkg
pkg"activate --temp"
pkg"add https://github.com/moroneyt/EmbossPDE.jl, GLMakie"
using EmbossPDE
using GLMakie: plot

n = 60  # polynomial degree

∂x, ∂y, B = operators([-1..1, -1..1], n)
x,y = variables()

# Domain
bottom = y =>-1
right  = x => 1
hypot  = y => x

domain = (≥(bottom), ≤(right), ≤(hypot))

# Equations
pde = ∂x^2 + ∂y^2 => 0
bc1 = B(bottom) => x^2
bc2 = B(right) => -y
bc3 = B(hypot)*(∂x-∂y) => 0

# Solution
u = solve(pde, bc1, bc2, bc3; domain)
plot(u)

```
![Triangle solution](https://github.com/moroneyt/EmbossPDE.jl/blob/main/triangle.png)

## Writing down a problem

**Operators.** `operators(boundingbox, n)` returns `∂x, ∂y, B, X, Y, Fx, Fy`; take as many as you need. `X` and `Y` multiply by `x` and `y`, and `Fx(f)` and `Fy(f)` multiply by `f(x)` and `f(y)`. Combine them as matrices, e.g. `∂x^2 + ∂y^2 + 50^2*I` (with `using LinearAlgebra` for `I`).

**Boundaries** are of the form `y => f(x)` or `x => f(y)`, where the right hand side is a number, a polynomial like `(y-3)/4`, or a function like `x -> sqrt(1-x^2)`. Give a range if the boundary doesn't span the bounding box: `top = y => 1, -1..0`.

**Boundary conditions** are written with `B`:
```
B(bottom) => x^2                     # Dirichlet
B(hypot)*(∂x-∂y) => 0                # Neumann
2*B(right) + B(right)*∂x => 1        # Robin
```
They can also be complex, such as an absorbing boundary `B(right)*∂x - im*k*B(right) => 0`, and so can the PDE. Plot a complex solution with `plot(real(u))`, `plot(imag(u))` or `plot(abs ∘ u)`.

To collect them, use a tuple rather than a vector: `bcs = (bc1, bc2, bc3)`, then `solve(pde, bcs; domain)`.

**Solutions** are functions: `u(0.5, -0.25)` evaluates one, giving `NaN` outside the domain. They can be plotted with any Makie backend, and differentiated with ForwardDiff.

The operators can also be applied to a solution, using the same notation as the PDE:
```
ux = ∂x*u
uy = ∂y*u
ux(0.5, -0.25)
plot(ux)
```

## Time-dependent problems

Include `∂t` in the PDE, and give an initial condition:
```
u₀(x,y) = 5*exp(-20*((x-0.4)^2 + (y+0.4)^2))

u = solve(∂t - (∂x^2 + ∂y^2) => 0, bc1, bc2, bc3; domain, initial=u₀)
plot(u(0.05))             # solution at t = 0.05
frames = u(0:0.01:0.5)    # solutions at many times
```
The solution is computed with a matrix exponential, so there's no time step to choose. The PDE and boundary conditions can't themselves depend on time.

## Eigenvalue problems

```
bcs = (B(bottom), B(right), B(hypot)) .=> 0
λ, modes = eigenmodes(∂x^2 + ∂y^2, bcs; domain)
plot(modes[1])
```
This finds `λ` and `u` such that `(∂x^2 + ∂y^2)*u = λ*u`, for the 10 eigenvalues closest to zero (change this with `nev`).

For anything else, `semidiscretise` gives you the matrix `H` for the system `y' = H*y`, and a `U` that converts between functions and vectors:
```
H, U = semidiscretise(∂x^2 + ∂y^2, bcs; domain)
u = U * exp(0.05*H) * (U \ u₀)
```

## What to expect

`n` is the polynomial degree, and increasing it is the main thing to try if you need more accuracy.

* If the solution is smooth, expect close to machine precision.
* Make the bounding box fit the domain tightly. `solve` enforces the PDE on the whole box, so empty space around the domain can cost a lot of accuracy.
* Corners usually make the solution less smooth. The examples with corners typically have relative errors of `1e-4` to `1e-7`.
* `maxresidual`, shown after each solve, measures how well the equations are satisfied. It's a guide, not a bound on the error.

### Requirements and limitations

* Boundary data must be continuous, including where boundaries meet.
* Every part of the boundary needs a boundary condition. A missing one may go unnoticed, and the solution will be wrong.
* `solve` enforces the PDE on the whole bounding box, so the right hand side must make sense there, and not just in the domain. If it's singular somewhere outside the domain, try `method=:nullspace`.
* For domains with holes, use `solve(...; method=:nullspace)`, which enforces the PDE only inside the domain. It needs zero boundary data. It's slower than the default `method=:leastsquares`, and usually less accurate if there's no hole and the bounding box is tight. See `examples/Poisson/annulus.jl`.
* Time-dependent problems need some damping, such as diffusion. Without it, as in the Schrödinger equation, you'll get an error unless the domain is a rectangle.
* Re-entrant corners, as in an L-shape, generally give poor accuracy.

See the `examples` directory for more.

[![Build Status](https://github.com/moroneyt/EmbossPDE.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/moroneyt/EmbossPDE.jl/actions/workflows/CI.yml?query=branch%3Amain)
