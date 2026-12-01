# Flowpatch

A starting point for a CPU fluid solver in Python. Right now it only solves a
small 2D Poisson problem with fixed boundary values using Jacobi iteration.
There is no fluid simulation or viewer yet.

## Run

Use Python 3.11 or newer. No installation or runtime dependencies are needed.

```sh
python -m flowpatch
python -m flowpatch --size 17 --tolerance 1e-8 --max-iterations 5000
python -m unittest discover -s tests -v
```

The generated example uses `u = x(1-x) + y(1-y)` on a unit square. The equation is
`-laplacian(u) = rhs`, so the example has `rhs = 4`. Its known solution supplies
the boundary values and an independent check on the result.

Output is JSON with the field, iteration count, residual, error and convergence
status. A converged run exits with code 0. An exhausted iteration limit exits
with code 1 and still prints the result. Invalid inputs exit with code 2.

The residual is its interior L2 norm divided by the interior RHS L2 norm. For a
zero RHS, the reported value is the absolute residual norm instead. The interior
starts at zero and the boundary never changes. Grids are limited to 65 by 65.

This reference implementation keeps the whole grid in memory. It does not yet
have velocities, advection, obstacles, adaptive time steps or pressure projection.
The [plan](docs/plan.md) covers those later stages.
