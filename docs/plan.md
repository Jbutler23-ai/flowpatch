# Flowpatch plan

Build an offline incompressible fluid solver for people creating game and
simulation scenes. The small Poisson example is the first numerical reference.

## Coupled fields

- Store pressure at cell centers and velocity components at faces.
- Add advection and pressure projection with explicit units and boundary rules.
- Represent obstacles with cut cells while conserving flux across shared faces.
- Choose each time step from stated stability limits and report the limiting cell.

## Pressure and accuracy

Use manufactured fields to check signs, boundary conditions and grid convergence.
Measure divergence before and after projection. Set pressure tolerances from
the residual, not from whether a rendered result looks plausible.

The planned pressure target is relative residual at most 1e-6 on specified
manufactured cases. Each benchmark must state its norm, grid, boundaries and
stopping rule. Difficult boundary cases need independent reference solutions.
Pressure boundary rules must follow the velocity and obstacle conditions. The
fixed boundary scalar example is not a completed fluid projection step.

Build the larger pressure solver around a multilevel method with explicit coarse
grid operators, obstacle fractions and a pressure gauge for closed domains. Check
right hand side compatibility before solving a system with a pressure nullspace.
The advection, obstacle and projection steps must use the same face fluxes.

Freeze a manufactured corpus before comparing implementations. Use grids of
16, 32 and 64 cells per axis with recorded analytic fields and boundary values.
Require relative pressure residual at most 1e-6 and report solution error at each
resolution. For projection cases, require final divergence L2 norm divided by
the initial norm to be at most 1e-6 when the initial norm is nonzero. Record the
absolute norm for initially divergence free cases rather than divide by zero.
Include disconnected fluid regions and narrow obstacle gaps. Check each region's
compatibility and flux balance separately.

## Storage and jobs

Develop blocked field storage and worker scheduling within a shared memory
budget. Checkpoint all coupled fields, time step decisions and scene settings.
After restart, compare fields with an uninterrupted run within a stated numeric
tolerance. Older background work must not appear under an edited scene.

The scale target is 256 cubed cells within 2 GiB across the application and its
workers. This has not been measured and is not a promise of interactive speed.

Record CPU model, core count, operating system, Python version and peak memory
across all application processes, including the browser. The proposed benchmark
profile allows four logical cores on a machine with 16 GiB RAM; it is not a
guarantee about available hardware. Record pressure iterations, time per step
and temporary disk use along with errors. Restart comparisons use identical
inputs and time steps, with maximum absolute field difference at most 1e-10 in
dimensionless test units on the same numerical backend.

## Scene tools

Add an offline browser viewer, a scene editor and diagnostic plots. Keep pressure,
divergence and convergence metrics available alongside the images. All scenes
and numerical fixtures will be generated locally.

## Background

[Stable Fluids by Jos Stam](https://graphics.stanford.edu/courses/cs448-01-spring/papers/stam.pdf)
describes advection and projection for graphics. Its distinction between visual
behavior and physical accuracy is why this plan keeps residual, divergence and
convergence checks separate from rendered images.
