---
title: Mixed Poisson
---

Flux \(q = -\nabla p\) in Raviart-Thomas RT1 and pressure \(p\) in
discontinuous P1 (DG1) on the unit square:

$$ (q,\tau) - (p, \nabla\cdot\tau) = 0, \qquad (\nabla\cdot q, v) = (f, v), $$

with the exact solution \(p = \sin(\pi x)\sin(\pi y)\) and
\(f = 2\pi^2 \sin(\pi x)\sin(\pi y)\). The program solves on three meshes and
stops if the observed convergence order of flux or pressure is 1.45 or lower.

![Pressure on the finest mesh](|media|/output/example/mixed_poisson/mixed_poisson_solution_2d.png)

![L2 errors against mesh spacing](|media|/output/example/mixed_poisson/mixed_poisson_convergence_1d.png)

```fortran
{!example/mixed_poisson/mixed_poisson.f90!}
```
