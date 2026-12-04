---
title: Poisson equation
---

Find \(u\) with

$$ -\Delta u = 1 \ \text{in}\ \Omega = (0,1)^2, \qquad u = 0 \ \text{on}\ \partial\Omega, $$

in the weak form \(\int_\Omega \nabla u\cdot\nabla v\,dx = \int_\Omega f v\,dx\)
for all test functions \(v\), with Lagrange P1 elements on a 20 by 20 mesh.

```fortran
{!example/simple_poisson/simple_poisson.f90!}
```

Output:

```text
{!build/doc-media/simple_poisson.txt!}
```

![Solution of the Poisson equation](|media|/poisson_solution.svg)
