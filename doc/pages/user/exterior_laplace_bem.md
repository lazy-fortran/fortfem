---
title: Exterior Laplace BEM
---

Exterior Dirichlet problem outside the unit circle,

$$ \Delta u = 0 \ \text{for}\ r > 1, \qquad u = \cos\theta \ \text{on}\ r = 1, $$

with the decaying solution \(u = \cos\theta / r\). A piecewise-constant
single-layer density \(\sigma\) with

$$ u(x) = \int_{r=1} G(x,y)\,\sigma(y)\,ds_y, \qquad G(x,y) = -\frac{1}{2\pi}\log|x-y|, $$

is assembled, solved and evaluated at exterior points. No artificial outer
boundary is needed. The program stops if the field deviates from
\(\cos\theta/r\) beyond its tolerance.

![Exterior solution](|media|/output/example/laplace_exterior_bem_circle/exterior_laplace_solution_2d.png)

```fortran
{!example/laplace_exterior_bem_circle/laplace_exterior_bem_circle.f90!}
```
