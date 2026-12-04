---
title: Anisotropic diffusion
---

P1 elements for

$$ -\nabla\cdot(K\nabla u) = f, \qquad K = \mathrm{diag}(1000, 1), $$

on the unit square with the exact solution \(u = \sin(\pi x)\sin(\pi y)\).
Each element matrix comes from `assemble_tensor_diffusion_matrix`. The program
stops if the error against the exact solution exceeds its bound or the
discrete energy is not positive.

![Computed solution](|media|/output/example/anisotropic_tensor_diffusion/anisotropic_solution_2d.png)

```fortran
{!example/anisotropic_tensor_diffusion/anisotropic_tensor_diffusion.f90!}
```
