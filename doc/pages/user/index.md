---
title: User guide
ordered_subpage: poisson.md
ordered_subpage: mixed_poisson.md
ordered_subpage: anisotropic_diffusion.md
ordered_subpage: curl_curl.md
ordered_subpage: exterior_laplace_bem.md
ordered_subpage: wave_time_stepping.md
ordered_subpage: capi.md
---

## Installation

The [front page](../../index.html) gives the fpm dependency line. FortFEM
needs a Fortran 2018 compiler, BLAS/LAPACK and OpenMP. fpm fetches
[fortnum](https://github.com/lazy-fortran/fortnum) (quadrature, dense linear
algebra), [fortsparse](https://github.com/lazy-fortran/fortsparse) (sparse
direct solvers) and [fortplot](https://github.com/lazy-fortran/fortplot)
(plots). C and C++ programs use the CMake build in [C and C++ API](capi.html).

## Examples

Each example is a program under
[`example/`](https://github.com/lazy-fortran/fortfem/tree/main/example) that
the documentation build compiles and runs, and the figures and printed output
on its page come from that run. Run one locally with

```bash
fpm run --example simple_poisson
```

| Example | Problem | Discretisation |
| --- | --- | --- |
| [Poisson equation](poisson.html) | \(-\Delta u = 1\) | Lagrange P1, weak form API |
| [Mixed Poisson](mixed_poisson.html) | Darcy flux and pressure | Raviart-Thomas RT1, DG1 |
| [Anisotropic diffusion](anisotropic_diffusion.html) | \(-\nabla\cdot(K\nabla u) = f\) | P1, tensor coefficient |
| [Curl-curl](curl_curl.html) | \(\nabla\times\nabla\times E + E = J\) | Nédélec orders 1 to 5 |
| [Exterior Laplace BEM](exterior_laplace_bem.html) | \(\Delta u = 0\) outside a disk | single-layer boundary elements |
| [Wave time stepping](wave_time_stepping.html) | \(\dot q = -C^T v,\ \dot v = Cq\) | implicit midpoint |

The other programs under `example/` cover H(curl) problems on tetrahedra,
Dirichlet-to-Neumann maps, perfectly matched layers, Helmholtz and Maxwell
boundary integrals, FEM/BEM coupling and isogeometric spaces.
