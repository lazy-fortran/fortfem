# FortFEM

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24223527.svg)](https://doi.org/10.5281/zenodo.24223527)

FortFEM is a Fortran library for finite-element and boundary-element methods,
with structure-preserving (finite-element exterior calculus) discretisations,
open-boundary operators and sparse direct solves. It is research code, and its
API can change between releases.

Documentation: <https://lazy-fortran.github.io/fortfem/>

- [User guide](https://lazy-fortran.github.io/fortfem/page/user/index.html):
  installation and worked examples
- [Developer guide](https://lazy-fortran.github.io/fortfem/page/developer/index.html):
  build, test and contribute
- [API reference](https://lazy-fortran.github.io/fortfem/lists/modules.html)

## Installation

In the `[dependencies]` table of an [fpm](https://github.com/fortran-lang/fpm)
project:

```toml
fortfem = { git = "https://github.com/lazy-fortran/fortfem.git" }
```

## Example

Poisson equation -Δu = 1 on the unit square with u = 0 on the boundary, from
[`example/simple_poisson`](https://github.com/lazy-fortran/fortfem/blob/main/example/simple_poisson/simple_poisson.f90):

```fortran
mesh = unit_square_mesh(20)
Vh = function_space(mesh, "Lagrange", 1)
u = trial_function(Vh)
v = test_function(Vh)
f = constant(1.0_dp)

a = inner(grad(u), grad(v))*dx
L = f*v*dx
bc = dirichlet_bc(Vh, 0.0_dp)
uh = function(Vh)

call solve(a == L, uh, bc)
print '(a, i0, a, f8.5)', "dofs = ", size(uh%values), &
    ", max u_h = ", maxval(uh%values)
call plot(uh, filename="poisson_solution.svg", title="u_h")
```

![Solution of the Poisson equation](https://lazy-fortran.github.io/fortfem/media/poisson_solution.svg)

## License and citation

MIT, see [LICENSE](https://github.com/lazy-fortran/fortfem/blob/main/LICENSE).
Cite FortFEM through its Zenodo record
[doi:10.5281/zenodo.24223527](https://doi.org/10.5281/zenodo.24223527), which
resolves to the latest release. `CITATION.cff` holds the full metadata.
