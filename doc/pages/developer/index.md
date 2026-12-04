---
title: Developer guide
---

## Build and test

```bash
fpm build
make test
```

[AGENTS.md](https://github.com/lazy-fortran/fortfem/blob/main/AGENTS.md)
lists the other build and test commands and the code conventions.
[CONTRIBUTING.md](https://github.com/lazy-fortran/fortfem/blob/main/CONTRIBUTING.md)
lists the rules for a change, including regeneration of `src/generated/`.

The CMake build and its tests:

```bash
cmake -S . -B build/cmake -DFORTFEM_BUILD_TESTING=ON
cmake --build build/cmake -j2
ctest --test-dir build/cmake -L sparse --output-on-failure -j2
```

## Documentation

```bash
fo doc
```

builds this site into `build/doc`. It runs the programs listed under
`[extra.fo.doc]` in `fpm.toml` in `build/doc-media`, where they write their
figures and printed output, and then runs
[fdoc](https://github.com/lazy-fortran/fdoc) with the `[extra.fdoc]`
settings. The first of these programs, `readme_example_check`, stops the build
when the code block in `README.md` differs from
`example/simple_poisson/simple_poisson.f90`. Pages are Markdown files in
`doc/pages`. API pages come from the
`!!` doc comments in `src`.

## Code layout

| Path | Content |
| --- | --- |
| `src/fortfem_core.f90` | meshes, topology, geometry, function spaces |
| `src/fortfem_feec.f90` | weak forms, element families, assembly and solves |
| `src/fortfem_boundary.f90` | boundary operators, Dirichlet-to-Neumann maps, boundary elements |
| `src/fortfem_time.f90` | structure-preserving time steps |
| `src/fortfem_fourier.f90` | Fourier modes in a periodic direction |
| `src/fortfem_interop.f90` | exchange with external codes |
| `src/fortfem_plot.f90` | plots of meshes and solutions |
| `src/generated/` | reference-element kernels generated with [fortsym](https://github.com/lazy-fortran/fortsym) |
| `include/fortfem.h` | C API |
| `example/`, `test/`, `benchmark/` | programs, tests and benchmarks |
