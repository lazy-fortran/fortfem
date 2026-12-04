---
title: C and C++ API
---

CMake builds the shared library `fortfem::capi` and installs a CMake package.
It needs LAPACK and OpenMP and fetches the pinned fortnum and fortsparse
revisions unless these targets already exist.

```bash
cmake -S . -B build/cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build/cmake
cmake --install build/cmake --prefix /desired/prefix
```

```cmake
find_package(fortfem CONFIG REQUIRED)
target_link_libraries(my_app PRIVATE fortfem::capi)
```

The header
[`include/fortfem.h`](https://github.com/lazy-fortran/fortfem/blob/main/include/fortfem.h)
documents the zero-based array layouts, the process-local handles and the
status arguments. Inside a CMake build, `fortfem::api` is the Fortran library
and `fortfem::plot` adds plotting.

## Options

| Option | Default | Effect |
| --- | --- | --- |
| `FORTFEM_FETCH_DEPENDENCIES` | `ON` | Fetch pinned dependencies that are not already targets |
| `FORTFEM_BUILD_TESTING` | `ON` for a top-level build | Build the C API and sparse adapter tests |
| `FORTFEM_NATIVE_SPARSE_ONLY` | `ON` | Disable SuperLU, UMFPACK, MUMPS and CUDA in the fetched fortsparse |
| `FORTFEM_WITH_PLOT` | `ON` | Build `fortfem::plot` with fortplot |
| `FORTFEM_TRIANGLE_COMPAT_ONLY` | `OFF` | Build only the dependency-free `fortfem::triangle_compat` mesher |
| `FORTFEM_ELEMENT_KERNELS_ONLY` | `OFF` | Build only the dependency-free batched element and CSR interface |
| `FORTFEM_ENABLE_CUDA` | `OFF` | Build batched CUDA element kernels |
| `FORTFEM_BUILD_BENCHMARKS` | `OFF` | Build the element scaling benchmark |
| `FORTFEM_ENABLE_ENZYME` | `OFF` | Compare element kernels with Flang/Enzyme derivatives |
| `FORTFEM_ENZYME_REQUIRED` | `OFF` | Fail if the Enzyme toolchain is missing |

## Sparse direct solves

Sparse solves use the native CPU backend of fortsparse for real and complex
matrices. With AMD or METIS available it runs supernodal LU, ordered by nested
dissection by default and by AMD under a memory cap. The solve and factor
routines take an optional fortsparse `sparse_options_t` as their last
argument to choose the ordering or a memory cap.
