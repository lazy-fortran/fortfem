# Contributing

FortFEM accepts small, independently validated changes. [AGENTS.md](AGENTS.md)
lists the build and test commands and the conventions of the code.

1. Pick one narrowly scoped issue.
2. Make the smallest complete change.
3. Add a test with an independent oracle: a manufactured or exact solution, a
   published value or a separate implementation.
4. Regenerate generated sources with `tools/codegen/generate.sh` when their
   generator changes; the check `tools/codegen/check_generated.sh` must pass.
5. Run `make test` before proposing the change.

Pointwise kernels are generated from symbolic definitions with
[fortsym](https://github.com/lazy-fortran/fortsym); do not edit files under
`src/generated/` by hand.

## Errors and derivatives

- Code that a solve or an operation can reach never calls `stop` or
  `error stop`. A failure travels back as a status, Go style: the last dummy
  argument is the status, the caller checks it right after the call and
  returns at once, so the first failure is the one reported.
- Operations called from C or Python report the fortad codes: 0 success,
  1 invalid input, 2 not converged, 3 singular, 4 derivative unavailable,
  5 internal.
- A failed value is never differentiated. Where the value exists but its
  derivative does not, for example at a kink, the code is 4. A derivative is
  never returned as a silent zero or NaN.
- Error estimates and residual norms are outputs, not statuses.
- Meshing, quadrature and assembly are reached from solves, so they follow
  the first rule as well: an invalid input is a status, not a stop.
