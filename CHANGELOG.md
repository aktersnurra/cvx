# Changelog

## Unreleased

### Fixes from review

- Infeasibility report: `"the domain of the objective"` is listed when the
  objective's own domain is part of the contradiction. Where the certificate
  leaves a variable's column uncancelled, every constraint on that variable
  is listed; before, a constraint with a much smaller multiplier was dropped.
- SCS adapter: a result SCS marks inaccurate is `Iteration_limit`. Before, a
  run cut off after five iterations came back as a solution.
- A parameter bound twice in one solve is `Invalid_parameter`. Before, the
  solver used the last value and `Solution.objective` the first.
- A warm start from another compiled problem of the same size is refused.
- `quad_over_lin` and `rel_entr` evaluate to 0 at (0, 0), as their cone forms
  allow.
- `Osqp.setup` frees its settings and matrix wrappers when setup fails.
- Tests: a rejected program must fail with a type clash, not any error; every
  atom with a domain is checked to enforce it.

### Relative entropy

- `Cvx.rel_entr x y`, `x log (x / y)`: convex in the pair. It is what the
  entropic value at risk needs. Found by checking the atom list against
  Palomar's book and Boyd et al.; see the spec for the full comparison.

### Symmetric matrices and the semidefinite cone (milestone 9)

- `Cvx.Sym`: symmetric matrix variables, constants and matrices built from
  scalar expressions; `add`, `sub`, `neg`, `scale`, `get`, `diag`, `trace`,
  `entries`, `dot`; the constraint `Sym.psd`.
- `Cvx.lambda_max` (convex) and `Cvx.log_det` (concave).
- `Solution.sym` reads a matrix at the solution.
- `Cone_program.cones` has `psd`, between the second-order and exponential
  cones. The SCS adapter passes it on; OSQP refuses such a program.

### Parameters in the matrices, infeasibility certificates

- `Cvx.dot_param` works in constraints and inside atoms: the parameter lands
  in `A`.
- `Cvx.Nonneg.param` and `Cvx.Nonneg.bind`: a nonnegative scalar parameter
  that `scale_nonneg` and `*` accept, so it can scale a curved term. On a
  squared objective term it lands in `P`. `Nonneg.to_float` is removed.
- `Solver.S.update` takes `?p` and `?a`. The OSQP adapter replaces the values
  in place; the SCS adapter sets its workspace up again.
- A squared objective term scaled by zero goes to `P` like any other; before,
  the program's structure changed when the factor was zero.
- `Cvx.error`'s `Infeasible` carries the constraints the solver's certificate
  uses. `Solver.failure`'s `Infeasible` carries the certificate.
- `Osqp.solution` has `accurate`, and the OSQP adapter reports
  `Optimal_inaccurate`. Added `Osqp.primal_infeasibility_certificate`.
- `Scs.Solve_failed` carries the vectors SCS left, which hold the certificate.

### Project structure

- Renamed to `cvx` and split into three opam packages: `cvx` (pure OCaml),
  `cvx-osqp` and `cvx-scs`.
- `common` is gone: `Csc` moved to `Cvx.Sparse`, the symmetric and Cholesky
  helpers to `Cvx.Psd`, and the ctypes helper into each solver's bindings.
- Tests live in one directory per package, plus `test/integration`.
- Removed `bin/` (an FFI scratch program) and the unused `ppx_deriving`
  dependency. OCaml 5.3 is now the minimum.

### Solver bindings (milestone 1 of `.docs/specs/cvx.md`)

- The solver wrappers build again; `lib/ocvx` (the old DSL sketch) is
  excluded from the build.
- OSQP and SCS can be used in the same process. Each library is opened with
  `RTLD_LOCAL`, because both bundle their own QDLDL.
- SCS: solution buffers are OCaml-owned; the warm-start double free is gone.
- SCS: `solve ~prev_sol` returns `Invalid_data` when a length does not match.
- Both: buffers and solver handles stay reachable for as long as C uses them.

### The DSL (milestones 4 to 8)

- `Cvx`: problems are written as expressions whose curvature is tracked in
  their type, so a non-convex objective or constraint does not compile.
  `Cvx.Syntax` holds the operators.
- Atoms: `sum_squares`, `quad_form`, `sum_squares_pos`, `abs`, `norm1`,
  `norm2`, `norm_inf`, `max`, `min`, `pos`, `neg_part`, `sum_largest`,
  `quad_over_lin`, `sqrt`, `geo_mean`, `exp`, `log`, `entr`, `log_sum_exp`,
  `power`, `power_abs`, plus the affine ones (`sum`, `dot`, `*@`, `index`,
  `slice`, `cumsum`, `concat`).
- `Psd.t` (accepts singular matrices; `of_factor` for low rank plus diagonal)
  and `Nonneg.t`, validated once at construction. The old `Psd` helper
  functions are gone.
- Variable families (`var_seq`, `.%()`), `sum_for`, `for_all`.
- Parameters: `param`, `bind` / `:=`, `dot_param`. `compile` once, then
  `solve ~params` many times with a warm start.
- `Solution.value`, `Solution.objective`, `Solution.dual`; `Cvx.pp`;
  `Cvx.evaluate`.
- `Cone_program` (the single intermediate form) and `Solver` (the interface a
  solver implements, and `first_supported`).
- `Cvx_osqp.solver` and `Cvx_scs.solver`, new libraries `cvx-osqp` and
  `cvx-scs`. Squared terms in the objective stay a QP, so OSQP handles least
  squares, lasso, and linear-quadratic control.
- `examples/`: lasso, receding-horizon control, multi-period trading.

### Fixed

- `Osqp.solve` overflowed the heap on any problem with more constraints than
  variables: two solution buffers were allocated with each other's length.

### Sparse matrices and solver APIs (milestone 3)

- `Cvx.Sparse.Csc.of_triplets`: builds from `(row, col, value)` entries, sums
  repeats, and keeps explicit zeros so the pattern depends only on positions.
- `Csc.same_pattern`, `Csc.upper_triangle`, `Csc.is_upper_triangular`.
- `Csc.of_dense` rejects non-finite entries and ragged rows.
- `Osqp` and `Scs` take `Csc.t` in place of dense arrays. `P` is passed as its
  upper triangle.
- Both wrappers return `Invalid_data` for mismatched dimensions and vector
  lengths, at setup, update and warm start.
- `Osqp.update_matrices` returns `Invalid_data` when the sparsity pattern
  differs from setup. Before, the values were written into the wrong slots.
- `verbose` defaults to false in both wrappers.
- Fixed the name of the row-index field in the OSQP matrix binding.

### Tests

- Atoms: claimed curvature and monotonicity checked numerically; each cone
  form checked against the atom's value through SCS.
- Canonicalizer, against a recording fake solver: value-independent sparsity
  pattern, re-solve with parameters equals a fresh compile, variable columns.
- `test_typing`: programs the type checker must accept and must reject,
  checked against the built `cvx.cmi`.
- Whole problems on both solvers, with closed-form answers.
- Solver tests run under glibc's debugging allocator.
- Struct layout tests: each solver's bindings are compared with the installed
  C header (struct sizes, field offsets, field sizes).

- Hegel property tests for `Cvx.Sparse` and `Cvx.Psd`.
- Lifetime stress tests for both solvers (`test/support/gc_stress.ml`).
- A test that runs both solvers in one process.

### Formal model

- `formal/`: Lean model of the curvature typing, with eight proved statements.
- `test/cvx/curvature_bridge.ml`: Hegel differential test of the OCaml type
  checker against the Lean oracle, on the real interface and with every atom
  of the library. Run by `formal/verify.sh`.
