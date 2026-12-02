# Changelog

## 0.4.0 - 2026-12-03

- Changed: the policy of `Backtest.run` and `Backtest.run_shares` takes a
  third argument, `~drawdown`: how far the value is below its highest so
  far. Add `~drawdown:_` to a policy that does not use it.
- `Risk.drawdown_aversion`: the risk aversion for a drawdown, so that the
  portfolio takes less risk near a drawdown limit. It is equation (6) of
  Nystrup, Boyd, Lindström and Madsen (2019).
- `Estimate.iewma`: the iterated EWMA covariance of Engle (2002), as in
  Johansson, Ogut, Pelger, Schmelzer and Boyd (2023). The volatilities
  follow a short half-life and the correlations a long one.
- `Combination`: one covariance prediction from several, with weights
  fitted on the latest periods by the largest log-likelihood. With iterated
  EWMAs as the predictors it is the CM-IEWMA of the same paper.
  `Combination.log_likelihood` compares predictors on periods that they
  did not see. The fit needs a solver with the exponential cone.
- `Shares.of_weights`: whole shares for the weights of an account, cut
  towards zero so that limits on the sizes of positions still hold.
- `Backtest.run_shares`: a backtest of an account in currency that holds
  whole shares and pays a fee for each order, for example a commission
  with a least amount.
- `Return.certainty_equivalent`: the certainty equivalent under exponential
  utility of a forecast that is a mixture of normal distributions, such as
  the regimes of a regime-switching model. It is problem (7) of Luxenberg
  and Boyd (2023). With one component it is the mean-variance objective.
  Needs a solver with the exponential cone.

## 0.3.0 - 2026-12-03

- Changed: `Iteration_limit` carries a value, `Solution.t option`. It holds
  the point where the solver stopped, when the solver marks that point as
  close to a solution: what OSQP and SCS call inaccurate and Clarabel almost
  solved. Before, the point was lost. `Ok` still means that the tolerances
  were met. Change `Error Iteration_limit` to `Error (Iteration_limit _)`
  in a match. For a solver package, `Solver.failure` has
  `Iteration_limit of raw option`.

## 0.2.0 - 2026-12-02

- `Estimate.tyler` and `Estimate.student_t` take `~shrinkage`, from 0 to 1.
  With it they accept a history with fewer periods than assets. For Tyler
  it is the estimator of Chen, Wiesel and Hero (2011), and
  `Estimate.tyler_shrinkage` gives their value for the coefficient. For
  Student t the covariance is drawn to the mean of the sample variances on
  the diagonal.

## 0.1.0 - 2026-12-02

### cvx-allocation, formerly cvx-portfolio

- The package `cvx-portfolio` is now `cvx-allocation`: the old name was one
  hyphen from `cvxportfolio`, Boyd's Python library for the same problem.
  The module is still `Portfolio`.
- The repository is `aktersnurra/cvx` (was `ocvx`).
- README: a note on solver settings for portfolio problems, and
  `test/portfolio/test_defaults.ml`, which records how close the solvers'
  default settings land.
- `Portfolio.Estimate`: `mean`, `covariance`, `ewma_mean`,
  `ewma_covariance`, `shrink` and `factor_model`, checked against numpy.
- `Portfolio.Backtest`: `run` a policy over a history of returns, and
  `summary`. The policy is given only the periods before the one it decides
  for.
- `Risk.worst_case_variance_ellipsoid`: the worst variance over covariance
  matrices within a distance of an estimate, with a shape matrix over the
  entries (Palomar lemma 14.4).
- `Estimate.ledoit_wolf_intensity`: the shrinkage intensity of Ledoit and
  Wolf, checked against scikit-learn.
- `Limit.relative_drawdown`: a limit on the fall from the peak as a
  fraction of the peak.
- Fixed a slow compile. A run on real returns found it (49 and 100 assets,
  daily data, CVXPY as the reference). A measure about the mean of the
  scenarios, or a path, compiled in time that grew with the square of the
  number of scenarios: 20 to 40 seconds at 500 scenarios. A row built from
  many rows now has one term for each column. The compile takes a tenth of
  a second.
- Fixed bad scaling in costs, from the same run. `Cost.linear`,
  `Cost.borrow`, `Cost.quadratic` and `Cost.market_impact` applied the rate
  inside the term. At a rate of a tenth of a percent, OSQP took half a
  second and stopped half a percent from the best answer. The largest rate
  is now outside the term. OSQP takes 5 ms and is correct to six digits.
- SCS 3.3. The bindings use its settings and info structs, and refuse an
  older library at load. SCS 3.3.2 converges on the real-data linear
  programs, and 3.2.11 did not: least CVaR over 500 scenarios takes 80 to
  180 ms at a tolerance of `1e-9`. `Scs.default_settings` uses the new
  default `acceleration_interval` of 5.
- `cvx-clarabel`: the Clarabel interior-point solver, for every cone. With
  its default settings it agrees with the CVXPY answers to ten digits or
  more on the real-data problems.
- `Estimate.student_t`, `Estimate.tyler` and `Estimate.spatial_median`:
  estimators for heavy-tailed returns (Palomar 3.3.3 and 3.5), checked
  against numpy and against their fixed-point equations.
- `Estimate.macroeconomic_factor_model` and
  `Estimate.fundamental_factor_model`: factor models by regression (Palomar
  3.6.2), checked against numpy.
- Fixed, from a backtest over the whole real-data history: after a period
  with a cost, `Backtest.run` gave the policy weights that summed to more
  than one. A cost now lowers the value and does not change the weights.
- `Estimate.student_t` is faster: about 20 iterations on real returns. The
  iteration of the book needed 350 to 650.
- `scripts/install-solvers.sh` builds libraries that do not depend on the
  processor of the build machine. A cached build crashed on a different CI
  runner with an illegal instruction.
- CI: a GitHub Actions workflow builds the solver libraries, checks the
  format, runs the tests and checks the Lean model.
- `scripts/install-solvers.sh` builds and installs SCS 3.3.2, OSQP 1.0.0
  and Clarabel 0.11.1.
- `Estimate.factor_model` computes only the factors you ask for when they
  are few of many. Ten factors of 500 assets take 0.26 s. The full
  decomposition took 6 s.
- Faster compile of a path (`cumsum`): the time is linear in the length.
  Ten years of days compile in less than a second. Before, it took half a
  minute.
- Faster estimators: the covariance and Ledoit-Wolf estimators are five to
  ten times faster at 500 assets.
- `Estimate.implied_returns` and `Estimate.black_litterman`: the returns
  the market portfolio implies, and those returns moved towards views.
  Checked against numpy and PyPortfolioOpt.
- Fixed: `Multi_period` with `costs` did not weigh a cost against the gain
  it bought, so any trade with a positive forecast was made whatever it
  cost, and value could be given away. What is left after the last period
  now counts in the objective, as in Boyd's problem (4.3).
- Fixed: `Estimate.factor_model` dropped a variance far below the largest.
- Fixed: `Backtest.run` accepted initial weights that were not finite, and
  could record a return below -1 in the step where everything is lost.
- README: the backtest snippet failed in its first period.
- OSQP adapter: a result OSQP marks inaccurate is `Iteration_limit`, as
  with SCS. Before, a solve that ran out of iterations close to a solution
  returned it as `Ok` with status `Optimal_inaccurate`. With that,
  no solution is inaccurate, so `Solution.status` and `Solver.status` are
  removed.

### cvx-portfolio, milestones 5 and 6


- `Formulation.max_sharpe` (with limits that scale with the weights) and
  `Formulation.risk_parity`: each a problem and a function that reads the
  weights from its solution.
- `Return.log_growth` (Kelly), `Return.worst_case_expected` (forecasts in an
  ellipsoid), `Return.expected_param`; `Risk.empirical_tracking_error`.
- `Multi_period`: Boyd's multi-period trading problem, compiled once, with
  holdings and per-period forecasts as parameters; `plan`, `first_trade`,
  and `shifted` for the next solve's warm start.
- `Cvx.Solution.with_values`: a solution with some variables given other
  values, for a warm start that is known to differ from the last solution.
- Checked against Palomar's book and Boyd et al.'s paper by a separate
  reader; the result is in `.docs/specs/portfolio.md`. One finding fixed:
  `risk_parity`'s documented equation holds for budgets that sum to one.
  The interface now states where turnover, concentration, leverage and cash
  follow a convention that differs from one of the texts.
- Added after the check: `Risk.drawdowns` (the falls period by period),
  `Portfolio.exposures` (factor exposures as an expression), and the limits
  `Return_at_least` and `Exposure` for `Formulation.max_sharpe`.
- `Risk.worst_case_variance_box` (a covariance known entry by entry to
  within limits) and `Risk.worst_case_volatility` (scenarios known to within
  a distance).
- `Risk.huber_tracking_error`, `Risk.Covariance` (a covariance matrix as a
  parameter), `Formulation.max_information_ratio`, and
  `Multi_period.create ?costs` for costs paid out of the portfolio.
- `.ocamlformat` added and the repo formatted.
- `Cvx.compile` returns the compiled problem and raises where it returned
  an error: `Invalid_argument` for a problem with no cone form or one that
  needs a cone the solver lacks, `Failure` if the solver's setup fails. Both
  are mistakes in the program, not outcomes of the data. `Unsupported` is
  gone from `Cvx.error`; `solve` still returns a result.
- `Cvx.solve` raises `Invalid_argument` for a parameter with no value, a
  parameter bound twice and a warm start from another problem, and
  `Cvx.bind` raises for a value that is not finite. `Missing_parameter`,
  `Invalid_parameter` and `Invalid_warm_start` are gone from `Cvx.error`,
  which is now only what depends on the numbers.
- Fixes from a review of the portfolio library:
  - Drawdown is measured from a start of zero, so a loss in the first period
    is a fall. Before, the running maximum began at the first point of the
    path and such a loss did not count, in the expressions and in
    `Risk.Value`.
  - `Formulation` weights raise when the scale is below a millionth of the
    size of the solution. The fixed threshold of 1e-12 was never met at a
    solver's usual accuracy, and absurd weights came back instead.
  - `max_information_ratio` requires `~limits` with one that bounds the
    weights (`Long_only`, `Lower`, `Upper` or `Leverage`); without one any
    multiple of the best step has the same ratio.
  - `Risk.Value` rejects entries and targets that are not finite.
  - `huber_tracking_error` documents that it is an upper bound where nothing
    pushes it down.
  - The EVaR property no longer skips levels above about 0.84; the reason
    given for skipping them was wrong.
- `Cvx.inv_power x p`, `x^(-p)` on `x > 0`: convex and decreasing, for
  utilities with a negative power.
- `examples/portfolio.ml`: a frontier, a least-CVaR portfolio and a run of
  multi-period trading.
- Test fix in `cvx`: the property test of the cone forms discards a random
  case on which SCS runs out of iterations. Since SCS's inaccurate results
  became `Iteration_limit`, such a case failed the test now and then.

### cvx-portfolio, milestones 2 to 4

- Scenario risk: `Return.scenarios`; `Risk.mean_absolute_deviation`,
  `semivariance`, `lower_partial_moment`, `worst_case`, `cvar`.
- Costs: `Cost.linear`, `market_impact`, `quadratic`, `borrow`, `turnover`.
- Limits: `Limit.concentration`, `exposure`, `neutral`, `beta_neutral`,
  `turnover`, `participation`, `risk`, `return`.
- `Risk.tracking_error`, `Risk.worst_case_variance`.
- Measures with constraints of their own, as `{ value; subject_to }`:
  `Risk.max_drawdown`, `average_drawdown`, `cdar`, `evar`;
  `Return.cumulative`.
- `Risk.Value`: each scenario and path measure computed from numbers, for
  reporting and as the reference in the tests.
- `Cvx.power_pos x p`, `max(x, 0)^p`: a power that accepts a convex
  argument. Used for lower partial moments of order above 2.

### cvx-portfolio (milestone 1 of `.docs/specs/portfolio.md`)

- New package `cvx-portfolio`, module `Portfolio`: portfolio terms as `cvx`
  expressions and constraints, keeping the curvature types.
- `Return.expected`; `Risk.variance`, `Risk.volatility`,
  `Risk.factor_variance` (never forms the asset-by-asset matrix and stays a
  QP); `Limit.budget`, `dollar_neutral`, `long_only`, `bounds`, `leverage`,
  each named for infeasibility reports.
- Tests: closed-form mean-variance answers on both solvers, the efficient
  frontier from one compiled problem, a covariance that changes between
  solves through parameter rows, and the programs the type checker must
  accept and reject.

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
