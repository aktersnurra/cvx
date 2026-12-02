# cvx

Convex optimization for OCaml. Native bindings to the [OSQP](https://osqp.org), [SCS](https://www.cvxgrp.org/scs/) and [Clarabel](https://clarabel.org) solvers via ctypes.

## Status

- **cvx** — the typed DSL, canonicalization and the solver interface ✓
- **cvx-osqp** — OSQP: linear and quadratic programs ✓
- **cvx-scs** — SCS: also second-order, semidefinite, exponential and power
  cones ✓
- **cvx-clarabel** — Clarabel: the same cones, with an interior-point
  method. It takes a few tens of iterations at any scaling and gives
  answers to many digits. It has no warm start, and a change of data sets
  the problem up again ✓
- Symmetric matrix variables and the semidefinite cone (`Cvx.Sym`,
  `lambda_max`, `log_det`), solved by SCS

## Writing a problem

A problem is an expression. Its curvature is part of its type, so a
non-convex objective or constraint is a compile error.

```ocaml
let lasso a b lam =
  let open Cvx in
  let open Syntax in
  let x = var ~name:"x" 10 in
  ( x,
    minimize
      (sum_squares ((mat a *@ x) - vec b) + (nonneg lam * norm1 x))
      ~subject_to:[ x >=. -1.; x <=. 1. ] )

let () =
  let x, problem = lasso a b 0.5 in
  (* OSQP if the problem is a quadratic program, otherwise SCS. *)
  let solver = Cvx.Solver.first_supported [ Cvx_osqp.solver (); Cvx_scs.solver () ] in
  match Cvx.solve (Cvx.compile ~solver problem) with
  | Error e -> prerr_endline (Cvx.error_to_string e)
  | Ok sol -> Array.iter (Printf.printf "%f\n") (Cvx.Solution.value sol x)
```

These do not compile:

```ocaml
minimize (log y)                    (* concave, minimized *)
minimize (norm1 x - norm2 x)        (* convex minus convex *)
[ norm2 w >=. 1. ]                  (* a convex function bounded below *)
```

The error reads `Type no is not compatible with type yes`, at the offending
subexpression.

A problem with parameters is compiled once and solved many times:

```ocaml
let x0 = Cvx.param "x0" 4
let compiled = Cvx.compile ~solver problem
let sol = Cvx.solve compiled ~params:[ Cvx.bind x0 state ] |> Result.get_ok
```

A parameter may multiply a variable (`Cvx.dot_param`), and a nonnegative one
may scale a curved term:

```ocaml
let gamma = Cvx.Nonneg.param "gamma"
let problem = maximize (dot mu w - (gamma * quad_form w sigma)) ~subject_to:[ sum w ==. 1. ]
let sol = Cvx.solve compiled ~params:[ Cvx.Nonneg.bind gamma 2.5 ]
```

An infeasible solve returns `Infeasible names`, the constraints the solver's
certificate uses, with `"the domain of the objective"` first when the
objective is part of the reason. The list is as accurate as the certificate
and can include a constraint that plays no part.

See `examples/` for a lasso, a receding-horizon controller and a multi-period
trading problem, and `lib/cvx/cvx.mli` for every atom.

Things to know:

- `open Cvx.Syntax` shadows `+`, `-`, `*`, `<=`, `>=`, `==` and `:=`. Write
  integer arithmetic as `succ t` or `Stdlib.(t + 1)` inside it.
- A function parameter has one fixed type. If an affine argument is used both
  inside an atom and next to a curved term, wrap one use in `Cvx.affine`.
  Elements of `var_seq` do not need this.
- Dimension mismatches raise `Invalid_argument` when the expression is built.

## Portfolio optimization

`cvx-allocation` supplies portfolio terms as `cvx` expressions and
constraints, so the curvature checks still apply: maximizing a risk measure
does not compile.

```ocaml
open Cvx
open Cvx.Syntax
open Portfolio

let w = var ~name:"w" n
let gamma = Nonneg.param "gamma"

let problem =
  maximize
    (Return.expected mu w - (gamma * Risk.variance sigma w))
    ~subject_to:[ Limit.budget w; Limit.long_only w; Limit.leverage w 1.5 ]
```

What it has:

- **Returns:** expected, per scenario, cumulative, log growth (Kelly), worst
  case over an ellipsoid of forecasts, and the certainty equivalent of a
  forecast with regimes (a mixture of normal distributions).
- **Risk:** variance, volatility, factor-model variance, tracking error,
  worst-case variance over a list or a box of covariances, a covariance as
  a parameter; on scenarios, mean absolute deviation, semivariance,
  lower partial moments, worst case, CVaR, EVaR; on a path, the drawdown of
  every period, maximum and average drawdown and CDaR.
- **Costs:** linear, market impact (3/2 power), quadratic, borrowing,
  turnover.
- **Limits:** budget, dollar neutral, long only, bounds, leverage,
  concentration, factor exposure and neutrality, beta neutrality, turnover,
  participation, the fall from the peak, and a limit on any risk or return. Each has a name, which
  is what an infeasible problem reports.
- **Formulations:** maximum Sharpe ratio, maximum information ratio and
  risk parity, which need a change of variables.
- **Multi-period trading:** compiled once, re-solved each period with new
  holdings and forecasts.
- **Estimates:** mean and covariance of a history, exponentially weighted
  versions, the iterated EWMA covariance (`Estimate.iewma`) that lets the
  volatilities change faster than the correlations, shrinkage towards equal variances with the intensity of Ledoit
  and Wolf, a statistical factor model, and Black and Litterman's expected
  returns from a market portfolio and views. The plain estimators, as a
  starting point.
- **Combined predictions:** `Combination` joins several covariance
  predictions into one. It fits the weights on the latest periods, so the
  prediction follows the predictor that did well lately. With iterated
  EWMAs of several half-lives it is the CM-IEWMA of Johansson, Ogut,
  Pelger, Schmelzer and Boyd (2023).
- **Estimates for heavy tails:** daily returns have outliers, and one
  outlier can ruin a sample covariance. `Estimate.student_t` gives a mean
  and a covariance that an outlier moves little. `Estimate.tyler` gives the
  shape of the covariance for any tails. `Estimate.spatial_median` is a
  robust mean. Both take `~shrinkage`, for a history with fewer periods
  than assets. `Estimate.tyler_shrinkage` gives the value of Chen, Wiesel
  and Hero for Tyler's estimate.
- **Factor models by regression:** `Estimate.macroeconomic_factor_model`
  uses factors that you observe. `Estimate.fundamental_factor_model` uses
  loadings that you supply, such as industries.
- **Backtest:** runs a policy over a history of returns and reports what it
  held, traded, paid and earned. The policy is given only the periods
  before the one it decides for.

```ocaml
let policy ~history ~holdings ~drawdown:_ =
  (* Nothing to estimate from in the first periods: stay put. *)
  if Array.length history < 12 then holdings else
  let sigma = Estimate.shrink ~intensity:0.2 (Estimate.covariance history) in
  match
    solve compiled
      ~params:(bind forecast (Estimate.mean history)
               :: Risk.Covariance.bind covariance sigma)
  with
  | Ok sol -> Solution.value sol w
  | Error _ -> holdings

let steps = Backtest.run ~initial ~policy returns
let s = Backtest.summary ~periods_per_year:12. steps
```

The policy is also told the drawdown of its value. With
`Risk.drawdown_aversion` the risk aversion grows as the drawdown nears a
limit, and the portfolio moves into cash:

```ocaml
let policy ~history ~holdings ~drawdown =
  let gamma = Risk.drawdown_aversion ~limit:0.15 ~drawdown 2. in
  (* maximize the return less gamma times the variance, with cash allowed *)
  ...
```

An account holds whole shares and pays a fee for each order.
`Shares.of_weights` gives the shares for the weights, and
`Backtest.run_shares` runs the same policy on prices for an account in
currency:

```ocaml
(* 0.25%, and 39 at the least, for each order. *)
let fee ~asset:_ ~value = Float.max 39. (0.0025 *. value)
let steps = Backtest.run_shares ~fee ~cash:100_000. ~policy prices
let s = Backtest.summary (Array.map (fun a -> a.Backtest.step) steps)
```

`examples/portfolio.ml` has the whole of it.

### Solver settings

The solvers' default tolerances are loose for portfolio numbers. Weights
are fractions and returns are a few percent, so a tolerance of `1e-3` is
not small beside them. On the three-asset problem in
`examples/portfolio.ml`, OSQP with its defaults (`eps_abs` and `eps_rel` of
`1e-3`, no polishing) returns weights that are off in the fourth decimal
and sum to 0.9998, not 1. SCS with its defaults (`1e-4`) agreed with the
exact answer to six digits on that problem. On the least-CVaR problem of
the same example, a linear program, OSQP's defaults are off in the third
decimal (0.3355 for a weight of 1/3). `test/portfolio/test_defaults.ml`
holds the defaults to those margins: a thousandth, and a hundredth for
OSQP on the linear program.

For weights to trade on, ask for more:

```ocaml
let osqp =
  Cvx_osqp.solver
    ~settings:
      {
        Cvx_osqp.default_settings with
        eps_abs = 1e-7;
        eps_rel = 1e-7;
        polishing = true;
        max_iter = 100_000;
      }
    ()

let scs =
  Cvx_scs.solver
    ~settings:{ Cvx_scs.default_settings with eps_abs = 1e-9; eps_rel = 1e-9 }
    ()
```

These are the settings the library's tests run with. Two things to expect
with them:

- A solver that cannot reach the tolerance returns `Error (Iteration_limit
  _)`, never `Ok`. When the solver marks the point where it stopped as
  close to a solution, that point is in the error:
  `Error (Iteration_limit (Some close))`. Read it with `Solution.value`
  as you read a solution. It meets looser tolerances that the solver
  chooses, so check it before you use it. A trading loop can use it, keep
  the previous holdings, or solve again with looser settings.
  It does happen: on least CVaR with 279 stocks and 500 scenarios, Clarabel
  stopped a little short of its default tolerance of 1e-8 on 10 of 131
  problems, with residuals near 4e-8.
- Use SCS or Clarabel for the linear programs, least CVaR and least
  drawdown. At real sizes (500 scenarios, 50 to 100 assets) they take a
  tenth of a second to a second. OSQP does not converge on them at the
  tight settings above.
- Clarabel (`Cvx_clarabel.solver ()`) needs no settings. With its defaults
  it agreed with the reference to ten digits or more on every problem of
  that run, and it was as fast as the others or faster. Use it for a
  problem that you solve once. For a problem that you solve each period
  with new numbers, OSQP and SCS start from the last answer. Clarabel
  cannot. At 500 assets Clarabel was not faster than OSQP or SCS.
- OSQP does not converge on some problems whose solution is exactly zero
  (nothing worth trading) or has several equally good answers. SCS solves
  those. `Cvx.Solver.first_supported` picks by problem class, not by this,
  so name SCS yourself where it matters.

## Using a solver directly

The solver wrappers can also be used without the DSL.

### OSQP — Quadratic Programming

Solve `minimize ½x'Px + q'x` subject to `l ≤ Ax ≤ u`:

```ocaml
open Cvx.Sparse

let () =
  (* P is symmetric; pass its upper triangle. *)
  let p = Csc.of_triplets ~nrows:2 ~ncols:2 [ (0, 0, 4.0); (0, 1, 1.0); (1, 1, 2.0) ] in
  let q = [| 1.0; 1.0 |] in
  let a = Csc.of_dense [| [| 1.0; 1.0 |]; [| 1.0; 0.0 |]; [| 0.0; 1.0 |] |] in
  let l = [| 1.0; 0.0; 0.0 |] in
  let u = [| 1.0; 0.7; 0.7 |] in
  match Osqp.setup ~p ~q ~a ~l ~u () with
  | Error _ -> print_endline "setup failed"
  | Ok t -> (
      match Osqp.solve t with
      | Error _ -> print_endline "solve failed"
      | Ok sol -> Array.iteri (fun i v -> Printf.printf "x[%d] = %f\n" i v) sol.x)

(* x[0] = 0.301376 *)
(* x[1] = 0.698396 *)
```

### SCS — Conic Programming

Solve `minimize ½x'Px + c'x` subject to `Ax + s = b, s ∈ cone`:

```ocaml
open Cvx.Sparse

let () =
  let p = Csc.of_triplets ~nrows:2 ~ncols:2 [ (0, 0, 3.0); (0, 1, -1.0); (1, 1, 2.0) ] in
  let c = [| -1.0; -1.0 |] in
  let a = Csc.of_dense [| [| -1.0; 1.0 |]; [| 1.0; 0.0 |]; [| 0.0; 1.0 |] |] in
  let b = [| -1.0; 0.3; -0.5 |] in
  (* One equality row, then two inequality rows. *)
  let cone : Scs.cone =
    { z = 1; l = 2; bu = [||]; bl = [||]; q = [||]; s = [||]; cs = [||];
      ep = 0; ed = 0; p = [||] }
  in
  match Scs.setup ~c ~a ~b ~p ~cone () with
  | Error _ -> print_endline "setup failed"
  | Ok t -> (
      match Scs.solve t () with
      | Error _ -> print_endline "solve failed"
      | Ok (sol, info) ->
          Array.iteri (fun i v -> Printf.printf "x[%d] = %f\n" i v) sol.x;
          Printf.printf "solved in %d iterations\n" info.iter)
```

### Settings

Both solvers expose the upstream numerical settings with sensible defaults:

```ocaml
(* OSQP *)
let settings = { Osqp.default_settings with verbose = false; max_iter = 10000 }
let t = Osqp.setup ~settings ~p ~q ~a ~l ~u ()

(* SCS *)
let settings = { Scs.default_settings with verbose = false; eps_abs = 1e-9 }
let t = Scs.setup ~settings ~c ~a ~b ~p ~cone ()
```

### Warm Starting & Updates

Both solvers support updating problem data and warm starting without reconstructing the workspace: A matrix passed to `Osqp.update_matrices` must have the same sparsity pattern as at setup; build it with `Csc.of_triplets`, which keeps explicit zeros.

```ocaml
(* OSQP: update vectors and matrices *)
Osqp.update_vectors t ~q:new_q ~l:new_l ~u:new_u ()
Osqp.update_matrices t ~p:new_p ~a:new_a ()

(* SCS: update b and c vectors, warm start from previous solution *)
Scs.update t ~b:new_b ()
Scs.solve ~warm_start:true ~prev_sol:prev t ()
```

## Architecture

```
lib/
├── cvx/     package cvx: pure OCaml. The DSL, canonicalization, the solver interface
├── osqp/    package cvx-osqp: bindings and safe API (library cvx-osqp.raw), adapter (cvx-osqp)
├── scs/     package cvx-scs: bindings and safe API (library cvx-scs.raw), adapter (cvx-scs)
└── clarabel/ package cvx-clarabel: bindings and adapter (cvx-clarabel)
examples/    runnable problems
test/        one directory per package, plus integration/ for both solvers together
formal/      Lean model of the curvature typing and its checks
```

Matrices are passed in CSC form (`Cvx.Sparse.Csc`), with P as its upper triangle. Dimensions are checked at setup. Solver workspaces are cleaned up by a finaliser when they become unreachable.

OSQP, SCS and Clarabel each contain their own QDLDL. Thus the bindings open each library with `RTLD_LOCAL` and do not link it. You can use all three in one process.

## Building

The solvers are C libraries. Each package opens its library by name when a
program starts, and needs only that library:

- `cvx-osqp`: `libosqp.so`, OSQP 1.0.
- `cvx-scs`: `libscsdir.so`, SCS 3.3 or later. The package refuses an older
  library, because its structs have a different layout.
- `cvx-clarabel`: `libclarabel_c.so`, Clarabel.cpp 0.11 with semidefinite
  support.

Install the libraries from the packages of your system. Or use the script,
which builds them at the versions the bindings expect:

```sh
scripts/install-solvers.sh                  # into /usr/local, with doas or sudo
scripts/install-solvers.sh --prefix DIR scs # one solver, somewhere else
```

The build of Clarabel needs `git` and `cargo`. It compiles its own OpenBLAS
and takes several minutes.

If the loader does not search the prefix, set `LD_LIBRARY_PATH` to its
`lib` directory. Also set `CPATH` to its `include` directory. The tests
that compare the struct layouts with the headers need it.

```sh
opam install ctypes ctypes-foreign alcotest hegel
dune build
dune runtest
```

## License

MIT
