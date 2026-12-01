(* What the solvers give with their default settings, which is what a caller
   gets who sets nothing. The other suites ask for seven to nine digits to
   pin the formulations down; these record how close the defaults land:
   within a thousandth, except where a test says otherwise. *)

open Portfolio

let defaults = [ ("OSQP", Cvx_osqp.solver ()); ("SCS", Cvx_scs.solver ()) ]
let conic = [ ("SCS", Cvx_scs.solver ()) ]

let ok = function
  | Ok x -> x
  | Error e -> Alcotest.failf "unexpected error: %s" (Cvx.error_to_string e)

let solved solver problem = Cvx.solve (Cvx.compile ~solver problem) |> ok
let near = Alcotest.(check (float 1e-3))
let near_arr = Alcotest.(check (array (float 1e-3)))

(* The three assets of examples/portfolio.ml. *)
let mu = [| 0.04; 0.07; 0.10 |]

let sigma =
  Cvx.psd
    [|
      [| 0.0100; 0.0060; 0.0090 |];
      [| 0.0060; 0.0400; 0.0180 |];
      [| 0.0090; 0.0180; 0.0900 |];
    |]

(* Answers from the same problems at tight settings, to six digits. *)
let test_mean_variance () =
  let open Cvx in
  let open Syntax in
  List.iter
    (fun (gamma, expected) ->
      let w = var 3 in
      let problem =
        maximize
          (Return.expected mu w - (nonneg gamma * Risk.variance sigma w))
          ~subject_to:[ Limit.budget w; Limit.long_only w ]
      in
      List.iter
        (fun (name, solver) ->
          let found = Solution.value (solved solver problem) w in
          near_arr (Printf.sprintf "%s, gamma %g" name gamma) expected found;
          near (name ^ ": fully invested") 1. (Array.fold_left ( +. ) 0. found))
        defaults)
    [
      (2., [| 0.595012; 0.249406; 0.155582 |]);
      (8., [| 0.822150; 0.142518; 0.035333 |]);
    ]

let scenarios =
  [|
    [| 0.02; 0.05; 0.12 |];
    [| 0.01; -0.03; -0.10 |];
    [| 0.00; 0.04; 0.08 |];
    [| 0.01; 0.02; -0.02 |];
    [| -0.01; -0.06; -0.15 |];
    [| 0.02; 0.06; 0.20 |];
  |]

(* The measure the solver reports against the same measure of the losses
   its weights give. On this linear program OSQP's defaults are off in the
   third decimal, so it is held to a hundredth: the one case here where a
   thousandth is too much to ask. *)
let test_tail_risk () =
  let open Cvx in
  List.iter
    (fun (name, solver, near_arr) ->
      let w = var 3 in
      let losses = neg (Return.scenarios scenarios w) in
      let sol =
        solved solver
          (minimize
             (Risk.cvar ~level:0.8 losses)
             ~subject_to:
               [
                 Limit.budget w;
                 Limit.long_only w;
                 Limit.return (Return.expected mu w) ~at_least:0.06;
               ])
      in
      near (name ^ ": cvar")
        (Risk.Value.cvar ~level:0.8 (Solution.value sol losses))
        (Solution.objective sol);
      near_arr (name ^ ": weights")
        [| 1. /. 3.; 2. /. 3.; 0. |]
        (Solution.value sol w))
    [
      ("OSQP", Cvx_osqp.solver (), Alcotest.(check (array (float 1e-2))));
      ("SCS", Cvx_scs.solver (), near_arr);
    ];
  List.iter
    (fun (name, solver) ->
      let w = var 3 in
      let losses = neg (Return.scenarios scenarios w) in
      let measure = Risk.evar ~level:0.8 losses in
      let sol =
        solved solver
          (minimize measure.value
             ~subject_to:
               [ measure.subject_to; Limit.budget w; Limit.long_only w ])
      in
      near (name ^ ": evar")
        (Risk.Value.evar ~level:0.8 (Solution.value sol losses))
        (Solution.objective sol))
    conic

(* Sigma = [4 1; 1 2], mu = (0.1, 0.2), risk-free 0.05: (-0.1, 1.1). *)
let test_formulations () =
  let two = Cvx.psd [| [| 4.; 1. |]; [| 1.; 2. |] |] in
  List.iter
    (fun (name, solver) ->
      let f = Formulation.max_sharpe ~risk_free:0.05 ~mu:[| 0.1; 0.2 |] two in
      near_arr (name ^ ": max Sharpe") [| -0.1; 1.1 |]
        (f.weights (solved solver f.problem)))
    defaults;
  (* Uncorrelated with volatilities 1, 2, 4: weights in proportion to
     1, 1/2, 1/4. *)
  let diagonal =
    Cvx.psd [| [| 1.; 0.; 0. |]; [| 0.; 4.; 0. |]; [| 0.; 0.; 16. |] |]
  in
  List.iter
    (fun (name, solver) ->
      let f = Formulation.risk_parity diagonal in
      near_arr (name ^ ": risk parity")
        [| 4. /. 7.; 2. /. 7.; 1. /. 7. |]
        (f.weights (solved solver f.problem)))
    conic

(* Six periods of multi-period trading with costs, each started from where
   the last ended: the holdings after six steps against the same run at
   tight settings. Errors add up along the way, so this is the hard one. *)
let test_trading () =
  let run solver =
    let plan =
      Multi_period.create ~assets:3 ~horizon:4
        ~penalty:(fun ~period:_ ~weights ~trades ->
          let open Cvx.Syntax in
          (Cvx.nonneg 4. * Risk.variance sigma weights)
          + Cost.quadratic ~rate:[| 0.05; 0.05; 0.05 |] trades)
        ()
    in
    let compiled = Cvx.compile ~solver (Multi_period.problem plan) in
    let holdings = ref [| 1.; 0.; 0. |] in
    for step = 0 to 5 do
      let forecasts =
        Array.init 4 (fun ahead ->
            [|
              0.04;
              0.07;
              Float.max 0.04 (0.10 -. (0.015 *. float_of_int (step + ahead)));
            |])
      in
      let sol =
        Cvx.solve compiled
          ~params:(Multi_period.bind plan ~holdings:!holdings ~forecasts)
        |> ok
      in
      holdings := (Multi_period.plan plan sol).(0)
    done;
    !holdings
  in
  let tight =
    run
      (Cvx_osqp.solver
         ~settings:
           {
             Cvx_osqp.default_settings with
             eps_abs = 1e-7;
             eps_rel = 1e-7;
             polishing = true;
             max_iter = 100000;
           }
         ())
  in
  List.iter (fun (name, solver) -> near_arr name tight (run solver)) defaults

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run "Default settings"
    [
      ( "within a thousandth",
        [
          case "risk-adjusted return" test_mean_variance;
          case "tail risk" test_tail_risk;
          case "formulations" test_formulations;
          case "trading period after period" test_trading;
        ] );
    ]
