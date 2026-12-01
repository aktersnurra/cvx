(* Mean-variance problems with closed-form answers, on the real solvers. *)

open Hegel
open Hegel.Generators
open Cvx_test_support
open Gen
open Portfolio

let osqp =
  Cvx_osqp.solver
    ~settings:
      {
        Cvx_osqp.default_settings with
        eps_abs = 1e-9;
        eps_rel = 1e-9;
        polishing = true;
      }
    ()

let scs =
  Cvx_scs.solver
    ~settings:{ Cvx_scs.default_settings with eps_abs = 1e-9; eps_rel = 1e-9 }
    ()

let both = [ ("OSQP", osqp); ("SCS", scs) ]

let ok = function
  | Ok x -> x
  | Error e -> Alcotest.failf "unexpected error: %s" (Cvx.error_to_string e)

let solved solver problem = Cvx.compile ~solver problem |> Cvx.solve |> ok
let close = Alcotest.(check (float 1e-4))
let close_arr = Alcotest.(check (array (float 1e-4)))

(* Two assets, used throughout:

     Sigma = [4 1; 1 2],  det = 7,  inverse = [2 -1; -1 4] / 7,  mu = (0.1, 0.2).

   So inverse * 1 = (1, 3) / 7 and inverse * mu = (0, 0.1). *)
let sigma_entries = [| [| 4.; 1. |]; [| 1.; 2. |] |]
let sigma = Cvx.psd sigma_entries
let mu = [| 0.1; 0.2 |]

(* Minimum variance with a budget: w = inverse * 1 / (1' inverse 1)
   = (1, 3) / 4, with variance 1 / (1' inverse 1) = 7 / 4. *)
let test_minimum_variance () =
  let open Cvx in
  let w = var ~name:"w" 2 in
  let problem =
    minimize (Risk.variance sigma w) ~subject_to:[ Limit.budget w ]
  in
  List.iter
    (fun (name, solver) ->
      let sol = solved solver problem in
      close_arr (name ^ " weights") [| 0.25; 0.75 |] (Solution.value sol w);
      close (name ^ " variance") 1.75 (Solution.objective sol))
    both;
  (* Uncorrelated assets are held in inverse proportion to their variance:
     (1, 1/2, 1/4) / (7/4). *)
  let w = var 3 in
  let diagonal =
    psd [| [| 1.; 0.; 0. |]; [| 0.; 2.; 0. |]; [| 0.; 0.; 4. |] |]
  in
  let problem =
    minimize (Risk.variance diagonal w) ~subject_to:[ Limit.budget w ]
  in
  List.iter
    (fun (name, solver) ->
      close_arr (name ^ " diagonal")
        [| 4. /. 7.; 2. /. 7.; 1. /. 7. |]
        (Solution.value (solved solver problem) w))
    both

(* Maximize mu'w - g w'Sigma w subject to 1'w = 1. Stationarity gives
   w = inverse (mu - l 1) / (2g), and the budget fixes
   l = (1' inverse mu - 2g) / (1' inverse 1) = (0.1 - 2g) * 7 / 4. *)
let mean_variance_weights g =
  let l = (0.1 -. (2. *. g)) *. 7. /. 4. in
  [| (0.0 -. (l /. 7.)) /. (2. *. g); (0.1 -. (3. *. l /. 7.)) /. (2. *. g) |]

let test_mean_variance () =
  let open Cvx in
  let open Syntax in
  let w = var ~name:"w" 2 in
  let problem =
    maximize
      (Return.expected mu w - (nonneg 1. * Risk.variance sigma w))
      ~subject_to:[ Limit.budget w ]
  in
  (* At g = 1: l = -3.325, w = (0.475, 1.525) / 2. *)
  close_arr "the formula at g = 1" [| 0.2375; 0.7625 |]
    (mean_variance_weights 1.);
  List.iter
    (fun (name, solver) ->
      close_arr name [| 0.2375; 0.7625 |]
        (Solution.value (solved solver problem) w))
    both

(* The whole frontier from one compiled problem, with the risk aversion as a
   parameter. *)
let test_frontier () =
  let open Cvx in
  let open Syntax in
  let w = var ~name:"w" 2 in
  let gamma = Nonneg.param "gamma" in
  let problem =
    maximize
      (Return.expected mu w - (gamma * Risk.variance sigma w))
      ~subject_to:[ Limit.budget w ]
  in
  List.iter
    (fun (name, solver) ->
      let compiled = compile ~solver problem in
      List.iter
        (fun g ->
          let sol = solve compiled ~params:[ Nonneg.bind gamma g ] |> ok in
          close_arr
            (Printf.sprintf "%s, gamma = %g" name g)
            (mean_variance_weights g) (Solution.value sol w))
        [ 0.5; 1.; 2.; 5.; 20. ])
    both

(* The forecast as a parameter: the same answers as with it as a constant,
   from one compiled problem. *)
let test_forecast_by_parameter () =
  let open Cvx in
  let open Syntax in
  let w = var 2 and forecast = param "forecast" 2 in
  let problem m =
    maximize
      (m - (nonneg 1. * Risk.variance sigma w))
      ~subject_to:[ Limit.budget w ]
  in
  List.iter
    (fun (name, solver) ->
      let compiled =
        compile ~solver (problem (Return.expected_param forecast w))
      in
      List.iter
        (fun values ->
          let expected =
            Solution.value
              (solved solver (problem (Return.expected values w)))
              w
          in
          let sol = solve compiled ~params:[ bind forecast values ] |> ok in
          close_arr
            (Printf.sprintf "%s, forecast (%g, %g)" name values.(0) values.(1))
            expected (Solution.value sol w))
        [ mu; [| 0.3; -0.1 |]; [| 0.; 0. |] ])
    both

(* Maximizing the return alone, the limits decide the answer. *)
let test_limits () =
  let open Cvx in
  let check ?(mu = mu) name limits expected =
    let w = var ~name:"w" 2 in
    let problem = maximize (Return.expected mu w) ~subject_to:(limits w) in
    List.iter
      (fun (solver_name, solver) ->
        close_arr
          (solver_name ^ ", " ^ name)
          expected
          (Solution.value (solved solver problem) w))
      both
  in
  check "long only"
    (fun w -> [ Limit.budget w; Limit.long_only w ])
    [| 0.; 1. |];
  (* |w0| + |w1| <= 1.5 with w0 + w1 = 1 allows a short of 0.25. *)
  check "leverage"
    (fun w -> [ Limit.budget w; Limit.leverage w 1.5 ])
    [| -0.25; 1.25 |];
  check "dollar neutral"
    (fun w -> [ Limit.dollar_neutral w; Limit.leverage w 1. ])
    [| -0.5; 0.5 |];
  (* With both returns negative, only the equality keeps the sum at zero. *)
  check ~mu:[| -0.2; -0.1 |] "dollar neutral, falling prices"
    (fun w -> [ Limit.dollar_neutral w; Limit.leverage w 1. ])
    [| -0.5; 0.5 |];
  check "bounds"
    (fun w ->
      [
        Limit.budget w; Limit.bounds ~lower:[| 0.; 0. |] ~upper:[| 1.; 0.6 |] w;
      ])
    [| 0.4; 0.6 |];
  check "lower bound"
    (fun w ->
      [
        Limit.budget w; Limit.bounds ~lower:[| 0.3; 0. |] ~upper:[| 1.; 1. |] w;
      ])
    [| 0.3; 0.7 |]

(* An infeasible problem is reported in the words of the limits. A solver's
   proof of infeasibility need not be the shortest one (SCS brings the lower
   bounds into the first case), so only the limits that must appear are
   checked. *)
let test_limit_names () =
  let open Cvx in
  let w = var 2 in
  let conflict name limits expected =
    List.iter
      (fun (solver_name, solver) ->
        match
          compile ~solver (minimize (Risk.variance sigma w) ~subject_to:limits)
          |> solve
        with
        | Error (Infeasible names) ->
            List.iter
              (fun limit ->
                Alcotest.(check bool)
                  (Printf.sprintf "%s, %s: %s" solver_name name limit)
                  true (List.mem limit names))
              expected
        | _ -> Alcotest.failf "%s, %s: expected Infeasible" solver_name name)
      both
  in
  conflict "budget against upper bounds"
    [
      Limit.budget w; Limit.bounds ~lower:[| -1.; -1. |] ~upper:[| 0.3; 0.3 |] w;
    ]
    [ "budget"; "upper bound" ];
  conflict "budget against lower bounds"
    [ Limit.budget w; Limit.bounds ~lower:[| 0.6; 0.6 |] ~upper:[| 2.; 2. |] w ]
    [ "budget"; "lower bound" ];
  conflict "budget against dollar neutral"
    [ Limit.budget w; Limit.dollar_neutral w ]
    [ "budget"; "dollar neutral" ];
  conflict "budget against leverage"
    [ Limit.budget w; Limit.leverage w 0.5 ]
    [ "budget"; "leverage" ];
  conflict "long only against dollar neutral and a floor"
    [
      Limit.long_only w;
      Limit.dollar_neutral w;
      Constraint.named "floor" (ge (index w 0) (const 1.));
    ]
    [ "long only"; "dollar neutral"; "floor" ]

(* The least volatile portfolio is the least variable one. *)
let test_volatility () =
  let open Cvx in
  let w = var 2 in
  let sol =
    solved scs
      (minimize (Risk.volatility sigma w) ~subject_to:[ Limit.budget w ])
  in
  close_arr "weights" [| 0.25; 0.75 |] (Solution.value sol w);
  close "volatility" (Float.sqrt 1.75) (Solution.objective sol);
  (* A risk-free world has no volatility. *)
  let nothing = psd [| [| 0.; 0. |]; [| 0.; 0. |] |] in
  close "zero covariance" 0.
    (evaluate (Risk.volatility nothing (vec [| 1.; 2. |]))).(0)

let quadratic m w =
  let total = ref 0. in
  Array.iteri
    (fun i row ->
      Array.iteri (fun j v -> total := !total +. (w.(i) *. v *. w.(j))) row)
    m;
  !total

let near a b = Float.abs (a -. b) <= 1e-9 *. (1. +. Float.abs a +. Float.abs b)
let entries = floats ~min_value:(-10.) ~max_value:10. ()

let vector tc label ~elements n =
  draw tc ~label (lists elements ~min_size:n ~max_size:n ()) |> Array.of_list

let variance_is_the_quadratic_form tc =
  let m = positive_definite tc in
  let w = vector tc "w" ~elements:entries (Array.length m) in
  let expected = quadratic m w in
  let s = Cvx.psd m and w' = Cvx.vec w in
  require tc ~msg:"variance"
    (near expected (Cvx.evaluate (Risk.variance s w')).(0));
  let volatility = (Cvx.evaluate (Risk.volatility s w')).(0) in
  require tc ~msg:"volatility squared"
    (near expected (volatility *. volatility))

(* w'(F Omega F' + D)w, with the n x n matrix assembled here and never by the
   library. *)
let factor_variance_is_the_assembled_variance tc =
  let omega = positive_definite tc in
  let k = Array.length omega in
  let n = dimension tc "assets" in
  let loadings =
    matrix ~label:"loadings" tc ~elements:entries ~nrows:n ~ncols:k
  in
  let specific =
    vector tc "specific" ~elements:(floats ~min_value:0. ~max_value:10. ()) n
  in
  let w = vector tc "w" ~elements:entries n in
  let assembled =
    Array.init n (fun i ->
        Array.init n (fun j ->
            let total = ref (if i = j then specific.(i) else 0.) in
            for a = 0 to k - 1 do
              for b = 0 to k - 1 do
                total :=
                  !total
                  +. (loadings.(i).(a) *. omega.(a).(b) *. loadings.(j).(b))
              done
            done;
            !total))
  in
  let value =
    Cvx.evaluate
      (Risk.factor_variance ~loadings ~factor_cov:(Cvx.psd omega) ~specific
         (Cvx.vec w))
  in
  require tc ~msg:"factor variance" (near (quadratic assembled w) value.(0))

(* Three assets on one factor:

     loadings (1, 1, 2), factor variance 1, specific (1, 2, 1)
     Sigma = [2 1 2; 1 3 2; 2 2 5].

   The program must stay a QP whose P has an entry per factor and per asset,
   not per pair of assets. *)
let test_factor_model () =
  let open Cvx in
  let loadings = [| [| 1. |]; [| 1. |]; [| 2. |] |] in
  let risk w =
    Risk.factor_variance ~loadings ~factor_cov:(psd [| [| 1. |] |])
      ~specific:[| 1.; 2.; 1. |] w
  in
  let assembled =
    psd [| [| 2.; 1.; 2. |]; [| 1.; 3.; 2. |]; [| 2.; 2.; 5. |] |]
  in
  let w = var 3 in
  let limits = [ Limit.budget w; Limit.long_only w ] in
  let problem = minimize (risk w) ~subject_to:limits in
  let reference =
    solved osqp (minimize (Risk.variance assembled w) ~subject_to:limits)
  in
  List.iter
    (fun (name, solver) ->
      let sol = solved solver problem in
      close_arr (name ^ " weights")
        (Solution.value reference w)
        (Solution.value sol w);
      close (name ^ " variance")
        (Solution.objective reference)
        (Solution.objective sol))
    both;
  let program = Compiled.program (compile ~solver:osqp problem) in
  Alcotest.(check bool) "a QP" true (Cone_program.is_qp program);
  Alcotest.(check int) "entries of P" 4 (Sparse.Csc.nnz program.p)

(* Rejected by the function itself, not by something it calls. *)
let raises f =
  let prefix = "Risk.factor_variance" in
  match f () with
  | _ -> false
  | exception Invalid_argument msg ->
      String.length msg >= String.length prefix
      && String.sub msg 0 (String.length prefix) = prefix

let test_factor_model_inputs () =
  let open Cvx in
  let w = var 2 in
  let build ?(loadings = [| [| 1. |]; [| 2. |] |]) ?(specific = [| 1.; 1. |]) ()
      =
    Risk.factor_variance ~loadings ~factor_cov:(psd [| [| 1. |] |]) ~specific w
  in
  Alcotest.(check bool) "valid" false (raises (fun () -> build ()));
  Alcotest.(check bool)
    "a loading row per asset" true
    (raises (fun () -> build ~loadings:[| [| 1. |] |] ()));
  Alcotest.(check bool)
    "a loading per factor" true
    (raises (fun () -> build ~loadings:[| [| 1.; 1. |]; [| 2.; 2. |] |] ()));
  Alcotest.(check bool)
    "a specific variance per asset" true
    (raises (fun () -> build ~specific:[| 1. |] ()));
  Alcotest.(check bool)
    "negative specific variance" true
    (raises (fun () -> build ~specific:[| 1.; -1. |] ()));
  Alcotest.(check bool)
    "specific variance not finite" true
    (raises (fun () -> build ~specific:[| 1.; Float.nan |] ()));
  Alcotest.(check bool)
    "infinite specific variance" true
    (raises (fun () -> build ~specific:[| 1.; Float.infinity |] ()))

(* A covariance that changes between solves, with no matrix parameter: the
   rows of a square root L' are parameter vectors, and the variance is the
   sum of the squared products with w. *)
(* Exposures as an expression, for a penalty where a limit would be too
   strict. With loadings [1 2; 3 4], a row per asset, the exposures of
   (2, 1) are (5, 8), and no other weights have them. *)
let test_exposures () =
  let open Cvx in
  let loadings = [| [| 1.; 2. |]; [| 3.; 4. |] |] in
  let w = var 2 in
  let problem =
    minimize (sum_squares (sub (exposures ~loadings w) (vec [| 5.; 8. |])))
  in
  List.iter
    (fun (name, solver) ->
      let sol = solved solver problem in
      close_arr name [| 2.; 1. |] (Solution.value sol w);
      close_arr (name ^ " exposures") [| 5.; 8. |]
        (Solution.value sol (exposures ~loadings w)))
    both;
  Alcotest.(check bool)
    "a row of loadings per asset" true
    (match exposures ~loadings:[| [| 1. |] |] w with
    | _ -> false
    | exception Invalid_argument _ -> true)

let test_covariance_by_parameter () =
  let open Cvx in
  let w = var 2 in
  let rows = [ param "l0" 2; param "l1" 2 ] in
  let variance =
    sum_squares (concat (List.map (fun l -> dot_param l w) rows))
  in
  let problem = minimize variance ~subject_to:[ Limit.budget w ] in
  List.iter
    (fun (name, solver) ->
      let compiled = compile ~solver problem in
      let weights root =
        let sol = solve compiled ~params:(List.map2 bind rows root) |> ok in
        Solution.value sol w
      in
      (* Sigma = L L' with L = [2 0; 1/2 sqrt(7)/2]. *)
      close_arr (name ^ ", first") [| 0.25; 0.75 |]
        (weights [ [| 2.; 0.5 |]; [| 0.; Float.sqrt 1.75 |] ]);
      (* Sigma = diag (1, 2): weights (2, 1) / 3. *)
      close_arr (name ^ ", second")
        [| 2. /. 3.; 1. /. 3. |]
        (weights [ [| 1.; 0. |]; [| 0.; Float.sqrt 2. |] ]))
    both

(* The same through Risk.Covariance: one compiled problem, a covariance
   matrix per solve. *)
let test_covariance_parameter () =
  let open Cvx in
  let w = var 2 in
  let covariance = Risk.Covariance.create 2 in
  let problem =
    minimize
      (Risk.Covariance.variance covariance w)
      ~subject_to:[ Limit.budget w ]
  in
  List.iter
    (fun (name, solver) ->
      let compiled = compile ~solver problem in
      let weights sigma =
        let sol =
          solve compiled ~params:(Risk.Covariance.bind covariance sigma) |> ok
        in
        Solution.value sol w
      in
      close_arr (name ^ ", first") [| 0.25; 0.75 |] (weights sigma);
      close_arr (name ^ ", diagonal")
        [| 2. /. 3.; 1. /. 3. |]
        (weights (psd [| [| 1.; 0. |]; [| 0.; 2. |] |]));
      (* A factor model has more rows in its square root than assets:
         11' + I = [2 1; 1 2]. *)
      close_arr (name ^ ", factor model") [| 0.5; 0.5 |]
        (weights (Psd.of_factor ~diag:[| 1.; 1. |] [| [| 1.; 1. |] |]));
      close_arr (name ^ ", the first again") [| 0.25; 0.75 |] (weights sigma))
    both;
  Alcotest.(check bool)
    "a covariance of another size" true
    (match Risk.Covariance.bind covariance (psd [| [| 1. |] |]) with
    | _ -> false
    | exception Invalid_argument _ -> true)

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run "Portfolio"
    [
      ( "mean-variance",
        [
          case "minimum variance" test_minimum_variance;
          case "risk-adjusted return" test_mean_variance;
          case "frontier by parameter" test_frontier;
          case "forecast by parameter" test_forecast_by_parameter;
          case "volatility" test_volatility;
          case "covariance by parameter" test_covariance_by_parameter;
          case "exposures" test_exposures;
          case "covariance parameter" test_covariance_parameter;
        ] );
      ( "risk",
        [
          case "variance is the quadratic form"
            (property variance_is_the_quadratic_form);
          case "factor variance is the assembled variance"
            (property factor_variance_is_the_assembled_variance);
          case "factor model" test_factor_model;
          case "factor model inputs" test_factor_model_inputs;
        ] );
      ( "limits",
        [
          case "decide the answer" test_limits;
          case "named in an infeasible problem" test_limit_names;
        ] );
    ]
