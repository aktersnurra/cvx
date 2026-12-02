(* The problems that need a change of variables, and the remaining return
   terms, against closed forms. *)

open Hegel
open Hegel.Generators
open Cvx_test_support
open Gen
open Portfolio

(* See test_trading.ml for the OSQP settings. *)
let osqp =
  Cvx_osqp.solver
    ~settings:
      { Cvx_osqp.default_settings with
        eps_abs = 1e-7
      ; eps_rel = 1e-7
      ; polishing = true
      ; max_iter = 100000
      }
    ()
;;

let scs =
  Cvx_scs.solver
    ~settings:{ Cvx_scs.default_settings with eps_abs = 1e-9; eps_rel = 1e-9 }
    ()
;;

let both = [ "OSQP", osqp; "SCS", scs ]

let ok = function
  | Ok x -> x
  | Error e -> Alcotest.failf "unexpected error: %s" (Cvx.error_to_string e)
;;

let solved solver problem = Cvx.compile ~solver problem |> Cvx.solve |> ok
let close = Alcotest.(check (float 1e-4))
let close_arr = Alcotest.(check (array (float 1e-4)))
let value e = (Cvx.evaluate e).(0)
let value_of = value

(* Sigma = [4 1; 1 2] with inverse [2 -1; -1 4] / 7, and mu = (0.1, 0.2). *)
let sigma = Cvx.psd [| [| 4.; 1. |]; [| 1.; 2. |] |]
let mu = [| 0.1; 0.2 |]
let weights solver (f : Formulation.t) = f.weights (solved solver f.problem)

(* With no limits the best ratio of excess return to volatility is at
   w proportional to inverse (mu - r):
   - r = 0: inverse mu = (0, 0.1), so w = (0, 1);
   - r = 0.05: inverse (0.05, 0.15) = (-0.05, 0.55) / 7, so w = (-0.1, 1.1).
   On the budget line w = (a, 1 - a) the ratio has a single peak, at
   a = -0.1, so a limit that cuts the peak off is met with equality. *)
let test_max_sharpe () =
  let check name ?risk_free ?limits expected =
    List.iter
      (fun (solver_name, solver) ->
         close_arr
           (solver_name ^ ", " ^ name)
           expected
           (weights solver (Formulation.max_sharpe ?risk_free ?limits ~mu sigma)))
      both
  in
  check "no risk-free return" [| 0.; 1. |];
  check "with a risk-free return" ~risk_free:0.05 [| -0.1; 1.1 |];
  check "long only" ~risk_free:0.05 ~limits:[ Long_only ] [| 0.; 1. |];
  check "upper limit" ~risk_free:0.05 ~limits:[ Upper [| 1.; 0.8 |] ] [| 0.2; 0.8 |];
  check "lower limit" ~risk_free:0.05 ~limits:[ Lower [| -0.02; 0. |] ] [| -0.02; 1.02 |];
  (* |a| + |1 - a| <= 1.1 allows a short of 0.05. *)
  check "leverage" ~risk_free:0.05 ~limits:[ Leverage 1.1 ] [| -0.05; 1.05 |];
  check
    "a limit that does not bind"
    ~risk_free:0.05
    ~limits:[ Leverage 2. ]
    [| -0.1; 1.1 |];
  (* The return is 0.2 - 0.1 a, so a floor of 0.22 asks for a <= -0.2. *)
  check "return floor" ~risk_free:0.05 ~limits:[ Return_at_least 0.22 ] [| -0.2; 1.2 |];
  check
    "a return floor that does not bind"
    ~risk_free:0.05
    ~limits:[ Return_at_least 0.2 ]
    [| -0.1; 1.1 |];
  (* One factor, which the first asset alone loads on, then one for the
     second. *)
  check
    "exposure from below"
    ~risk_free:0.05
    ~limits:
      [ Exposure
          { loadings = [| [| 1. |]; [| 0. |] |]; lower = [| 0.1 |]; upper = [| 1. |] }
      ]
    [| 0.1; 0.9 |];
  check
    "exposure from above"
    ~risk_free:0.05
    ~limits:
      [ Exposure
          { loadings = [| [| 0. |]; [| 1. |] |]; lower = [| -10. |]; upper = [| 1.05 |] }
      ]
    [| -0.05; 1.05 |];
  (* a - (1 - a) / 2 = 0 leaves a = 1/3. *)
  check
    "neutral"
    ~risk_free:0.05
    ~limits:
      [ Exposure
          { loadings = [| [| 1. |]; [| -0.5 |] |]; lower = [| 0. |]; upper = [| 0. |] }
      ]
    [| 1. /. 3.; 2. /. 3. |]
;;

(* No portfolio earns more than a risk-free return above every asset's. *)
let test_max_sharpe_without_excess () =
  let f = Formulation.max_sharpe ~risk_free:0.5 ~limits:[ Long_only ] ~mu sigma in
  match Cvx.compile ~solver:scs f.problem |> Cvx.solve with
  | Error (Infeasible _) -> ()
  | _ -> Alcotest.fail "expected Infeasible"
;;

(* With a risk-free return of 0.18, above the 0.175 of the least variable
   portfolio, inverse (mu - r) = (-0.18, 0.16) / 7 sums to less than zero:
   the ratio only grows as the portfolio is leveraged further, and there are
   no weights to report. *)
let test_max_sharpe_unattained () =
  let f = Formulation.max_sharpe ~risk_free:0.18 ~mu sigma in
  List.iter
    (fun (name, solver) ->
       let sol = solved solver f.problem in
       Alcotest.(check bool)
         name
         true
         (match f.weights sol with
          | _ -> false
          | exception Invalid_argument _ -> true))
    both
;;

(* The ratio of the return above a benchmark to the volatility of the
   difference. Any step from the benchmark in the best direction has the
   same ratio, so the ratio is checked and not the weights: against every
   long-only portfolio on a grid of fiftieths. *)
let information_ratio mu3 m b w =
  let d = Array.mapi (fun i wi -> wi -. b.(i)) w in
  let gain = ref 0.
  and variance = ref 0. in
  Array.iteri
    (fun i di ->
       gain := !gain +. (mu3.(i) *. di);
       Array.iteri (fun j dj -> variance := !variance +. (di *. m.(i).(j) *. dj)) d)
    d;
  !gain /. Float.sqrt !variance
;;

let test_max_information_ratio () =
  let mu3 = [| 0.05; 0.08; 0.12 |] in
  let m = [| [| 0.01; 0.002; 0. |]; [| 0.002; 0.04; 0.01 |]; [| 0.; 0.01; 0.09 |] |] in
  let best_on_grid b =
    let best = ref Float.neg_infinity in
    for i = 0 to 50 do
      for j = 0 to 50 - i do
        let w =
          [| float_of_int i /. 50.
           ; float_of_int j /. 50.
           ; float_of_int (50 - i - j) /. 50.
          |]
        in
        if w <> b then best := Float.max !best (information_ratio mu3 m b w)
      done
    done;
    !best
  in
  List.iter
    (fun (case, b) ->
       let f =
         Formulation.max_information_ratio
           ~limits:[ Long_only ]
           ~mu:mu3
           ~benchmark:b
           (Cvx.psd m)
       in
       List.iter
         (fun (name, solver) ->
            let name = name ^ ", " ^ case in
            let w = weights solver f in
            close (name ^ ": fully invested") 1. (Array.fold_left ( +. ) 0. w);
            Alcotest.(check bool)
              (name ^ ": long only")
              true
              (Array.for_all (fun v -> v >= -1e-6) w);
            let ratio = information_ratio mu3 m b w
            and grid = best_on_grid b in
            Alcotest.(check bool)
              (Printf.sprintf "%s: ratio %g against %g on the grid" name ratio grid)
              true
              (ratio >= grid -. 1e-6 && ratio <= (1.02 *. grid) +. 1e-6))
         both)
    [ (* Inside the simplex every direction is open; on its edge the best
         one may not be. *)
      "benchmark inside", [| 0.4; 0.4; 0.2 |]
    ; "benchmark on the edge", [| 0.; 0.5; 0.5 |]
    ; "benchmark at a corner", [| 1.; 0.; 0. |]
    ]
;;

(* At a solver's usual accuracy the scale is small and not zero. It is
   still no scale to divide by. *)
let test_max_sharpe_unattained_at_default_accuracy () =
  let f = Formulation.max_sharpe ~risk_free:0.18 ~mu sigma in
  List.iter
    (fun (name, solver) ->
       let sol = solved solver f.problem in
       Alcotest.(check bool)
         name
         true
         (match f.weights sol with
          | _ -> false
          | exception Invalid_argument _ -> true))
    [ "OSQP", Cvx_osqp.solver (); "SCS", Cvx_scs.solver () ]
;;

(* A benchmark that holds only the asset with the highest return cannot be
   beaten without going short. *)
let test_information_ratio_without_excess () =
  let f =
    Formulation.max_information_ratio
      ~limits:[ Long_only ]
      ~mu
      ~benchmark:[| 0.; 1. |]
      sigma
  in
  match Cvx.compile ~solver:scs f.problem |> Cvx.solve with
  | Error (Infeasible _) -> ()
  | _ -> Alcotest.fail "expected Infeasible"
;;

let risk_contributions m w =
  Array.mapi
    (fun i wi ->
       let marginal = ref 0. in
       Array.iteri (fun j wj -> marginal := !marginal +. (m.(i).(j) *. wj)) w;
       wi *. !marginal)
    w
;;

(* Each asset is to carry its budgeted share of the variance:
   w_i (Sigma w)_i = b_i w'Sigma w. Uncorrelated, that is w_i proportional to
   sqrt b_i / sigma_i. *)
let test_risk_parity () =
  let diagonal = Cvx.psd [| [| 1.; 0.; 0. |]; [| 0.; 4.; 0. |]; [| 0.; 0.; 16. |] |] in
  (* Volatilities 1, 2, 4: weights (1, 1/2, 1/4) / (7/4). *)
  close_arr
    "equal shares, uncorrelated"
    [| 4. /. 7.; 2. /. 7.; 1. /. 7. |]
    (weights scs (Formulation.risk_parity diagonal));
  (* Unit volatilities and shares (3/4, 1/4): (sqrt 3, 1) / (sqrt 3 + 1). *)
  let unit = Cvx.psd [| [| 1.; 0. |]; [| 0.; 1. |] |] in
  let root = Float.sqrt 3. in
  close_arr
    "unequal shares"
    [| root /. (root +. 1.); 1. /. (root +. 1.) |]
    (weights scs (Formulation.risk_parity ~budgets:[| 0.75; 0.25 |] unit));
  (* Only the proportions of the budgets matter. *)
  close_arr
    "budgets that do not sum to one"
    [| root /. (root +. 1.); 1. /. (root +. 1.) |]
    (weights scs (Formulation.risk_parity ~budgets:[| 6.; 2. |] unit));
  (* Correlated: checked by the property itself. *)
  let m = [| [| 4.; 1. |]; [| 1.; 2. |] |] in
  let w = weights scs (Formulation.risk_parity sigma) in
  close "the weights sum to one" 1. (w.(0) +. w.(1));
  let shares = risk_contributions m w in
  close "equal contributions" shares.(0) shares.(1);
  let w = weights scs (Formulation.risk_parity ~budgets:[| 0.2; 0.8 |] sigma) in
  let shares = risk_contributions m w in
  close "contributions in proportion" (4. *. shares.(0)) shares.(1)
;;

let risk_parity_shares_the_risk tc =
  let m = positive_definite tc in
  let n = Array.length m in
  assume tc (n <= 6);
  let raw =
    draw
      tc
      ~label:"budgets"
      (lists (floats ~min_value:0.1 ~max_value:1. ()) ~min_size:n ~max_size:n ())
    |> Array.of_list
  in
  let sum = Array.fold_left ( +. ) 0. raw in
  let budgets = Array.map (fun b -> b /. sum) raw in
  let loose =
    Cvx_scs.solver
      ~settings:{ Cvx_scs.default_settings with eps_abs = 1e-7; eps_rel = 1e-7 }
      ()
  in
  let f = Formulation.risk_parity ~budgets (Cvx.psd m) in
  match Cvx.solve (Cvx.compile ~solver:loose f.problem) with
  | Error e -> require tc ~msg:("solve failed: " ^ Cvx.error_to_string e) false
  | Ok sol ->
    let w = f.weights sol in
    let shares = risk_contributions m w in
    let variance = Array.fold_left ( +. ) 0. shares in
    Array.iteri
      (fun i share ->
         require
           tc
           ~msg:
             (Printf.sprintf
                "asset %d carries %g of %g"
                i
                (share /. variance)
                budgets.(i))
           (Float.abs ((share /. variance) -. budgets.(i)) <= 1e-3))
      shares
;;

(* A bet that doubles the stake three times in five and loses it otherwise,
   next to cash. The growth rate 0.6 log (1 + f) + 0.4 log (1 - f) is largest
   at f = p - q / b = 0.6 - 0.4 = 0.2. *)
let test_log_growth () =
  let open Cvx in
  let outcomes =
    [| [| 1.; 0. |]; [| 1.; 0. |]; [| 1.; 0. |]; [| -1.; 0. |]; [| -1.; 0. |] |]
  in
  let w = var 2 in
  let sol =
    solved
      scs
      (maximize
         (Return.log_growth outcomes w)
         ~subject_to:[ Limit.budget w; Limit.long_only w ])
  in
  close_arr "the Kelly fraction" [| 0.2; 0.8 |] (Solution.value sol w);
  close
    "growth rate"
    ((0.6 *. Float.log 1.2) +. (0.4 *. Float.log 0.8))
    (Solution.objective sol);
  close
    "at given weights"
    ((0.6 *. Float.log 1.5) +. (0.4 *. Float.log 0.5))
    (value (Return.log_growth outcomes (vec [| 0.5; 0.5 |])))
;;

(* Two regimes for three assets: a calm one four days in five, and one where
   the first two assets fall together. *)
let regimes : Return.component list =
  [ { probability = 0.8
    ; mean = [| 0.010; 0.006; 0.002 |]
    ; covariance =
        Cvx.psd
          [| [| 0.0040; 0.0012; 0.0000 |]
           ; [| 0.0012; 0.0025; 0.0002 |]
           ; [| 0.0000; 0.0002; 0.0004 |]
          |]
    }
  ; { probability = 0.2
    ; mean = [| -0.060; -0.020; 0.004 |]
    ; covariance =
        Cvx.psd
          [| [| 0.0250; 0.0120; -0.0010 |]
           ; [| 0.0120; 0.0160; -0.0004 |]
           ; [| -0.0010; -0.0004; 0.0009 |]
          |]
    }
  ]
;;

(* -(1 / gamma) log of the mean of exp (-gamma R) over the mixture, written
   out: in each regime the return of the weights is normal. *)
let certain ~risk_aversion:g (components : Return.component list) w =
  let total =
    List.fold_left
      (fun acc (c : Return.component) ->
         let m = Array.fold_left ( +. ) 0. (Array.mapi (fun i x -> x *. w.(i)) c.mean) in
         let s = Cvx.Psd.to_matrix c.covariance in
         let v = ref 0. in
         Array.iteri
           (fun i row -> Array.iteri (fun j x -> v := !v +. (w.(i) *. x *. w.(j))) row)
           s;
         acc +. (c.probability *. Float.exp ((-.g *. m) +. (g *. g /. 2. *. !v))))
      0.
      components
  in
  -.Float.log total /. g
;;

(* The expected numbers are from the CVXPY code in section 3.2 of Luxenberg
   and Boyd (2023), with Clarabel at a tolerance of 1e-12: their objective
   K, and here -K / gamma. *)
let test_certainty_equivalent () =
  let open Cvx in
  let best ~risk_aversion limits =
    let w = var 3 in
    let sol =
      solved
        scs
        (maximize
           (Return.certainty_equivalent ~risk_aversion regimes w)
           ~subject_to:(Limit.budget w :: limits w))
    in
    Solution.objective sol, Solution.value sol w
  in
  let close9 = Alcotest.(check (float 1e-9)) in
  let value, w = best ~risk_aversion:10. (fun w -> [ Limit.long_only w ]) in
  close9 "long only" (-4.068323823157e-05) value;
  close_arr "long only, weights" [| 0.; 0.04592897987645; 0.9540710201229 |] w;
  close9 "long only, written out" (certain ~risk_aversion:10. regimes w) value;
  let value, w = best ~risk_aversion:10. (fun w -> [ Limit.leverage w 1.6 ]) in
  close9 "long and short" (-2.634860862599e-05) value;
  close_arr
    "long and short, weights"
    [| -0.02090081246081; 0.06158462813959; 0.9593161843212 |]
    w;
  let value, w = best ~risk_aversion:40. (fun w -> [ Limit.long_only w ]) in
  close9 "more averse" (-7.169908841848e-03) value;
  close_arr
    "more averse, weights"
    [| 0.03106080809812; 0.03916731738383; 0.9297718745162 |]
    w;
  (* At given weights. *)
  let held = [| 0.5; 0.3; 0.2 |] in
  Alcotest.(check (float 1e-12))
    "at given weights"
    (certain ~risk_aversion:10. regimes held)
    (value_of (Return.certainty_equivalent ~risk_aversion:10. regimes (vec held)))
;;

(* One regime is the mean less half the risk aversion times the variance, and
   a regime cut in two is the regime. *)
let test_certainty_equivalent_of_one () =
  let open Cvx in
  let calm = List.hd regimes in
  let one = [ { calm with probability = 1. } ]
  and halves = [ { calm with probability = 0.5 }; { calm with probability = 0.5 } ] in
  let held = [| 0.5; 0.3; 0.2 |] in
  let mean_variance =
    let open Syntax in
    value_of
      (Return.expected calm.mean (vec held)
       - (nonneg 5. * Risk.variance calm.covariance (vec held)))
  in
  let at components =
    value_of (Return.certainty_equivalent ~risk_aversion:10. components (vec held))
  in
  Alcotest.(check (float 1e-12)) "one regime" mean_variance (at one);
  Alcotest.(check (float 1e-12)) "the same regime twice" mean_variance (at halves)
;;

(* The forecast of asset 1 is uncertain: its worst case is 0.2 less the
   radius. Asset 0 is certain at 0.1. Along the budget line the worst-case
   return is 0.1 + (0.1 - radius) w1, so the radius decides which asset is
   held. *)
let test_worst_case_expected () =
  let open Cvx in
  let shape = psd [| [| 0.; 0. |]; [| 0.; 1. |] |] in
  let check name radius expected =
    let w = var 2 in
    let sol =
      solved
        scs
        (maximize
           (Return.worst_case_expected mu ~radius ~shape w)
           ~subject_to:[ Limit.budget w; Limit.long_only w ])
    in
    close_arr name expected (Solution.value sol w)
  in
  check "a small radius" 0.05 [| 0.; 1. |];
  check "a large radius" 0.2 [| 1.; 0. |];
  (* 0.1 * 0.5 + 0.2 * 0.5 - 0.05 * 0.5 *)
  close
    "at given weights"
    0.125
    (value (Return.worst_case_expected mu ~radius:0.05 ~shape (vec [| 0.5; 0.5 |])))
;;

(* A benchmark that is itself a portfolio, (0.3, 0.7), is tracked exactly by
   those weights, which are the only ones: the three periods tell the two
   assets apart. *)
let test_tracking_scenarios () =
  let open Cvx in
  let returns = [| [| 0.1; 0. |]; [| -0.2; 0.05 |]; [| 0.3; 0.1 |] |] in
  let benchmark = Array.map (fun r -> (0.3 *. r.(0)) +. (0.7 *. r.(1))) returns in
  let w = var 2 in
  let problem =
    minimize
      (Risk.empirical_tracking_error returns ~benchmark w)
      ~subject_to:[ Limit.budget w ]
  in
  List.iter
    (fun (name, solver) ->
       let sol = solved solver problem in
       close_arr name [| 0.3; 0.7 |] (Solution.value sol w);
       close (name ^ " error") 0. (Solution.objective sol))
    both;
  (* Against a benchmark of zero, (1, 0) misses by the first column:
     (0.01 + 0.04 + 0.09) / 3. *)
  close
    "at given weights"
    (0.14 /. 3.)
    (value
       (Risk.empirical_tracking_error
          returns
          ~benchmark:[| 0.; 0.; 0. |]
          (vec [| 1.; 0. |])))
;;

(* A miss counts squared up to the threshold M, and M (2 |miss| - M) beyond
   it. One asset that returns 1 each period against a benchmark of
   (1, 1, 10): squared, the best holding is the mean, 4. With M = 1 the
   outlier pulls with a constant force and 2 (1 - w)^2 + 2 (10 - w) - 1 is
   least at w = 1.5, where it is 16.5. *)
let test_huber_tracking () =
  let open Cvx in
  let returns = [| [| 1. |]; [| 1. |]; [| 1. |] |] in
  let benchmark = [| 1.; 1.; 10. |] in
  let w = var 1 in
  let least threshold =
    List.map
      (fun (name, solver) ->
         let sol =
           solved
             solver
             (minimize (Risk.huber_tracking_error returns ~benchmark ~threshold w))
         in
         name, (Solution.value sol w).(0), Solution.objective sol)
      both
  in
  List.iter
    (fun (name, holding, error) ->
       close (name ^ ", holding") 1.5 holding;
       close (name ^ ", error") 5.5 error)
    (least 1.);
  List.iter
    (fun (name, holding, error) ->
       close (name ^ ", holding with no miss beyond the threshold") 4. holding;
       close (name ^ ", then the squared error") 18. error)
    (least 10.)
;;

let raises f =
  match f () with
  | _ -> false
  | exception Invalid_argument _ -> true
;;

let test_inputs () =
  let rejected name f = Alcotest.(check bool) name true (raises f) in
  rejected "a budget per asset" (fun () ->
    Formulation.risk_parity ~budgets:[| 1. |] sigma);
  rejected "a budget of zero" (fun () ->
    Formulation.risk_parity ~budgets:[| 1.; 0. |] sigma);
  rejected "a return per asset" (fun () -> Formulation.max_sharpe ~mu:[| 0.1 |] sigma);
  let w = Cvx.var 3 in
  let equivalent ?(risk_aversion = 10.) components () =
    Return.certainty_equivalent ~risk_aversion components w
  in
  let calm = List.hd regimes in
  rejected "no risk aversion" (equivalent ~risk_aversion:0. regimes);
  rejected "no regime" (equivalent []);
  rejected "probabilities that do not sum to one" (equivalent [ calm ]);
  rejected
    "a regime of no probability"
    (equivalent [ { calm with probability = 1. }; { calm with probability = 0. } ]);
  rejected
    "a mean per asset"
    (equivalent [ { calm with probability = 1.; mean = [| 0.1 |] } ]);
  rejected
    "a covariance of another size"
    (equivalent [ { calm with probability = 1.; covariance = sigma } ]);
  rejected "an exposure limit per factor" (fun () ->
    Formulation.max_sharpe
      ~limits:
        [ Exposure
            { loadings = [| [| 1. |]; [| 0. |] |]
            ; lower = [| 0.; 0. |]
            ; upper = [| 1. |]
            }
        ]
      ~mu
      sigma);
  rejected "loadings per asset" (fun () ->
    Formulation.max_sharpe
      ~limits:
        [ Exposure { loadings = [| [| 1. |] |]; lower = [| 0. |]; upper = [| 1. |] } ]
      ~mu
      sigma);
  rejected "a limit per asset" (fun () ->
    Formulation.max_sharpe ~limits:[ Upper [| 1. |] ] ~mu sigma);
  rejected "negative radius" (fun () ->
    Return.worst_case_expected mu ~radius:(-1.) ~shape:sigma (Cvx.var 2));
  rejected "a benchmark weight per asset" (fun () ->
    Formulation.max_information_ratio ~limits:[ Long_only ] ~mu ~benchmark:[| 1. |] sigma);
  (* With nothing to bound the weights, any multiple of the best step from
     the benchmark is as good as another. *)
  rejected "an information ratio with no limits" (fun () ->
    Formulation.max_information_ratio ~limits:[] ~mu ~benchmark:[| 0.5; 0.5 |] sigma);
  rejected "an information ratio with no limit on the weights" (fun () ->
    Formulation.max_information_ratio
      ~limits:[ Return_at_least 0.1 ]
      ~mu
      ~benchmark:[| 0.5; 0.5 |]
      sigma);
  rejected "a Huber threshold of zero" (fun () ->
    Risk.huber_tracking_error [| mu; mu |] ~benchmark:mu ~threshold:0. (Cvx.var 2));
  rejected "a Huber benchmark return per period" (fun () ->
    Risk.huber_tracking_error [| mu; mu |] ~benchmark:[| 0. |] ~threshold:1. (Cvx.var 2));
  rejected "a benchmark return per period" (fun () ->
    Risk.empirical_tracking_error [| mu; mu |] ~benchmark:[| 0. |] (Cvx.var 2))
;;

let () =
  let case name f = Alcotest.test_case name `Quick f in
  let few f () = run_hegel_test ~settings:(Hegel.Settings.create ~test_cases:30 ()) f in
  Alcotest.run
    "Formulations"
    [ ( "max Sharpe"
      , [ case "closed forms" test_max_sharpe
        ; case "no excess return" test_max_sharpe_without_excess
        ; case "no best ratio" test_max_sharpe_unattained
        ; case
            "no best ratio, at default accuracy"
            test_max_sharpe_unattained_at_default_accuracy
        ; case "information ratio" test_max_information_ratio
        ; case "no return above the benchmark" test_information_ratio_without_excess
        ] )
    ; ( "risk parity"
      , [ case "closed forms" test_risk_parity
        ; case "shares the risk" (few risk_parity_shares_the_risk)
        ] )
    ; ( "terms"
      , [ case "log growth" test_log_growth
        ; case "certainty equivalent" test_certainty_equivalent
        ; case "certainty equivalent of one regime" test_certainty_equivalent_of_one
        ; case "worst-case expected return" test_worst_case_expected
        ; case "tracking on scenarios" test_tracking_scenarios
        ; case "Huber tracking" test_huber_tracking
        ] )
    ; "inputs", [ case "rejected" test_inputs ]
    ]
;;
