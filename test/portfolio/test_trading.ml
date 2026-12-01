(* Costs and the limits on trades and exposures, with answers worked by
   hand. *)

open Hegel
open Hegel.Generators
open Cvx_test_support
open Gen
open Portfolio

(* OSQP needs many iterations on the small, degenerate linear programs here.
   When the solution is exactly zero it does not reach a tight tolerance at
   all (its step-size rule divides by the size of the solution), so the cases
   with nothing traded are given to SCS alone. *)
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
let conic = [ "SCS", scs ]

let ok = function
  | Ok x -> x
  | Error e -> Alcotest.failf "unexpected error: %s" (Cvx.error_to_string e)
;;

let solved solver problem = Cvx.compile ~solver problem |> Cvx.solve |> ok
let close = Alcotest.(check (float 1e-4))
let close_arr = Alcotest.(check (array (float 1e-4)))
let value e = (Cvx.evaluate e).(0)

(* One asset, a forecast return m on the trade z, and a cost. *)
let best_trade solvers name ~forecast cost expected =
  let open Cvx in
  let open Syntax in
  let z = var ~name:"z" 1 in
  let problem = maximize ((forecast *. z) - cost z) ~subject_to:[ z <=. 1.; z >=. -1. ] in
  List.iter
    (fun (solver_name, solver) ->
       close
         (solver_name ^ ", " ^ name)
         expected
         (Solution.value (solved solver problem) z).(0))
    solvers
;;

(* Maximize m z - a|z| - c z²: nothing is traded while |m| <= a, and beyond
   that z = sign(m) (|m| - a) / 2c. Here a = 0.01 and c = 0.5. *)
let test_spread_and_quadratic () =
  let cost z =
    Cvx.add (Cost.linear ~rate:[| 0.01 |] z) (Cost.quadratic ~rate:[| 0.5 |] z)
  in
  best_trade both "buy" ~forecast:0.05 cost 0.04;
  best_trade both "sell" ~forecast:(-0.05) cost (-0.04);
  best_trade conic "inside the spread" ~forecast:0.005 cost 0.;
  best_trade conic "at the spread" ~forecast:0.01 cost 0.
;;

(* Maximize m z - k|z|^(3/2): m = (3/2) k sqrt z, so z = (m / 1.5k)². With
   volatility 0.2 and volume 4, k = 0.2 / 2 = 0.1, and m = 0.03 gives
   z = 0.2² = 0.04. With coefficient 2, k = 0.2 and z = 0.01. *)
let test_market_impact () =
  let impact ?coefficient z =
    Cost.market_impact ?coefficient ~sigma:[| 0.2 |] ~volume:[| 4. |] z
  in
  best_trade conic "buy" ~forecast:0.03 (fun z -> impact z) 0.04;
  best_trade conic "sell" ~forecast:(-0.03) (fun z -> impact z) (-0.04);
  best_trade
    conic
    "twice the impact"
    ~forecast:0.03
    (fun z -> impact ~coefficient:2. z)
    0.01
;;

(* A position w in [-1, 1] with forecast -0.02 wants to be short. Short, the
   objective is (-0.02 + s) w: worth it for a fee s below 0.02 only. *)
let test_borrow () =
  best_trade both "cheap to borrow" ~forecast:(-0.02) (Cost.borrow ~rate:[| 0.01 |]) (-1.);
  best_trade conic "dear to borrow" ~forecast:(-0.02) (Cost.borrow ~rate:[| 0.03 |]) 0.;
  best_trade both "long pays nothing" ~forecast:0.02 (Cost.borrow ~rate:[| 0.03 |]) 1.
;;

let near a b = Float.abs (a -. b) <= 1e-9 *. (1. +. Float.abs a +. Float.abs b)

let vector tc label ~elements n =
  draw tc ~label (lists elements ~min_size:n ~max_size:n ()) |> Array.of_list
;;

let total f n =
  let sum = ref 0. in
  for i = 0 to n - 1 do
    sum := !sum +. f i
  done;
  !sum
;;

let costs_are_their_formulas tc =
  let n = dimension tc "assets" in
  let z = vector tc "z" ~elements:(floats ~min_value:(-10.) ~max_value:10. ()) n in
  let rates label =
    vector tc label ~elements:(floats ~min_value:0. ~max_value:10. ()) n
  in
  let rate = rates "rate"
  and sigma = rates "sigma" in
  let volume =
    vector tc "volume" ~elements:(floats ~min_value:0.01 ~max_value:10. ()) n
  in
  let coefficient =
    draw tc ~label:"coefficient" (floats ~min_value:0. ~max_value:5. ())
  in
  let z' = Cvx.vec z in
  let agree msg a b = require tc ~msg (near a b) in
  agree
    "linear"
    (total (fun i -> rate.(i) *. Float.abs z.(i)) n)
    (value (Cost.linear ~rate z'));
  agree
    "quadratic"
    (total (fun i -> rate.(i) *. z.(i) *. z.(i)) n)
    (value (Cost.quadratic ~rate z'));
  agree
    "borrow"
    (total (fun i -> rate.(i) *. Float.max 0. (-.z.(i))) n)
    (value (Cost.borrow ~rate z'));
  agree "turnover" (total (fun i -> Float.abs z.(i)) n /. 2.) (value (Cost.turnover z'));
  agree
    "market impact"
    (total
       (fun i ->
          coefficient
          *. sigma.(i)
          *. Float.pow (Float.abs z.(i)) 1.5
          /. Float.sqrt volume.(i))
       n)
    (value (Cost.market_impact ~coefficient ~sigma ~volume z'))
;;

let sigma_entries = [| [| 4.; 1. |]; [| 1.; 2. |] |]
let sigma = Cvx.psd sigma_entries
let mu = [| 0.1; 0.2 |]

(* Maximizing the return, the limit decides the answer. *)
let test_limits () =
  let open Cvx in
  let check ?(mu = mu) ?(solvers = both) name limits expected =
    let w = var ~name:"w" (Array.length mu) in
    let problem =
      maximize (Return.expected mu w) ~subject_to:(Limit.budget w :: limits w)
    in
    List.iter
      (fun (solver_name, solver) ->
         close_arr
           (solver_name ^ ", " ^ name)
           expected
           (Solution.value (solved solver problem) w))
      solvers
  in
  let previous = vec [| 0.5; 0.5 |] in
  (* A fifth of the portfolio may change hands: 0.2 out of one, into the other. *)
  check
    "turnover"
    (fun w -> [ Limit.long_only w; Limit.turnover (sub w previous) ~at_most:0.2 ])
    [| 0.3; 0.7 |];
  (* Trades of at most a fifth of the volumes (1, 0.5): the smaller binds. *)
  check
    "participation"
    (fun w -> [ Limit.participation (sub w previous) ~volume:[| 1.; 0.5 |] ~at_most:0.2 ])
    [| 0.4; 0.6 |];
  check
    ~mu:[| 0.3; 0.2; 0.1 |]
    "largest position"
    (fun w -> [ Limit.long_only w; Limit.concentration w ~largest:1 ~at_most:0.5 ])
    [| 0.5; 0.5; 0. |];
  (* The two largest hold at most 0.8, so the smallest holds 0.2, and so
     does the second, or it would not be among the two largest. *)
  check
    ~mu:[| 0.3; 0.2; 0.1 |]
    "two largest positions"
    (fun w -> [ Limit.long_only w; Limit.concentration w ~largest:2 ~at_most:0.8 ])
    [| 0.6; 0.2; 0.2 |];
  (* Short positions count by their size: -0.5 and 1.5 are too much. *)
  check
    "largest position, short"
    (fun w -> [ Limit.leverage w 2.; Limit.concentration w ~largest:1 ~at_most:1.25 ])
    [| -0.25; 1.25 |];
  (* One factor, loaded 1 and -1: the exposure is w0 - w1. *)
  let loadings = [| [| 1. |]; [| -1. |] |] in
  check
    "exposure, lower"
    (fun w -> [ Limit.exposure ~loadings ~lower:[| -0.2 |] ~upper:[| 0.2 |] w ])
    [| 0.4; 0.6 |];
  check
    ~mu:[| 0.2; 0.1 |]
    "exposure, upper"
    (fun w -> [ Limit.exposure ~loadings ~lower:[| -0.2 |] ~upper:[| 0.4 |] w ])
    [| 0.7; 0.3 |];
  check "neutral" (fun w -> [ Limit.neutral ~loadings w ]) [| 0.5; 0.5 |];
  (* Against the benchmark (1, 0): Sigma b = (4, 1), so 4 w0 + w1 = 0. *)
  check
    "beta neutral"
    (fun w -> [ Limit.beta_neutral sigma ~benchmark:[| 1.; 0. |] w ])
    [| -1. /. 3.; 4. /. 3. |];
  (* With w = (a, 1 - a) the variance is 4a² - 2a + 2. It is 2.5 at
     a = (1 - sqrt 3) / 4, the short end, which is where the return is. *)
  check
    ~solvers:conic
    "risk"
    (fun w -> [ Limit.risk (Risk.variance sigma w) ~at_most:2.5 ])
    [| (1. -. Float.sqrt 3.) /. 4.; (3. +. Float.sqrt 3.) /. 4. |]
;;

(* A short position counts by its size. With asset 1 held at zero, asset 0
   is sold as far as the limit on the largest position allows. *)
let test_concentration_of_shorts () =
  let open Cvx in
  let w = var 2 in
  let problem =
    minimize
      (index w 0)
      ~subject_to:
        [ eq (index w 1) (const 0.); Limit.concentration w ~largest:1 ~at_most:0.3 ]
  in
  List.iter
    (fun (name, solver) ->
       close_arr name [| -0.3; 0. |] (Solution.value (solved solver problem) w))
    both
;;

(* The least variable portfolio (1/4, 3/4) returns 0.175. Asked for 0.18, it
   moves along the budget line to (0.2, 0.8). *)
let test_return_limit () =
  let open Cvx in
  let w = var 2 in
  let problem =
    minimize
      (Risk.variance sigma w)
      ~subject_to:[ Limit.budget w; Limit.return (Return.expected mu w) ~at_least:0.18 ]
  in
  List.iter
    (fun (name, solver) ->
       close_arr name [| 0.2; 0.8 |] (Solution.value (solved solver problem) w))
    both
;;

(* The objective is bounded, so that infeasible is the only verdict. *)
let test_limit_names () =
  let open Cvx in
  let w = var 2 in
  let conflict name limits expected =
    List.iter
      (fun (solver_name, solver) ->
         match
           compile
             ~solver
             (minimize (Risk.variance sigma w) ~subject_to:(Limit.budget w :: limits))
           |> solve
         with
         | Error (Infeasible names) ->
           List.iter
             (fun limit ->
                Alcotest.(check bool)
                  (Printf.sprintf
                     "%s, %s: %s in [%s]"
                     solver_name
                     name
                     limit
                     (String.concat "; " names))
                  true
                  (List.mem limit names))
             expected
         | _ -> Alcotest.failf "%s, %s: expected Infeasible" solver_name name)
      both
  in
  let loadings = [| [| 1. |]; [| 1. |] |] in
  conflict
    "neutral to a factor every asset loads on"
    [ Limit.neutral ~loadings w ]
    [ "budget"; "neutral" ];
  conflict
    "exposure below the budget"
    [ Limit.exposure ~loadings ~lower:[| 0. |] ~upper:[| 0.5 |] w ]
    [ "budget"; "upper exposure" ];
  conflict
    "exposure above the budget"
    [ Limit.exposure ~loadings ~lower:[| 2. |] ~upper:[| 3. |] w ]
    [ "budget"; "lower exposure" ];
  conflict
    "no turnover from nothing"
    [ Limit.turnover w ~at_most:0.2 ]
    [ "budget"; "turnover" ];
  conflict
    "no participation from nothing"
    [ Limit.participation w ~volume:[| 1.; 1. |] ~at_most:0.2 ]
    [ "budget"; "participation" ];
  conflict
    "concentration"
    [ Limit.concentration w ~largest:2 ~at_most:0.5 ]
    [ "budget"; "concentration" ];
  conflict
    "return"
    [ Limit.long_only w; Limit.return (Return.expected mu w) ~at_least:0.3 ]
    [ "budget"; "return" ];
  conflict "risk" [ Limit.risk (norm1 w) ~at_most:0.5 ] [ "budget"; "risk" ]
;;

(* Held to at most 0.1 of asset 0, the closest to the benchmark (1/2, 1/2)
   is as close as allowed: the difference (t, -t) has variance 4t² in t. *)
let test_tracking_error () =
  let open Cvx in
  let benchmark = [| 0.5; 0.5 |] in
  let w = var 2 in
  let problem =
    minimize
      (Risk.tracking_error sigma ~benchmark w)
      ~subject_to:
        [ Limit.budget w; Limit.bounds ~lower:[| -1.; -1. |] ~upper:[| 0.1; 2. |] w ]
  in
  List.iter
    (fun (name, solver) ->
       let sol = solved solver problem in
       close_arr name [| 0.1; 0.9 |] (Solution.value sol w);
       (* (-0.4, 0.4): 4 * 0.16 - 2 * 0.16 + 2 * 0.16 *)
       close (name ^ " value") 0.64 (Solution.objective sol))
    both;
  close
    "at the benchmark"
    0.
    (value (Risk.tracking_error sigma ~benchmark (vec benchmark)))
;;

(* Under diag (1, 4) or diag (4, 1), whichever is worse: by symmetry the
   answer is (1/2, 1/2), with variance 5/4 under both. *)
let test_worst_case_variance () =
  let open Cvx in
  let first = psd [| [| 1.; 0. |]; [| 0.; 4. |] |] in
  let second = psd [| [| 4.; 0. |]; [| 0.; 1. |] |] in
  let w = var 2 in
  let sol =
    solved
      scs
      (minimize
         (Risk.worst_case_variance [ first; second ] w)
         ~subject_to:[ Limit.budget w ])
  in
  close_arr "weights" [| 0.5; 0.5 |] (Solution.value sol w);
  close "variance" 1.25 (Solution.objective sol);
  close
    "the larger of the two"
    4.
    (value (Risk.worst_case_variance [ first; second ] (vec [| 0.; 1. |])))
;;

let raises f =
  match f () with
  | _ -> false
  | exception Invalid_argument _ -> true
;;

let test_inputs () =
  let z = Cvx.var 2 in
  let rejected name f = Alcotest.(check bool) name true (raises f) in
  rejected "a rate per asset" (fun () -> Cost.linear ~rate:[| 1. |] z);
  rejected "negative rate" (fun () -> Cost.linear ~rate:[| 1.; -1. |] z);
  rejected "rate not finite" (fun () -> Cost.quadratic ~rate:[| 1.; Float.infinity |] z);
  rejected "negative borrow rate" (fun () -> Cost.borrow ~rate:[| -1.; 1. |] z);
  rejected "zero volume" (fun () ->
    Cost.market_impact ~sigma:[| 1.; 1. |] ~volume:[| 1.; 0. |] z);
  rejected "a volume per asset" (fun () ->
    Cost.market_impact ~sigma:[| 1.; 1. |] ~volume:[| 1. |] z);
  rejected "negative volatility" (fun () ->
    Cost.market_impact ~sigma:[| 1.; -1. |] ~volume:[| 1.; 1. |] z);
  rejected "negative coefficient" (fun () ->
    Cost.market_impact ~coefficient:(-1.) ~sigma:[| 1.; 1. |] ~volume:[| 1.; 1. |] z);
  rejected "no covariance matrices" (fun () -> Risk.worst_case_variance [] z);
  rejected "a benchmark weight per asset" (fun () ->
    Limit.beta_neutral sigma ~benchmark:[| 1. |] z);
  rejected "negative participation" (fun () ->
    Limit.participation z ~volume:[| 1.; 1. |] ~at_most:(-0.1));
  rejected "ragged loadings" (fun () ->
    Limit.neutral ~loadings:[| [| 1. |]; [| 1.; 2. |] |] z);
  rejected "a loading row per asset" (fun () -> Limit.neutral ~loadings:[| [| 1. |] |] z)
;;

(* Numbers the size of real ones: daily returns of a few hundredths of a
   percent, variances of 1e-4, and a cost of a tenth of a percent of what is
   traded. With the rate applied inside the absolute value, the cost of each
   trade is a variable a thousand times smaller than the trade, and both
   solvers crawl: OSQP stopped within its tolerances at an answer worse by
   half a percent. Each cost must do as well as the same cost written with
   its rate outside. *)
let test_costs_at_real_scale () =
  let n = 30 in
  let fl = float_of_int in
  let mu = Array.init n (fun i -> 5e-4 *. Float.sin (fl (3 * i))) in
  let sigma =
    Cvx.Psd.of_factor
      ~diag:(Array.init n (fun i -> 1e-4 *. (0.5 +. (fl i /. fl n))))
      [| Array.init n (fun i -> 6e-3 *. (1. +. (0.5 *. Float.cos (fl i)))) |]
  in
  let start = Array.make n (1. /. fl n) in
  let w = Cvx.var n in
  let open Cvx in
  let open Syntax in
  let z = w - vec start in
  let problem cost =
    minimize
      ((nonneg 10. * Risk.variance sigma w) + cost - Return.expected mu w)
      ~subject_to:
        [ Limit.budget w
        ; Limit.leverage w 1.5
        ; Limit.turnover z ~at_most:0.25
        ; Limit.bounds ~lower:(Array.make n (-0.05)) ~upper:(Array.make n 0.15) w
        ]
  in
  let rate = Array.make n 1e-3 in
  let check ?(solvers = both) name ~library ~outside =
    let best = Solution.objective (solved scs (problem outside)) in
    List.iter
      (fun (solver_name, solver) ->
         let got = Solution.objective (solved solver (problem library)) in
         Alcotest.(check bool)
           (Printf.sprintf "%s, %s: %.9g against %.9g" name solver_name got best)
           true
           Stdlib.(Float.abs (got -. best) <= 1e-5 *. Float.abs best))
      solvers
  in
  check "linear" ~library:(Cost.linear ~rate z) ~outside:(nonneg 1e-3 * norm1 z);
  check "borrow" ~library:(Cost.borrow ~rate w) ~outside:(nonneg 1e-3 * sum (neg_part w));
  check
    "quadratic"
    ~library:(Cost.quadratic ~rate z)
    ~outside:(nonneg 1e-3 * sum_squares z);
  check
    ~solvers:conic
    "market impact"
    ~library:
      (Cost.market_impact
         ~coefficient:1e-3
         ~sigma:(Array.make n 1.)
         ~volume:(Array.make n 1.)
         z)
    ~outside:(nonneg 1e-3 * sum (power_abs z 1.5))
;;

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run
    "Trading"
    [ ( "costs"
      , [ case "spread and quadratic" test_spread_and_quadratic
        ; case "market impact" test_market_impact
        ; case "borrow" test_borrow
        ; case "costs are their formulas" (property costs_are_their_formulas)
        ; case "costs at real scale" test_costs_at_real_scale
        ] )
    ; ( "limits"
      , [ case "decide the answer" test_limits
        ; case "concentration of shorts" test_concentration_of_shorts
        ; case "return" test_return_limit
        ; case "named in an infeasible problem" test_limit_names
        ] )
    ; ( "risk"
      , [ case "tracking error" test_tracking_error
        ; case "worst-case variance" test_worst_case_variance
        ] )
    ; "inputs", [ case "rejected" test_inputs ]
    ]
;;
