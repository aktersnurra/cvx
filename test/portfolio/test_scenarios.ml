(* Risk measures of scenario losses: worked by hand, compared with a direct
   computation on random losses, and minimized by the real solvers. *)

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

let ok = function
  | Ok x -> x
  | Error e -> Alcotest.failf "unexpected error: %s" (Cvx.error_to_string e)
;;

let solved solver problem = Cvx.compile ~solver problem |> Cvx.solve |> ok
let close = Alcotest.(check (float 1e-4))
let exact = Alcotest.(check (float 1e-12))
let close_arr = Alcotest.(check (array (float 1e-4)))
let value e = (Cvx.evaluate e).(0)

(* Four scenarios with losses (-0.1, 0, 0.2, 0.5), mean 0.15. *)
let losses = [| -0.1; 0.; 0.2; 0.5 |]

let test_by_hand () =
  let open Risk.Value in
  (* Distances from the mean: 0.25, 0.15, 0.05, 0.35. *)
  exact "mean absolute deviation" 0.2 (mean_absolute_deviation losses);
  (* Above the mean by 0.05 and 0.35: (0.0025 + 0.1225) / 4. *)
  exact "semivariance" 0.03125 (semivariance losses);
  (* Shortfalls below a return of 0: 0, 0, 0.2, 0.5. *)
  exact "shortfall, order 1" 0.175 (lower_partial_moment ~order:1. losses);
  exact "shortfall, order 2" 0.0725 (lower_partial_moment ~order:2. losses);
  exact "shortfall, order 3" 0.03325 (lower_partial_moment ~order:3. losses);
  (* Below a return of 0.1: 0, 0.1, 0.3, 0.6. *)
  exact
    "shortfall below a target"
    0.25
    (lower_partial_moment ~order:1. ~target:0.1 losses);
  exact "worst case" 0.5 (worst_case losses);
  exact "cvar, worst half" 0.35 (cvar ~level:0.5 losses);
  exact "cvar, worst quarter" 0.5 (cvar ~level:0.75 losses);
  (* The worst 1.6 scenarios: (0.5 + 0.6 * 0.2) / 1.6. *)
  exact "cvar, part of a scenario" 0.3875 (cvar ~level:0.6 losses);
  (* The worst 3.996 scenarios: all of the first three and 0.996 of the last. *)
  exact "cvar, nearly everything" ((0.7 -. 0.0996) /. 3.996) (cvar ~level:0.001 losses);
  exact "one scenario" 0.3 (cvar ~level:0.9 [| 0.3 |])
;;

let test_expressions_by_hand () =
  let l = Cvx.vec losses in
  exact "mean absolute deviation" 0.2 (value (Risk.mean_absolute_deviation l));
  exact "semivariance" 0.03125 (value (Risk.semivariance l));
  exact "shortfall, order 1" 0.175 (value (Risk.lower_partial_moment ~order:1. l));
  exact "shortfall, order 2" 0.0725 (value (Risk.lower_partial_moment ~order:2. l));
  exact "shortfall, order 3" 0.03325 (value (Risk.lower_partial_moment ~order:3. l));
  exact
    "shortfall below a target"
    0.25
    (value (Risk.lower_partial_moment ~order:1. ~target:0.1 l));
  exact "worst case" 0.5 (value (Risk.worst_case l));
  (* The threshold is a variable, so the value comes from a solver. *)
  List.iter
    (fun (name, solver) ->
       List.iter
         (fun (level, expected) ->
            let sol = solved solver (Cvx.minimize (Risk.cvar ~level l)) in
            close
              (Printf.sprintf "%s cvar at %g" name level)
              expected
              (Cvx.Solution.objective sol))
         [ 0.5, 0.35; 0.75, 0.5; 0.6, 0.3875 ])
    both
;;

let near a b = Float.abs (a -. b) <= 1e-9 *. (1. +. Float.abs a +. Float.abs b)

let some_losses tc =
  let n = draw tc ~label:"scenarios" (integers ~min_value:1 ~max_value:20 ()) in
  draw
    tc
    ~label:"losses"
    (lists (floats ~min_value:(-10.) ~max_value:10. ()) ~min_size:n ~max_size:n ())
  |> Array.of_list
;;

let expressions_agree_with_values tc =
  let losses = some_losses tc in
  let l = Cvx.vec losses in
  let target = draw tc ~label:"target" (floats ~min_value:(-5.) ~max_value:5. ()) in
  let agree msg a b = require tc ~msg (near a b) in
  agree
    "mean absolute deviation"
    (Risk.Value.mean_absolute_deviation losses)
    (value (Risk.mean_absolute_deviation l));
  agree "semivariance" (Risk.Value.semivariance losses) (value (Risk.semivariance l));
  List.iter
    (fun order ->
       agree
         (Printf.sprintf "shortfall of order %g" order)
         (Risk.Value.lower_partial_moment ~order ~target losses)
         (value (Risk.lower_partial_moment ~order ~target l)))
    [ 1.; 2.; 3.; 1.5 ];
  agree "worst case" (Risk.Value.worst_case losses) (value (Risk.worst_case l))
;;

(* The minimum over the threshold is the mean of the tail. *)
let cvar_expression_agrees_with_value tc =
  let losses = some_losses tc in
  let level = draw tc ~label:"level" (floats ~min_value:0.05 ~max_value:0.95 ()) in
  (* Compared to five digits, so the solver is asked for seven. A first-order
     solver can still run out of iterations when two losses are nearly
     equal; such a case says nothing about the measure and is discarded. *)
  let loose =
    Cvx_scs.solver
      ~settings:{ Cvx_scs.default_settings with eps_abs = 1e-7; eps_rel = 1e-7 }
      ()
  in
  let sol =
    match
      Cvx.solve
        (Cvx.compile ~solver:loose (Cvx.minimize (Risk.cvar ~level (Cvx.vec losses))))
    with
    | Ok sol -> sol
    | Error (Iteration_limit _) ->
      assume tc false;
      assert false
    | Error e -> Alcotest.failf "unexpected error: %s" (Cvx.error_to_string e)
  in
  let expected = Risk.Value.cvar ~level losses in
  require
    tc
    ~msg:"cvar"
    (Float.abs (Cvx.Solution.objective sol -. expected)
     <= 1e-5 *. (1. +. Float.abs expected))
;;

(* A larger tail can only bring the average down, and the tail's average is
   never below the overall one. *)
let measures_are_ordered tc =
  let losses = some_losses tc in
  let a = draw tc ~label:"a" (floats ~min_value:0.01 ~max_value:0.99 ()) in
  let b = draw tc ~label:"b" (floats ~min_value:0.01 ~max_value:0.99 ()) in
  let low = Float.min a b
  and high = Float.max a b in
  let mean = Array.fold_left ( +. ) 0. losses /. float_of_int (Array.length losses) in
  let ( <=~ ) x y = x <= y +. 1e-9 in
  require tc ~msg:"mean <= cvar" (mean <=~ Risk.Value.cvar ~level:low losses);
  require
    tc
    ~msg:"cvar grows with the level"
    (Risk.Value.cvar ~level:low losses <=~ Risk.Value.cvar ~level:high losses);
  require
    tc
    ~msg:"cvar <= worst case"
    (Risk.Value.cvar ~level:high losses <=~ Risk.Value.worst_case losses);
  require
    tc
    ~msg:"semivariance <= variance"
    (Risk.Value.semivariance losses
     <=~ Array.fold_left (fun s l -> s +. ((l -. mean) *. (l -. mean))) 0. losses
         /. float_of_int (Array.length losses))
;;

(* Two assets and two scenarios:

     returns   asset 0   asset 1
     first       0.1      -0.1
     second     -0.2       0.1

   With weights (a, 1 - a) the losses are 0.1 - 0.2a and 0.3a - 0.1, equal at
   a = 0.4 where both are 0.02. The worst case is smallest there, and so is
   the average of the worst half, which is the same thing with two
   scenarios. *)
let returns = [| [| 0.1; -0.1 |]; [| -0.2; 0.1 |] |]

let test_least_risk () =
  let open Cvx in
  let check name risk solvers =
    let w = var ~name:"w" 2 in
    let losses = neg (Return.scenarios returns w) in
    let problem =
      minimize (risk losses) ~subject_to:[ Limit.budget w; Limit.long_only w ]
    in
    List.iter
      (fun (solver_name, solver) ->
         let sol = solved solver problem in
         close_arr (solver_name ^ ", " ^ name) [| 0.4; 0.6 |] (Solution.value sol w);
         close (solver_name ^ ", " ^ name ^ " value") 0.02 (Solution.objective sol))
      solvers
  in
  check "worst case" Risk.worst_case both;
  check "cvar" (Risk.cvar ~level:0.5) both
;;

(* The same two scenarios. The mean loss is 0.05a, and the deviation from it
   is |0.1 - 0.25a| in both, zero at a = 0.4: every spread measure is zero
   there, and the first two are QPs or LPs. *)
let test_no_spread () =
  let open Cvx in
  let check name risk solvers =
    let w = var ~name:"w" 2 in
    let losses = neg (Return.scenarios returns w) in
    let problem = minimize (risk losses) ~subject_to:[ Limit.budget w ] in
    List.iter
      (fun (solver_name, solver) ->
         let sol = solved solver problem in
         close_arr (solver_name ^ ", " ^ name) [| 0.4; 0.6 |] (Solution.value sol w))
      solvers
  in
  check "mean absolute deviation" Risk.mean_absolute_deviation both;
  check "semivariance" Risk.semivariance both
;;

(* As much of asset 0 as a limit on the shortfall allows. The shortfalls are
   (0.1 - 0.2a)₊ and (0.3a - 0.1)₊, and for a >= 1/2 only the second is
   positive. Order 1: (0.3a - 0.1) / 2 <= 0.07 gives a = 0.8. Order 2:
   (0.3a - 0.1)² / 2 <= 0.0128 gives a = 13/15. Order 3:
   (0.3a - 0.1)³ / 2 <= 0.0005 gives a = 2/3. *)
let test_shortfall_limit () =
  let open Cvx in
  let check name ~order ~at_most expected solvers =
    let w = var ~name:"w" 2 in
    let losses = neg (Return.scenarios returns w) in
    let problem =
      maximize
        (index w 0)
        ~subject_to:
          [ Limit.budget w
          ; Limit.long_only w
          ; le (Risk.lower_partial_moment ~order losses) (const at_most)
          ]
    in
    List.iter
      (fun (solver_name, solver) ->
         close_arr
           (solver_name ^ ", " ^ name)
           expected
           (Solution.value (solved solver problem) w))
      solvers
  in
  check "order 1" ~order:1. ~at_most:0.07 [| 0.8; 0.2 |] both;
  check "order 2" ~order:2. ~at_most:0.0128 [| 13. /. 15.; 2. /. 15. |] [ "SCS", scs ];
  check "order 3" ~order:3. ~at_most:0.0005 [| 2. /. 3.; 1. /. 3. |] [ "SCS", scs ]
;;

let raises f =
  match f () with
  | _ -> false
  | exception Invalid_argument _ -> true
;;

let test_inputs () =
  let l = Cvx.vec losses in
  let rejected name f = Alcotest.(check bool) name true (raises f) in
  rejected "level 0" (fun () -> Risk.cvar ~level:0. l);
  rejected "level 1" (fun () -> Risk.cvar ~level:1. l);
  rejected "level not a number" (fun () -> Risk.cvar ~level:Float.nan l);
  rejected "order below 1" (fun () -> Risk.lower_partial_moment ~order:0.5 l);
  rejected "value: level 1" (fun () -> Risk.Value.cvar ~level:1. losses);
  rejected "value: order below 1" (fun () ->
    Risk.Value.lower_partial_moment ~order:0.5 losses);
  rejected "value: no losses" (fun () -> Risk.Value.cvar ~level:0.5 [||]);
  rejected "value: a loss that is not a number, cvar" (fun () ->
    Risk.Value.cvar ~level:0.5 [| Float.nan; 1.; 2. |]);
  rejected "value: a loss that is not a number, worst case" (fun () ->
    Risk.Value.worst_case [| Float.nan; 1. |]);
  rejected "value: an infinite loss" (fun () ->
    Risk.Value.semivariance [| Float.infinity; 1. |]);
  rejected "value: a target that is not a number" (fun () ->
    Risk.Value.lower_partial_moment ~order:1. ~target:Float.nan [| 1. |]);
  rejected "value: no losses, worst case" (fun () -> Risk.Value.worst_case [||]);
  rejected "value: no losses, deviation" (fun () ->
    Risk.Value.mean_absolute_deviation [||]);
  rejected "value: no losses, semivariance" (fun () -> Risk.Value.semivariance [||]);
  rejected "value: no losses, shortfall" (fun () ->
    Risk.Value.lower_partial_moment ~order:1. [||])
;;

(* Two years of days and forty assets compile in well under a second. The
   measures about the mean, and a path, combine every scenario into every
   row; when each row kept a term per scenario and asset this took most of a
   minute. The limit is loose so that a slow machine does not trip it. *)
let test_compiles_at_size () =
  let assets = 40 in
  let history periods =
    Array.init periods (fun t ->
      Array.init assets (fun i -> 0.01 *. Float.sin (float_of_int ((7 * t) + (13 * i)))))
  in
  let r = history 500 in
  let w = Cvx.var assets in
  let limits = [ Limit.budget w; Limit.long_only w ] in
  let losses = Cvx.neg (Return.scenarios r w) in
  (* A path of ten years of days. *)
  let fall = Risk.max_drawdown (Return.cumulative (history 2500) w) in
  List.iter
    (fun (name, problem) ->
       let started = Sys.time () in
       ignore (Cvx.compile ~solver:osqp problem);
       let taken = Sys.time () -. started in
       Alcotest.(check bool)
         (Printf.sprintf "%s compiled in %.1f s" name taken)
         true
         (taken < 5.))
    [ ( "mean absolute deviation"
      , Cvx.minimize (Risk.mean_absolute_deviation losses) ~subject_to:limits )
    ; "semivariance", Cvx.minimize (Risk.semivariance losses) ~subject_to:limits
    ; "drawdown", Cvx.minimize fall.value ~subject_to:(fall.subject_to :: limits)
    ]
;;

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run
    "Scenario risk"
    [ ( "values"
      , [ case "by hand" test_by_hand
        ; case "expressions by hand" test_expressions_by_hand
        ; case "expressions agree with values" (property expressions_agree_with_values)
        ; case
            "cvar expression agrees with value"
            (property cvar_expression_agrees_with_value)
        ; case "measures are ordered" (property measures_are_ordered)
        ; case "inputs" test_inputs
        ] )
    ; ( "problems"
      , [ case "least risk" test_least_risk
        ; case "no spread" test_no_spread
        ; case "shortfall limit" test_shortfall_limit
        ; case "compiles at size" test_compiles_at_size
        ] )
    ]
;;
