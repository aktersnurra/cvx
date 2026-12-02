(* Drawdown measures and the entropic value at risk: the measures that bring
   constraints of their own. *)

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

(* For the properties on random numbers, which compare to five digits or
   fewer. *)
let loose =
  Cvx_scs.solver
    ~settings:{ Cvx_scs.default_settings with eps_abs = 1e-7; eps_rel = 1e-7 }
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
let exact = Alcotest.(check (float 1e-12))
let close_arr = Alcotest.(check (array (float 1e-4)))

(* The least value of a measure of fixed numbers. *)
let least solver (measure : Risk.constrained) =
  Cvx.Solution.objective
    (solved solver (Cvx.minimize measure.value ~subject_to:[ measure.subject_to ]))
;;

(* A path with running maximum (0.1, 0.1, 0.2, 0.2, 0.2), so falls of
   (0, 0.05, 0, 0.2, 0.1). *)
let path = [| 0.1; 0.05; 0.2; 0.; 0.1 |]

let test_by_hand () =
  let open Risk.Value in
  exact "largest fall" 0.2 (max_drawdown path);
  exact "mean fall" 0.07 (average_drawdown path);
  (* The worst two of five. *)
  exact "cdar" 0.15 (cdar ~level:0.6 path);
  exact "a path that only rises" 0. (max_drawdown [| 0.; 0.1; 0.1; 0.3 |]);
  exact "a path that only falls" 0.3 (max_drawdown [| 0.; -0.1; -0.3 |]);
  (* The path starts from zero, before its first entry: a loss in the first
     period is a fall. *)
  exact "one period" 0.2 (max_drawdown [| -0.2 |]);
  exact "a loss before any gain" 0.3 (max_drawdown [| -0.3; -0.3; -0.3 |]);
  exact
    "steady losses"
    0.3
    (max_drawdown (Array.init 3 (fun t -> -0.1 *. float_of_int (t + 1))));
  exact "mean fall from the start" 0.2 (average_drawdown [| -0.1; -0.2; -0.3 |]);
  exact "a gain first" 0. (max_drawdown [| 0.2 |]);
  let p = Cvx.vec path in
  List.iter
    (fun (name, solver) ->
       close (name ^ " largest fall") 0.2 (least solver (Risk.max_drawdown p));
       close (name ^ " mean fall") 0.07 (least solver (Risk.average_drawdown p));
       close (name ^ " cdar") 0.15 (least solver (Risk.cdar ~level:0.6 p)))
    both;
  close
    "one period, as an expression"
    0.2
    (least scs (Risk.max_drawdown (Cvx.vec [| -0.2 |])));
  close
    "a loss before any gain, as an expression"
    0.3
    (least scs (Risk.max_drawdown (Cvx.vec [| -0.3; -0.3; -0.3 |])));
  close
    "a gain first, as an expression"
    0.
    (least scs (Risk.max_drawdown (Cvx.vec [| 0.2 |])))
;;

let some tc label =
  let n = draw tc ~label:"length" (integers ~min_value:1 ~max_value:15 ()) in
  draw
    tc
    ~label
    (lists (floats ~min_value:(-5.) ~max_value:5. ()) ~min_size:n ~max_size:n ())
  |> Array.of_list
;;

(* The least value of a measure of random numbers. Both solvers are
   first-order methods, and on a linear program with two nearly equal
   numbers in it they can run out of iterations. Such a case says nothing
   about the measure and is discarded; any other failure counts. *)
let least_of tc (measure : Risk.constrained) =
  match
    Cvx.solve
      (Cvx.compile
         ~solver:loose
         (Cvx.minimize measure.value ~subject_to:[ measure.subject_to ]))
  with
  | Ok sol -> Cvx.Solution.objective sol
  | Error (Iteration_limit _) ->
    assume tc false;
    Float.nan
  | Error e -> Alcotest.failf "unexpected error: %s" (Cvx.error_to_string e)
;;

let agrees tc msg expected actual =
  note tc (Printf.sprintf "%s: expected %.9g, got %.9g" msg expected actual);
  require tc ~msg (Float.abs (actual -. expected) <= 1e-5 *. (1. +. Float.abs expected))
;;

let drawdown_expressions_agree_with_values tc =
  let path = some tc "path" in
  let level = draw tc ~label:"level" (floats ~min_value:0.05 ~max_value:0.95 ()) in
  let p = Cvx.vec path in
  agrees
    tc
    "largest fall"
    (Risk.Value.max_drawdown path)
    (least_of tc (Risk.max_drawdown p));
  agrees
    tc
    "mean fall"
    (Risk.Value.average_drawdown path)
    (least_of tc (Risk.average_drawdown p));
  agrees tc "cdar" (Risk.Value.cdar ~level path) (least_of tc (Risk.cdar ~level p))
;;

let drawdowns_are_ordered tc =
  let path = some tc "path" in
  let level = draw tc ~label:"level" (floats ~min_value:0.01 ~max_value:0.99 ()) in
  let ( <=~ ) x y = x <= y +. 1e-9 in
  let open Risk.Value in
  require tc ~msg:"no fall is negative" (0. <=~ average_drawdown path);
  require tc ~msg:"mean <= cdar" (average_drawdown path <=~ cdar ~level path);
  require tc ~msg:"cdar <= largest" (cdar ~level path <=~ max_drawdown path);
  (* The path starts at zero: writing the zero out changes nothing. *)
  require
    tc
    ~msg:"a leading zero changes nothing"
    (Float.abs (max_drawdown (Array.append [| 0. |] path) -. max_drawdown path) <= 1e-9);
  (* Raising every point after the start deepens no fall. *)
  let rise = draw tc ~label:"rise" (floats ~min_value:0. ~max_value:5. ()) in
  require
    tc
    ~msg:"a raised path falls no further"
    (max_drawdown (Array.map (fun c -> c +. rise) path) <=~ max_drawdown path)
;;

(* Equal losses have no tail to speak of. For two losses of 0 and 1 at
   level 1/2 the function of t is t log ((1 + e^(1/t)) / 2) + t log 2
   = t log (1 + e^(1/t)), which falls towards 1 as t goes to 0: the worst
   case. *)
let test_evar_by_hand () =
  exact "equal losses" 0.3 (Risk.Value.evar ~level:0.9 [| 0.3; 0.3; 0.3 |]);
  close "two losses at one half" 1. (Risk.Value.evar ~level:0.5 [| 0.; 1. |]);
  exact "one loss" (-0.2) (Risk.Value.evar ~level:0.5 [| -0.2 |]);
  (* At a level near zero nearly every scenario counts, and what is left is
     close to the mean, 0.5. *)
  Alcotest.(check bool)
    "a low level is near the mean"
    true
    (Float.abs (Risk.Value.evar ~level:1e-6 [| 0.; 1. |] -. 0.5) < 0.01);
  close
    "equal losses, as an expression"
    0.3
    (least scs (Risk.evar ~level:0.9 (Cvx.vec [| 0.3; 0.3; 0.3 |])))
;;

let evar_expression_agrees_with_value tc =
  let n = draw tc ~label:"scenarios" (integers ~min_value:2 ~max_value:8 ()) in
  let losses =
    draw
      tc
      ~label:"losses"
      (lists (floats ~min_value:(-2.) ~max_value:2. ()) ~min_size:n ~max_size:n ())
    |> Array.of_list
  in
  let level = draw tc ~label:"level" (floats ~min_value:0.1 ~max_value:0.99 ()) in
  let expected = Risk.Value.evar ~level losses in
  let actual = least_of tc (Risk.evar ~level (Cvx.vec losses)) in
  note tc (Printf.sprintf "expected %.9g, got %.9g" expected actual);
  require
    tc
    ~msg:"evar"
    (Float.abs (actual -. expected) <= 1e-3 *. (1. +. Float.abs expected))
;;

let evar_is_between_cvar_and_the_worst_case tc =
  let losses = some tc "losses" in
  let level = draw tc ~label:"level" (floats ~min_value:0.01 ~max_value:0.99 ()) in
  let ( <=~ ) x y = x <= y +. 1e-7 in
  let evar = Risk.Value.evar ~level losses in
  require tc ~msg:"cvar <= evar" (Risk.Value.cvar ~level losses <=~ evar);
  require tc ~msg:"evar <= worst case" (evar <=~ Risk.Value.worst_case losses)
;;

(* Two assets over three periods:

     returns   asset 0   asset 1
     first       0.1       0
     second     -0.2       0.05
     third       0.3       0

   With weights (a, 1 - a) the path is 0.1a, 0.05 - 0.15a, 0.05 + 0.15a. It
   falls once, in the second period, by 0.25a - 0.05 (for a >= 0.2), and
   ends higher the larger a is. So a limit on the fall decides a:
   - largest fall at most 0.05: a = 0.4;
   - mean fall, (0.25a - 0.05) / 3, at most 0.01: a = 0.32;
   - cdar at level 1/2, the worst 1.5 periods, (0.25a - 0.05) / 1.5, at most
     0.02: a = 0.32. *)
let returns = [| [| 0.1; 0. |]; [| -0.2; 0.05 |]; [| 0.3; 0. |] |]

let test_drawdown_limits () =
  let open Cvx in
  let check ?(solvers = both) name measure ~at_most a =
    let w = var ~name:"w" 2 in
    let path = Return.cumulative returns w in
    let (fall : Risk.constrained) = measure path in
    let problem =
      maximize
        (index path 2)
        ~subject_to:
          [ Limit.budget w
          ; Limit.long_only w
          ; fall.subject_to
          ; Limit.risk fall.value ~at_most
          ]
    in
    List.iter
      (fun (solver_name, solver) ->
         close_arr
           (solver_name ^ ", " ^ name)
           [| a; 1. -. a |]
           (Solution.value (solved solver problem) w))
      solvers
  in
  check "largest fall" Risk.max_drawdown ~at_most:0.05 0.4;
  (* OSQP runs out of iterations on these two: most of the falls are zero. *)
  check ~solvers:conic "mean fall" Risk.average_drawdown ~at_most:0.01 0.32;
  check ~solvers:conic "cdar" (Risk.cdar ~level:0.5) ~at_most:0.02 0.32
;;

(* A limit no portfolio can meet is reported by name. Fully in asset 0 the
   path falls by 0.2. *)
let test_drawdown_named () =
  let open Cvx in
  let w = var 2 in
  let fall = Risk.max_drawdown (Return.cumulative returns w) in
  match
    compile
      ~solver:scs
      (minimize
         (Risk.variance (psd [| [| 1.; 0. |]; [| 0.; 1. |] |]) w)
         ~subject_to:
           [ Constraint.named "all in" (eq w (vec [| 1.; 0. |]))
           ; fall.subject_to
           ; Limit.risk fall.value ~at_most:0.1
           ])
    |> solve
  with
  | Error (Infeasible names) ->
    List.iter
      (fun name ->
         Alcotest.(check bool)
           (name ^ " in " ^ String.concat "; " names)
           true
           (List.mem name names))
      [ "all in"; "drawdown"; "risk" ]
  | _ -> Alcotest.fail "expected Infeasible"
;;

(* Two assets that mirror each other: (0.1, -0.1) in one scenario and
   (-0.1, 0.1) in the other. Half of each loses nothing in either, and any
   other mix loses in one of them. *)
let test_least_evar () =
  let open Cvx in
  let w = var 2 in
  let losses = neg (Return.scenarios [| [| 0.1; -0.1 |]; [| -0.1; 0.1 |] |] w) in
  let risk = Risk.evar ~level:0.9 losses in
  let sol =
    solved
      scs
      (minimize
         risk.value
         ~subject_to:[ Limit.budget w; Limit.long_only w; risk.subject_to ])
  in
  close_arr "weights" [| 0.5; 0.5 |] (Solution.value sol w);
  close "evar" 0. (Solution.objective sol)
;;

(* The falls themselves, period by period: pushed down as far as they go
   they are the distance to the running maximum. *)
let test_drawdown_vector () =
  let d = Risk.drawdowns (Cvx.vec [| 1.; 3.; 2.; 0.; 4. |]) in
  List.iter
    (fun (name, solver) ->
       let sol =
         solved solver (Cvx.minimize (Cvx.sum d.value) ~subject_to:[ d.subject_to ])
       in
       close_arr name [| 0.; 0.; 1.; 3.; 0. |] (Cvx.Solution.value sol d.value))
    both
;;

(* A limit on the fall of every period. The first asset's path is
   (0.1, -0.2, -0.1) per unit held and the second is cash, so the falls are
   (0, 0.3, 0.2) per unit and a limit of 0.1 allows a third. *)
let test_drawdown_limit_by_period () =
  let open Cvx in
  let w = var 2 in
  let d =
    Risk.drawdowns
      (Return.cumulative [| [| 0.1; 0. |]; [| -0.3; 0. |]; [| 0.1; 0. |] |] w)
  in
  List.iter
    (fun (name, solver) ->
       let sol =
         solved
           solver
           (maximize
              (index w 0)
              ~subject_to:
                [ Limit.budget w
                ; Limit.long_only w
                ; d.subject_to
                ; le d.value (const 0.1)
                ])
       in
       close_arr name [| 1. /. 3.; 2. /. 3. |] (Solution.value sol w))
    both
;;

(* A loss in the first period counts. The first asset loses half its value
   at once and the second barely moves; per unit of the first held, a, the
   path is (0.01 - 0.51 a, -0.48 a, 0.01 - 0.47 a). Up to a = 1/51 the first
   point is a gain and the fall after it, 0.01 - 0.03 a, shrinks; beyond, the
   path starts with a loss and the fall is 0.48 a. The least is at 1/51. *)
let test_first_period_loss () =
  let open Cvx in
  let w = var 2 in
  let d =
    Risk.max_drawdown
      (Return.cumulative [| [| -0.5; 0.01 |]; [| 0.02; -0.01 |]; [| 0.02; 0.01 |] |] w)
  in
  let sol =
    solved
      scs
      (minimize d.value ~subject_to:[ d.subject_to; Limit.budget w; Limit.long_only w ])
  in
  close_arr "weights" [| 1. /. 51.; 50. /. 51. |] (Solution.value sol w);
  close "fall" (0.48 /. 51.) (Solution.objective sol)
;;

(* The fall as a fraction of the peak, worked out from the numbers alone:
   the value is 1 + path and starts at 1. *)
let realised_relative_drawdown path =
  let peak = ref 1.0
  and worst = ref 0.0 in
  Array.iter
    (fun level ->
       let value = 1.0 +. level in
       peak := Float.max !peak value;
       worst := Float.max !worst ((!peak -. value) /. !peak))
    path;
  !worst
;;

let realised_path returns weights =
  let level = ref 0.0 in
  Array.map
    (fun row ->
       Array.iteri (fun i r -> level := !level +. (r *. weights.(i))) row;
       !level)
    returns
;;

(* The returns above: with weights (a, 1 - a) the value is 1 + 0.1a,
   1.05 - 0.15a, 1.05 + 0.15a, and it ends higher the larger a is. The one
   fall, for a >= 0.2, is from the peak 1 + 0.1a by 0.25a - 0.05. As a
   fraction of that peak it is at most 0.1 when 0.25a - 0.05 <= 0.1 + 0.01a,
   so a = 0.15 / 0.24 = 0.625: from 1.0625 to 0.95625, a fall of 0.10625.
   (A fall of 0.1 in absolute terms would stop at a = 0.6.) Without the limit
   a = 1 and the fall is 0.2 / 1.1. *)
let test_relative_drawdown_binds () =
  let open Cvx in
  List.iter
    (fun (name, solver) ->
       let weights limits =
         let w = var ~name:"w" 2 in
         let path = Return.cumulative returns w in
         let sol =
           solved
             solver
             (maximize
                (index path 2)
                ~subject_to:(Limit.budget w :: Limit.long_only w :: limits path))
         in
         Solution.value sol w
       in
       let free = weights (fun _ -> []) in
       close_arr (name ^ ", no limit") [| 1.; 0. |] free;
       close
         (name ^ ", fall without the limit")
         (0.2 /. 1.1)
         (realised_relative_drawdown (realised_path returns free));
       let held = weights (fun path -> [ Limit.relative_drawdown path ~at_most:0.1 ]) in
       close_arr (name ^ ", limit") [| 0.625; 0.375 |] held;
       close
         (name ^ ", fall at the limit")
         0.1
         (realised_relative_drawdown (realised_path returns held)))
    both
;;

(* A loss in the first period is a fall from the starting value of 1. Per
   unit of the first asset held, a, the value is 1 - 0.2a and then 1 - 0.1a:
   never above 1, so the fall is 0.2a, and a limit of 0.05 allows a quarter.
   Measured from the first entry instead there would be no fall at all. *)
let test_relative_drawdown_first_period () =
  let open Cvx in
  let returns = [| [| -0.2; 0. |]; [| 0.1; 0. |] |] in
  List.iter
    (fun (name, solver) ->
       let w = var 2 in
       let sol =
         solved
           solver
           (maximize
              (index w 0)
              ~subject_to:
                [ Limit.budget w
                ; Limit.long_only w
                ; Limit.relative_drawdown (Return.cumulative returns w) ~at_most:0.05
                ])
       in
       close_arr name [| 0.25; 0.75 |] (Solution.value sol w))
    both
;;

(* Weights held fixed. All in asset 0 the value is 1.1, 0.9, 1.2: a fall of
   0.2 / 1.1 = 0.1818. A limit just above allows it, and one just below is
   reported by name. *)
let pinned solver returns weights ~at_most =
  let open Cvx in
  let w = var (Array.length weights) in
  compile
    ~solver
    (minimize
       (sum_squares w)
       ~subject_to:
         [ Constraint.named "pinned" (eq w (vec weights))
         ; Limit.relative_drawdown (Return.cumulative returns w) ~at_most
         ])
  |> solve
;;

let test_relative_drawdown_complete () =
  List.iter
    (fun (name, solver) ->
       (match pinned solver returns [| 1.; 0. |] ~at_most:0.183 with
        | Ok _ -> ()
        | Error e ->
          Alcotest.failf "%s: a fall below the limit: %s" name (Cvx.error_to_string e));
       match pinned solver returns [| 1.; 0. |] ~at_most:0.18 with
       | Error (Infeasible names) ->
         List.iter
           (fun expected ->
              Alcotest.(check bool)
                (name ^ ": " ^ expected ^ " in " ^ String.concat "; " names)
                true
                (List.mem expected names))
           [ "pinned"; "relative drawdown" ]
       | Ok _ -> Alcotest.failf "%s: a fall above the limit is allowed" name
       | Error e ->
         Alcotest.failf "%s: expected Infeasible: %s" name (Cvx.error_to_string e))
    both
;;

let history tc =
  let periods = draw tc ~label:"periods" (integers ~min_value:1 ~max_value:8 ())
  and assets = draw tc ~label:"assets" (integers ~min_value:1 ~max_value:4 ()) in
  matrix
    tc
    ~label:"returns"
    ~elements:(floats ~min_value:(-0.3) ~max_value:0.3 ())
    ~nrows:periods
    ~ncols:assets
;;

(* Whatever the solver returns keeps the limit, measured on its weights. The
   last asset is cash, which never falls, so there is always a portfolio
   within the limit: an infeasible problem is a failure. *)
let relative_drawdown_is_kept tc =
  let open Cvx in
  let returns = Array.map (fun row -> Array.append row [| 0. |]) (history tc) in
  let assets = Array.length returns.(0) in
  let at_most = draw tc ~label:"at most" (floats ~min_value:0. ~max_value:0.9 ()) in
  let w = var assets in
  let path = Return.cumulative returns w in
  match
    compile
      ~solver:loose
      (maximize
         (index path (Array.length returns - 1))
         ~subject_to:
           [ Limit.budget w; Limit.long_only w; Limit.relative_drawdown path ~at_most ])
    |> solve
  with
  | Error (Iteration_limit _) -> assume tc false
  | Error e -> Alcotest.failf "unexpected error: %s" (Cvx.error_to_string e)
  | Ok sol ->
    let weights = Solution.value sol w in
    let fall = realised_relative_drawdown (realised_path returns weights) in
    note tc (Printf.sprintf "a fall of %.9g for a limit of %.9g" fall at_most);
    require tc ~msg:"the fall is within the limit" (fall <= at_most +. 1e-5);
    (* All in cash meets the limit and ends at zero. *)
    require tc ~msg:"no worse than cash" (Solution.objective sol >= -1e-5)
;;

(* The limit is no tighter than it says: fixed weights are allowed by a
   limit a little above their fall, and refused by one a little below. *)
let relative_drawdown_is_exact tc =
  let returns = history tc in
  let assets = Array.length returns.(0) in
  let raw =
    draw
      tc
      ~label:"weights"
      (lists
         (floats ~min_value:0.01 ~max_value:1. ())
         ~min_size:assets
         ~max_size:assets
         ())
    |> Array.of_list
  in
  let total = Array.fold_left ( +. ) 0. raw in
  let weights = Array.map (fun x -> x /. total) raw in
  let fall = realised_relative_drawdown (realised_path returns weights) in
  note tc (Printf.sprintf "a fall of %.9g" fall);
  assume tc (fall <= 0.9);
  (match pinned loose returns weights ~at_most:(fall +. 0.01) with
   | Ok _ -> ()
   | Error (Iteration_limit _) -> assume tc false
   | Error e -> Alcotest.failf "a fall below the limit: %s" (Cvx.error_to_string e));
  if fall >= 0.02
  then (
    match pinned loose returns weights ~at_most:(fall -. 0.01) with
    | Error (Infeasible names) ->
      require tc ~msg:"named" (names = [] || List.mem "relative drawdown" names)
    | Error (Iteration_limit _) -> assume tc false
    | Ok _ -> Alcotest.fail "a fall above the limit is allowed"
    | Error e -> Alcotest.failf "unexpected error: %s" (Cvx.error_to_string e))
;;

let raises f =
  match f () with
  | _ -> false
  | exception Invalid_argument _ -> true
;;

let test_inputs () =
  let p = Cvx.vec path in
  let rejected name f = Alcotest.(check bool) name true (raises f) in
  rejected "cdar level" (fun () -> Risk.cdar ~level:1. p);
  rejected "evar level" (fun () -> Risk.evar ~level:0. p);
  rejected "value: evar level" (fun () -> Risk.Value.evar ~level:1.5 path);
  rejected "value: no path" (fun () -> Risk.Value.max_drawdown [||]);
  rejected "value: a path with an entry that is not a number" (fun () ->
    Risk.Value.max_drawdown [| 0.; Float.nan |]);
  rejected "value: losses with an entry that is not a number" (fun () ->
    Risk.Value.evar ~level:0.5 [| 0.; Float.nan |]);
  rejected "value: no path, mean" (fun () -> Risk.Value.average_drawdown [||]);
  rejected "value: no path, cdar" (fun () -> Risk.Value.cdar ~level:0.5 [||]);
  rejected "value: no losses, evar" (fun () -> Risk.Value.evar ~level:0.5 [||]);
  List.iter
    (fun at_most ->
       rejected (Printf.sprintf "relative drawdown of at most %g" at_most) (fun () ->
         Limit.relative_drawdown p ~at_most))
    [ -0.1; 1.; 1.5; Float.nan; Float.infinity; Float.neg_infinity ];
  (* Both ends that are allowed: no fall at all, and anything short of all. *)
  ignore (Limit.relative_drawdown p ~at_most:0.);
  ignore (Limit.relative_drawdown p ~at_most:0.99)
;;

let () =
  let case name f = Alcotest.test_case name `Quick f in
  let few f () = run_hegel_test ~settings:(Hegel.Settings.create ~test_cases:30 ()) f in
  Alcotest.run
    "Paths and tails"
    [ ( "drawdown"
      , [ case "by hand" test_by_hand
        ; case
            "expressions agree with values"
            (few drawdown_expressions_agree_with_values)
        ; case "ordered" (property drawdowns_are_ordered)
        ; case "limits decide the answer" test_drawdown_limits
        ; case "the falls themselves" test_drawdown_vector
        ; case "a loss in the first period" test_first_period_loss
        ; case "a limit by period" test_drawdown_limit_by_period
        ; case "named in an infeasible problem" test_drawdown_named
        ] )
    ; ( "relative drawdown"
      , [ case "the limit decides the answer" test_relative_drawdown_binds
        ; case "a loss in the first period" test_relative_drawdown_first_period
        ; case "allowed below, refused above" test_relative_drawdown_complete
        ; case "kept by any solution" (few relative_drawdown_is_kept)
        ; case "no tighter than it says" (few relative_drawdown_is_exact)
        ] )
    ; ( "evar"
      , [ case "by hand" test_evar_by_hand
        ; case "expression agrees with value" (few evar_expression_agrees_with_value)
        ; case
            "between cvar and the worst case"
            (property evar_is_between_cvar_and_the_worst_case)
        ; case "least evar" test_least_evar
        ] )
    ; "inputs", [ case "rejected" test_inputs ]
    ]
;;
