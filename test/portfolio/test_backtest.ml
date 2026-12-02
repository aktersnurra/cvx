(* Running a policy over a history of returns: the bookkeeping by hand, and
   what must hold for any history. *)

open Hegel
open Hegel.Generators
open Cvx_test_support
open Gen
open Portfolio

let close = Alcotest.(check (float 1e-9))
let close_arr = Alcotest.(check (array (float 1e-9)))

(* The first asset gains 10% and then loses half; the second is cash. *)
let returns = [| [| 0.10; 0. |]; [| -0.50; 0. |] |]
let hold ~history:_ ~holdings = holdings
let even ~history:_ ~holdings:_ = [| 0.5; 0.5 |]

(* Half in each and left alone: 0.5 * 1.1 * 0.5 + 0.5 = 0.775. After the
   first period the value is 1.05 and the first asset is 0.55 of it. *)
let test_buy_and_hold () =
  let steps = Backtest.run ~initial:[| 0.5; 0.5 |] ~policy:hold returns in
  Alcotest.(check int) "a step per period" 2 (Array.length steps);
  close_arr "first weights" [| 0.5; 0.5 |] steps.(0).weights;
  close "first return" 0.05 steps.(0).return;
  close "first value" 1.05 steps.(0).value;
  close_arr "drifted weights" [| 0.55 /. 1.05; 0.5 /. 1.05 |] steps.(1).weights;
  close_arr "nothing traded" [| 0.; 0. |] steps.(1).trades;
  close "second return" (-0.275 /. 1.05) steps.(1).return;
  close "final value" 0.775 steps.(1).value;
  let s = Backtest.summary steps in
  close "total return" (-0.225) s.total_return;
  close "largest fall" (0.275 /. 1.05) s.max_drawdown;
  close "turnover" 0. s.turnover;
  close "costs" 0. s.costs
;;

(* Back to half and half each period, at 1% of what is traded. In the second
   period 0.55 / 1.05 - 0.5 is sold and bought, 1/21 in all, costing 1/2100:
   the return is -0.25 - 1/2100. *)
let test_rebalancing_with_costs () =
  let cost z = 0.01 *. Array.fold_left (fun s v -> s +. Float.abs v) 0. z in
  let steps = Backtest.run ~cost ~initial:[| 0.5; 0.5 |] ~policy:even returns in
  close "nothing to trade at first" 0. steps.(0).cost;
  close_arr "second trades" [| -1. /. 42.; 1. /. 42. |] steps.(1).trades;
  close "second cost" (1. /. 2100.) steps.(1).cost;
  close "second return" (-0.25 -. (1. /. 2100.)) steps.(1).return;
  close "final value" (1.05 *. (0.75 -. (1. /. 2100.))) steps.(1).value;
  let s = Backtest.summary steps in
  close "turnover, the mean of half the trades" (1. /. 84.) s.turnover;
  close "costs" (1. /. 2100.) s.costs;
  close "mean return" ((0.05 -. 0.25 -. (1. /. 2100.)) /. 2.) s.mean_return
;;

(* The cost comes out of the value, and every position gives up its share of
   it: the weights after a period that had a cost still sum to one. Half and
   half over a period where the first asset halves becomes a third and two
   thirds, whatever was paid. *)
let test_weights_after_a_cost () =
  let cost z = 0.01 *. Array.fold_left (fun s v -> s +. Float.abs v) 0. z in
  let policy ~history ~holdings =
    if Array.length history = 1 then [| 0.5; 0.5 |] else holdings
  in
  let steps =
    Backtest.run
      ~cost
      ~initial:[| 0.5; 0.5 |]
      ~policy
      [| [| 0.10; 0. |]; [| -0.50; 0. |]; [| 0.; 0. |] |]
  in
  Alcotest.(check bool) "a cost was paid" true (steps.(1).cost > 0.);
  close_arr "held after it" [| 1. /. 3.; 2. /. 3. |] steps.(2).weights
;;

(* Returns of 10% and 30%: mean 0.2, standard deviation sqrt 0.02, and with
   four periods a year the ratio is doubled. *)
let test_summary () =
  let all_in ~history:_ ~holdings:_ = [| 1. |] in
  let steps = Backtest.run ~initial:[| 1. |] ~policy:all_in [| [| 0.1 |]; [| 0.3 |] |] in
  let s = Backtest.summary ~periods_per_year:4. steps in
  close "mean" 0.2 s.mean_return;
  close "volatility" (Float.sqrt 0.02) s.volatility;
  close "ratio" (2. *. 0.2 /. Float.sqrt 0.02) s.sharpe;
  close "total" 0.43 s.total_return;
  close "never fell" 0. s.max_drawdown
;;

(* What is not held is cash that earns nothing, and costs come out of it. *)
let test_partly_invested () =
  let third ~history:_ ~holdings:_ = [| 0.3; 0. |] in
  let steps = Backtest.run ~initial:[| 0.; 0. |] ~policy:third returns in
  close "return on the part invested" 0.03 steps.(0).return;
  close "value" 1.03 steps.(0).value
;;

(* A policy sees the periods before the one it decides for, and no more. *)
let test_no_looking_ahead () =
  let seen = ref [] in
  let policy ~history ~holdings =
    seen := history :: !seen;
    holdings
  in
  ignore (Backtest.run ~initial:[| 0.5; 0.5 |] ~policy returns);
  Alcotest.(check (list (array (array (float 0.)))))
    "histories"
    [ [||]; [| returns.(0) |] ]
    (List.rev !seen)
;;

(* Short the whole value of an asset that doubles: everything is lost, and the run ends
   there. *)
let test_ruin () =
  let short ~history:_ ~holdings:_ = [| -1.; 2. |] in
  let steps =
    Backtest.run ~initial:[| 0.; 1. |] ~policy:short [| [| 1.; 0. |]; [| 0.; 0. |] |]
  in
  Alcotest.(check int) "stops" 1 (Array.length steps);
  close "nothing left" 0. steps.(0).value;
  close "all of it" 1. (Backtest.summary steps).max_drawdown;
  (* More than everything cannot be lost: three times short, the weights
     alone would give a return of -3. *)
  let shorter ~history:_ ~holdings:_ = [| -3.; 4. |] in
  let steps = Backtest.run ~initial:[| 0.; 1. |] ~policy:shorter [| [| 1.; 0. |] |] in
  close "the return is the loss of everything" (-1.) steps.(0).return;
  close "and nothing is left" 0. steps.(0).value
;;

(* Left alone, each asset compounds on its own. *)
let buy_and_hold_compounds tc =
  let periods = draw tc ~label:"periods" (integers ~min_value:1 ~max_value:10 ()) in
  let assets = draw tc ~label:"assets" (integers ~min_value:1 ~max_value:4 ()) in
  let row label lo hi =
    draw
      tc
      ~label
      (lists (floats ~min_value:lo ~max_value:hi ()) ~min_size:assets ~max_size:assets ())
    |> Array.of_list
  in
  let r = Array.init periods (fun _ -> row "returns" (-0.9) 1.) in
  let raw = row "weights" 0.01 1. in
  let total = Array.fold_left ( +. ) 0. raw in
  let initial = Array.map (fun v -> v /. total) raw in
  let steps = Backtest.run ~initial ~policy:hold r in
  let expected = ref 0. in
  Array.iteri
    (fun i w ->
       expected
       := !expected +. (w *. Array.fold_left (fun g row -> g *. (1. +. row.(i))) 1. r))
    initial;
  let final = steps.(periods - 1).value in
  require
    tc
    ~msg:(Printf.sprintf "expected %.12g, got %.12g" !expected final)
    (Float.abs (final -. !expected) <= 1e-9 *. (1. +. !expected));
  Array.iter
    (fun (s : Backtest.step) ->
       require
         tc
         ~msg:"nothing is traded"
         (Array.for_all (fun z -> Float.abs z <= 1e-12) s.trades))
    steps
;;

let raises f =
  match f () with
  | _ -> false
  | exception Invalid_argument _ -> true
;;

let test_inputs () =
  let rejected name f = Alcotest.(check bool) name true (raises f) in
  rejected "no periods" (fun () -> Backtest.run ~initial:[| 1. |] ~policy:hold [||]);
  rejected "initial weights of another length" (fun () ->
    Backtest.run ~initial:[| 1. |] ~policy:hold returns);
  rejected "a row of another length" (fun () ->
    Backtest.run ~initial:[| 0.5; 0.5 |] ~policy:hold [| [| 0.1; 0. |]; [| 0.1 |] |]);
  rejected "a return below -1" (fun () ->
    Backtest.run ~initial:[| 0.5; 0.5 |] ~policy:hold [| [| -1.5; 0. |] |]);
  rejected "a policy that returns another length" (fun () ->
    Backtest.run
      ~initial:[| 0.5; 0.5 |]
      ~policy:(fun ~history:_ ~holdings:_ -> [| 1. |])
      returns);
  rejected "a policy that returns no number" (fun () ->
    Backtest.run
      ~initial:[| 0.5; 0.5 |]
      ~policy:(fun ~history:_ ~holdings:_ -> [| Float.nan; 1. |])
      returns);
  rejected "initial weights that are no numbers" (fun () ->
    Backtest.run
      ~initial:[| Float.nan; 0.5 |]
      ~policy:(fun ~history:_ ~holdings:_ -> [| 0.5; 0.5 |])
      returns);
  rejected "a negative cost" (fun () ->
    Backtest.run ~cost:(fun _ -> -0.1) ~initial:[| 0.5; 0.5 |] ~policy:hold returns);
  rejected "a summary of nothing" (fun () -> Backtest.summary [||])
;;

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run
    "Backtest"
    [ ( "by hand"
      , [ case "buy and hold" test_buy_and_hold
        ; case "rebalancing with costs" test_rebalancing_with_costs
        ; case "weights after a cost" test_weights_after_a_cost
        ; case "summary" test_summary
        ; case "partly invested" test_partly_invested
        ; case "no looking ahead" test_no_looking_ahead
        ; case "ruin" test_ruin
        ] )
    ; ( "properties"
      , [ case "buy and hold compounds" (fun () -> run_hegel_test buy_and_hold_compounds)
        ] )
    ; "inputs", [ case "rejected" test_inputs ]
    ]
;;
