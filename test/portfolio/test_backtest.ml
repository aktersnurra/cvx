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
let hold ~history:_ ~holdings ~drawdown:_ = holdings
let even ~history:_ ~holdings:_ ~drawdown:_ = [| 0.5; 0.5 |]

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
  let policy ~history ~holdings ~drawdown:_ =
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
  let all_in ~history:_ ~holdings:_ ~drawdown:_ = [| 1. |] in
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
  let third ~history:_ ~holdings:_ ~drawdown:_ = [| 0.3; 0. |] in
  let steps = Backtest.run ~initial:[| 0.; 0. |] ~policy:third returns in
  close "return on the part invested" 0.03 steps.(0).return;
  close "value" 1.03 steps.(0).value
;;

(* A policy sees the periods before the one it decides for, and no more. *)
let test_no_looking_ahead () =
  let seen = ref [] in
  let policy ~history ~holdings ~drawdown:_ =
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
  let short ~history:_ ~holdings:_ ~drawdown:_ = [| -1.; 2. |] in
  let steps =
    Backtest.run ~initial:[| 0.; 1. |] ~policy:short [| [| 1.; 0. |]; [| 0.; 0. |] |]
  in
  Alcotest.(check int) "stops" 1 (Array.length steps);
  close "nothing left" 0. steps.(0).value;
  close "all of it" 1. (Backtest.summary steps).max_drawdown;
  (* More than everything cannot be lost: three times short, the weights
     alone would give a return of -3. *)
  let shorter ~history:_ ~holdings:_ ~drawdown:_ = [| -3.; 4. |] in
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

(* The policy is told how far the value is below its highest so far. One
   asset, all in: 1.1, then 0.55, then 0.66, with a cost of 1% of the value
   for the first purchase. *)
let test_drawdown_seen () =
  let rises = [| [| 0.10 |]; [| -0.50 |]; [| 0.20 |]; [| 1.00 |] |] in
  let seen = ref [] in
  let policy ~history:_ ~holdings:_ ~drawdown =
    seen := drawdown :: !seen;
    [| 1. |]
  in
  let steps =
    Backtest.run
      ~cost:(fun trades -> 0.01 *. Float.abs trades.(0))
      ~initial:[| 0. |]
      ~policy
      rises
  in
  close_arr "in weights" [| 0.; 0.; 0.5; 0.4 |] (Array.of_list (List.rev !seen));
  close "the value" (1.09 *. 0.5 *. 1.2 *. 2.) steps.(3).value;
  seen := [];
  ignore
    (Backtest.run_shares
       ~cash:1000.
       ~policy
       [| [| 10. |]; [| 11. |]; [| 5.5 |]; [| 6.6 |]; [| 13.2 |] |]);
  close_arr "in shares" [| 0.; 0.; 0.5; 0.4 |] (Array.of_list (List.rev !seen))
;;

(* At the limit less a cushion the risk aversion is the first one times the
   limit over the cushion. *)
let test_drawdown_aversion () =
  let at ?least_cushion drawdown =
    Risk.drawdown_aversion ?least_cushion ~limit:0.2 ~drawdown 5.
  in
  close "at a high" 5. (at 0.);
  close "half of the limit" 10. (at 0.1);
  close "three quarters" 20. (at 0.15);
  close "at the limit" 500. (at 0.2);
  close "past the limit" 500. (at 0.6);
  close "a cushion of choice" 50. (at ~least_cushion:0.02 0.3)
;;

(* Whole shares, cut towards zero: 5000 / 333 = 15.01, 3000 / 50 = 60,
   2000 / 7 = 285.7 and -1000 / 333 = -3.003. *)
let test_shares () =
  Alcotest.(check (array int))
    "cut towards zero"
    [| 15; 60; 285; -3 |]
    (Shares.of_weights
       ~value:10_000.
       ~prices:[| 333.; 50.; 7.; 333. |]
       [| 0.5; 0.3; 0.2; -0.1 |])
;;

(* The weights of a holding give the holding back, whatever the rounding of
   the division did, and no position is larger than its target. *)
let shares_round_trip tc =
  let n = draw tc ~label:"assets" (integers ~min_value:1 ~max_value:6 ()) in
  let prices =
    Array.init n (fun _ ->
      draw tc ~label:"price" (floats ~min_value:0.01 ~max_value:50_000. ()))
  in
  let held =
    Array.init n (fun _ ->
      draw tc ~label:"shares" (integers ~min_value:(-100_000) ~max_value:100_000 ()))
  in
  let cash = draw tc ~label:"cash" (floats ~min_value:1. ~max_value:1e7 ()) in
  let worth = ref cash in
  Array.iteri
    (fun i s -> worth := !worth +. Float.abs (float_of_int s *. prices.(i)))
    held;
  let value = !worth in
  let weights = Array.mapi (fun i s -> float_of_int s *. prices.(i) /. value) held in
  require
    tc
    ~msg:"the weights of a holding give the holding back"
    (Shares.of_weights ~value ~prices weights = held);
  let target =
    Array.init n (fun _ ->
      draw tc ~label:"weight" (floats ~min_value:(-2.) ~max_value:2. ()))
  in
  Array.iteri
    (fun i s ->
       let position = float_of_int s *. prices.(i)
       and wanted = target.(i) *. value in
       require
         tc
         ~msg:
           (Printf.sprintf
              "asset %d: a position of %g for a target of %g"
              i
              position
              wanted)
         (Float.abs position <= Float.abs wanted *. (1. +. 1e-9)
          && position *. wanted >= 0.))
    (Shares.of_weights ~value ~prices target)
;;

let prices = [| [| 100.; 20. |]; [| 110.; 20. |]; [| 55.; 25. |] |]
let broker ~asset:_ ~value = Float.max 10. (0.0025 *. value)

(* 10,000 in cash, 40% to each asset, and a fee of 0.25% with a least fee of
   10 for each order.
   - First prices: 40 and 200 shares for 4000 each, two fees of 10, and 1980
     is left. Then 40 * 110 + 200 * 20 + 1980 = 10380.
   - 40% of 10380 is 4152: 37 shares of 110 and 207 of 20. Sell 3 for 330,
     buy 7 for 140, two fees of 10: 1980 + 330 - 140 - 20 = 2150 in cash.
     Then 37 * 55 + 207 * 25 + 2150 = 9360. *)
let test_run_shares () =
  let steps =
    Backtest.run_shares
      ~fee:broker
      ~cash:10_000.
      ~policy:(fun ~history:_ ~holdings:_ ~drawdown:_ -> [| 0.4; 0.4 |])
      prices
  in
  Alcotest.(check int) "a step per period" 2 (Array.length steps);
  let first = steps.(0)
  and second = steps.(1) in
  Alcotest.(check (array int)) "first shares" [| 40; 200 |] first.shares;
  Alcotest.(check (array int)) "first orders" [| 40; 200 |] first.orders;
  close "first fees" 20. first.fees;
  close "first cash" 1980. first.cash;
  close "first cost" 0.002 first.step.cost;
  close_arr "first weights" [| 4000. /. 9980.; 4000. /. 9980. |] first.step.weights;
  close "first return" 0.038 first.step.return;
  close "first value" 1.038 first.step.value;
  Alcotest.(check (array int)) "second shares" [| 37; 207 |] second.shares;
  Alcotest.(check (array int)) "second orders" [| -3; 7 |] second.orders;
  close "second fees" 20. second.fees;
  close "second cash" 2150. second.cash;
  close_arr
    "second trades"
    [| (4070. /. 10360.) -. (4400. /. 10380.); (4140. /. 10360.) -. (4000. /. 10380.) |]
    second.step.trades;
  close "second return" ((9360. /. 10380.) -. 1.) second.step.return;
  close "final value" 0.936 second.step.value;
  let s =
    Backtest.summary (Array.map (fun (a : Backtest.account_step) -> a.step) steps)
  in
  close "total return" (-0.064) s.total_return;
  close "costs" (0.002 +. (20. /. 10380.)) s.costs
;;

(* The policy sees the returns of the prices, and the weights of what it
   holds. Holding on places no order and pays no fee. *)
let test_run_shares_holding () =
  let awkward =
    [| [| 33.37; 7.13 |]; [| 35.01; 6.99 |]; [| 34.2; 7.31 |]; [| 36.6; 7.4 |] |]
  in
  let seen = ref [] in
  let steps =
    Backtest.run_shares
      ~fee:broker
      ~cash:12_345.67
      ~policy:(fun ~history ~holdings ~drawdown:_ ->
        seen := (history, holdings) :: !seen;
        if Array.length history = 0 then [| 0.45; 0.5 |] else holdings)
      awkward
  in
  Alcotest.(check int) "a step per period" 3 (Array.length steps);
  Array.iteri
    (fun t (a : Backtest.account_step) ->
       if t > 0
       then (
         Alcotest.(check (array int)) "no order" [| 0; 0 |] a.orders;
         Alcotest.(check (array int)) "the same shares" steps.(0).shares a.shares;
         close "no fee" 0. a.fees))
    steps;
  let history, holdings = List.hd !seen in
  close_arr
    "the returns before the last period"
    [| (35.01 /. 33.37) -. 1.; (6.99 /. 7.13) -. 1. |]
    history.(0);
  Alcotest.(check int) "two returns seen" 2 (Array.length history);
  let a = steps.(1) in
  let worth =
    (float_of_int a.shares.(0) *. 34.2) +. (float_of_int a.shares.(1) *. 7.31) +. a.cash
  in
  close_arr
    "the weights held"
    [| float_of_int a.shares.(0) *. 34.2 /. worth
     ; float_of_int a.shares.(1) *. 7.31 /. worth
    |]
    holdings
;;

(* An account so large that a share is nothing is the backtest in weights. *)
let test_run_shares_of_a_large_account () =
  let policy ~history ~holdings:_ ~drawdown:_ =
    if Array.length history mod 2 = 0 then [| 0.3; 0.5 |] else [| 0.6; 0.1 |]
  in
  let returns =
    Array.init 2 (fun t ->
      Array.mapi (fun i p -> (prices.(t + 1).(i) /. p) -. 1.) prices.(t))
  in
  let in_weights = Backtest.run ~initial:[| 0.; 0. |] ~policy returns in
  let in_shares = Backtest.run_shares ~cash:1e12 ~policy prices in
  Array.iteri
    (fun t (a : Backtest.account_step) ->
       close "return" in_weights.(t).return a.step.return;
       close "value" in_weights.(t).value a.step.value;
       close_arr "weights" in_weights.(t).weights a.step.weights;
       close_arr "trades" in_weights.(t).trades a.step.trades)
    in_shares
;;

(* Ten shares sold short at 100 and worth 250 a period later: the account
   has 2000 in cash and owes 2500. *)
let test_run_shares_ruin () =
  let steps =
    Backtest.run_shares
      ~cash:1000.
      ~policy:(fun ~history:_ ~holdings:_ ~drawdown:_ -> [| -1. |])
      [| [| 100. |]; [| 250. |]; [| 100. |] |]
  in
  Alcotest.(check int) "the run ends" 1 (Array.length steps);
  Alcotest.(check (array int)) "short" [| -10 |] steps.(0).shares;
  close "cash" 2000. steps.(0).cash;
  close "return" (-1.) steps.(0).step.return;
  close "value" 0. steps.(0).step.value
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
      ~policy:(fun ~history:_ ~holdings:_ ~drawdown:_ -> [| 1. |])
      returns);
  rejected "a policy that returns no number" (fun () ->
    Backtest.run
      ~initial:[| 0.5; 0.5 |]
      ~policy:(fun ~history:_ ~holdings:_ ~drawdown:_ -> [| Float.nan; 1. |])
      returns);
  rejected "initial weights that are no numbers" (fun () ->
    Backtest.run
      ~initial:[| Float.nan; 0.5 |]
      ~policy:(fun ~history:_ ~holdings:_ ~drawdown:_ -> [| 0.5; 0.5 |])
      returns);
  rejected "a negative cost" (fun () ->
    Backtest.run ~cost:(fun _ -> -0.1) ~initial:[| 0.5; 0.5 |] ~policy:hold returns);
  rejected "a summary of nothing" (fun () -> Backtest.summary [||]);
  let aversion ?least_cushion ?(limit = 0.2) ?(drawdown = 0.1) gamma () =
    Risk.drawdown_aversion ?least_cushion ~limit ~drawdown gamma
  in
  rejected "no risk aversion for a drawdown" (aversion 0.);
  rejected "a drawdown limit of zero" (aversion ~limit:0. 5.);
  rejected "a drawdown limit of one" (aversion ~limit:1. 5.);
  rejected "a drawdown below zero" (aversion ~drawdown:(-0.1) 5.);
  rejected "a cushion of zero" (aversion ~least_cushion:0. 5.);
  let shares ?(value = 100.) ?(prices = [| 10.; 20. |]) w () =
    Shares.of_weights ~value ~prices w
  in
  rejected "shares for no value" (shares ~value:0. [| 0.5; 0.5 |]);
  rejected "a price of zero" (shares ~prices:[| 10.; 0. |] [| 0.5; 0.5 |]);
  rejected "a weight per price" (shares [| 0.5 |]);
  rejected "a weight that is not a number" (shares [| 0.5; Float.nan |]);
  let run ?fee ?(cash = 1000.) ?(policy = even) p () =
    Backtest.run_shares ?fee ~cash ~policy p
  in
  rejected "one row of prices" (run [| [| 100.; 20. |] |]);
  rejected "no cash" (run ~cash:0. prices);
  rejected "a price below zero" (run [| [| 100.; 20. |]; [| 100.; -1. |] |]);
  rejected "rows of prices of different lengths" (run [| [| 100.; 20. |]; [| 100. |] |]);
  rejected "a negative fee" (run ~fee:(fun ~asset:_ ~value:_ -> -1.) prices);
  rejected
    "a policy with a weight too few, in shares"
    (run ~policy:(fun ~history:_ ~holdings:_ ~drawdown:_ -> [| 1. |]) prices)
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
        ; case "the drawdown the policy sees" test_drawdown_seen
        ; case "risk aversion for a drawdown" test_drawdown_aversion
        ] )
    ; ( "in shares"
      , [ case "whole shares" test_shares
        ; case "the holding back" (fun () -> run_hegel_test shares_round_trip)
        ; case "orders, fees and cash" test_run_shares
        ; case "holding on" test_run_shares_holding
        ; case "a large account" test_run_shares_of_a_large_account
        ; case "ruin" test_run_shares_ruin
        ] )
    ; ( "properties"
      , [ case "buy and hold compounds" (fun () -> run_hegel_test buy_and_hold_compounds)
        ] )
    ; "inputs", [ case "rejected" test_inputs ]
    ]
;;
