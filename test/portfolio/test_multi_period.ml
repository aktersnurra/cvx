(* Multi-period trading: closed forms where the periods separate, a case
   where looking ahead changes the first trade, and re-solving a compiled
   problem against compiling afresh. *)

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
let conic = [ "SCS", scs ]

let ok = function
  | Ok x -> x
  | Error e -> Alcotest.failf "unexpected error: %s" (Cvx.error_to_string e)
;;

let close_arr = Alcotest.(check (array (float 1e-4)))
let close_plan = Alcotest.(check (array (array (float 1e-4))))

let solved solver (m : Multi_period.t) ~holdings ~forecasts =
  Cvx.compile ~solver (Multi_period.problem m)
  |> Cvx.solve ~params:(Multi_period.bind m ~holdings ~forecasts)
  |> ok
;;

(* Sigma = [4 1; 1 2], inverse [2 -1; -1 4] / 7. *)
let sigma = Cvx.psd [| [| 4.; 1. |]; [| 1.; 2. |] |]

(* Maximize mu'w - g w'Sigma w with 1'w = 1: w = inverse (mu - l 1) / 2g
   with l = (1' inverse mu - 2g) / (1' inverse 1). *)
let mean_variance g mu =
  let a0 = ((2. *. mu.(0)) -. mu.(1)) /. 7.
  and a1 = ((4. *. mu.(1)) -. mu.(0)) /. 7. in
  let l = (a0 +. a1 -. (2. *. g)) *. 7. /. 4. in
  [| (a0 -. (l /. 7.)) /. (2. *. g); (a1 -. (3. *. l /. 7.)) /. (2. *. g) |]
;;

(* With nothing charged for trading, each period is its own problem, here
   with a risk aversion of 1, 2 and 4 in turn. *)
let test_periods_separate () =
  let forecasts = [| [| 0.1; 0.2 |]; [| 0.2; 0.1 |]; [| 0.; 0.3 |] |] in
  let gammas = [| 1.; 2.; 4. |] in
  let m =
    Multi_period.create
      ~assets:2
      ~horizon:3
      ~penalty:(fun ~period ~weights ~trades:_ ->
        Cvx.scale_nonneg (Cvx.nonneg gammas.(period)) (Risk.variance sigma weights))
      ()
  in
  close_arr
    "the formula at (0.1, 0.2)"
    [| 0.2375; 0.7625 |]
    (mean_variance 1. forecasts.(0));
  List.iter
    (fun (name, solver) ->
       let sol = solved solver m ~holdings:[| 0.5; 0.5 |] ~forecasts in
       close_plan
         name
         (Array.mapi (fun t mu -> mean_variance gammas.(t) mu) forecasts)
         (Multi_period.plan m sol);
       close_arr
         (name ^ " first trade")
         [| 0.2375 -. 0.5; 0.7625 -. 0.5 |]
         (Multi_period.first_trade m sol))
    both
;;

(* A risky asset and cash, starting in cash, with 0.01 charged per unit
   traded on each side: moving across costs 0.02. A forecast of 0.001 now is
   not worth that. With 0.05 to come next period it is, and since the cost
   is paid once either way the move is made now, to earn the 0.001 too. With
   only 0.015 to come the two periods together earn 0.016, and nothing is
   traded. *)
let test_looking_ahead () =
  let trading ~period:_ ~weights:_ ~trades = Cost.linear ~rate:[| 0.01; 0.01 |] trades in
  let long_only ~period:_ ~weights ~trades:_ = [ Limit.long_only weights ] in
  let m horizon =
    Multi_period.create ~assets:2 ~horizon ~penalty:trading ~limits:long_only ()
  in
  let cash = [| 0.; 1. |] in
  List.iter
    (fun (name, solver) ->
       let two = m 2 in
       let sol =
         solved solver two ~holdings:cash ~forecasts:[| [| 0.001; 0. |]; [| 0.05; 0. |] |]
       in
       close_plan
         (name ^ ", worth moving")
         [| [| 1.; 0. |]; [| 1.; 0. |] |]
         (Multi_period.plan two sol);
       close_arr (name ^ ", the trade") [| 1.; -1. |] (Multi_period.first_trade two sol))
    both;
  (* Nothing is traded in these two: see the note on OSQP. *)
  List.iter
    (fun (name, solver) ->
       let two = m 2 in
       let sol =
         solved
           solver
           two
           ~holdings:cash
           ~forecasts:[| [| 0.001; 0. |]; [| 0.015; 0. |] |]
       in
       close_plan
         (name ^ ", not worth moving")
         [| cash; cash |]
         (Multi_period.plan two sol);
       let one = m 1 in
       let sol = solved solver one ~holdings:cash ~forecasts:[| [| 0.001; 0. |] |] in
       close_plan (name ^ ", one period at a time") [| cash |] (Multi_period.plan one sol))
    conic
;;

(* One period ahead is the single-period problem. *)
let test_one_period () =
  let open Cvx in
  let open Syntax in
  let holdings = [| 0.5; 0.5 |]
  and mu = [| 0.1; 0.2 |] in
  let rate = [| 0.02; 0.02 |] in
  let m =
    Multi_period.create
      ~assets:2
      ~horizon:1
      ~penalty:(fun ~period:_ ~weights ~trades ->
        (nonneg 1. * Risk.variance sigma weights) + Cost.quadratic ~rate trades)
      ()
  in
  let w = var 2 in
  let single =
    maximize
      (Return.expected mu w
       - (nonneg 1. * Risk.variance sigma w)
       - Cost.quadratic ~rate (w - vec holdings))
      ~subject_to:[ Limit.budget w ]
  in
  List.iter
    (fun (name, solver) ->
       let expected = Solution.value (compile ~solver single |> solve |> ok) w in
       let sol = solved solver m ~holdings ~forecasts:[| mu |] in
       close_plan name [| expected |] (Multi_period.plan m sol))
    both
;;

(* Trading period after period: one compiled problem given new holdings and
   forecasts each time, against a problem compiled afresh each time. *)
let test_receding_horizon () =
  let penalty ~period:_ ~weights ~trades =
    Cvx.add
      (Cvx.scale_nonneg (Cvx.nonneg 2.) (Risk.variance sigma weights))
      (Cost.quadratic ~rate:[| 0.5; 0.5 |] trades)
  in
  let create () = Multi_period.create ~assets:2 ~horizon:3 ~penalty () in
  let forecast step =
    [| 0.1 +. (0.05 *. float_of_int step); 0.2 -. (0.03 *. float_of_int step) |]
  in
  List.iter
    (fun (name, solver) ->
       let m = create () in
       let compiled = Cvx.compile ~solver (Multi_period.problem m) in
       let holdings = ref [| 1.; 0. |]
       and previous = ref None in
       for step = 0 to 3 do
         let forecasts = Array.init 3 (fun ahead -> forecast (step + ahead)) in
         let sol =
           Cvx.solve
             ?warm_start:(Option.map (Multi_period.shifted m) !previous)
             ~params:(Multi_period.bind m ~holdings:!holdings ~forecasts)
             compiled
           |> ok
         in
         let fresh = create () in
         let reference = solved solver fresh ~holdings:!holdings ~forecasts in
         close_plan
           (Printf.sprintf "%s, step %d" name step)
           (Multi_period.plan fresh reference)
           (Multi_period.plan m sol);
         previous := Some sol;
         holdings := (Multi_period.plan m sol).(0)
       done)
    both
;;

(* The plan moved one period on, as the place to start the next solve from:
   what was planned for the second period is now the first, and the last
   period is repeated. *)
let test_shifted () =
  let m =
    Multi_period.create
      ~assets:2
      ~horizon:3
      ~penalty:(fun ~period:_ ~weights ~trades:_ -> Risk.variance sigma weights)
      ()
  in
  let sol =
    solved
      scs
      m
      ~holdings:[| 0.5; 0.5 |]
      ~forecasts:[| [| 0.1; 0.2 |]; [| 0.2; 0.1 |]; [| 0.; 0.3 |] |]
  in
  let plan = Multi_period.plan m sol in
  Alcotest.(check (array (array (float 0.))))
    "moved on"
    [| plan.(1); plan.(2); plan.(2) |]
    (Multi_period.plan m (Multi_period.shifted m sol))
;;

(* A target for the end of the horizon, and limits by period. *)
let test_limits () =
  let target = [| 0.3; 0.7 |] in
  let limits ~period ~weights ~trades =
    Limit.turnover trades ~at_most:0.1
    ::
    (if period = 2
     then [ Cvx.Constraint.named "target" (Cvx.eq weights (Cvx.vec target)) ]
     else [])
  in
  let m =
    Multi_period.create
      ~assets:2
      ~horizon:3
      ~penalty:(fun ~period:_ ~weights:_ ~trades ->
        Cost.quadratic ~rate:[| 1.; 1. |] trades)
      ~limits
      ()
  in
  let flat = [| [| 0.; 0. |]; [| 0.; 0. |]; [| 0.; 0. |] |] in
  (* From (0.6, 0.4), 0.3 has to move in three periods of at most 0.1. *)
  List.iter
    (fun (name, solver) ->
       let sol = solved solver m ~holdings:[| 0.6; 0.4 |] ~forecasts:flat in
       close_plan
         name
         [| [| 0.5; 0.5 |]; [| 0.4; 0.6 |]; target |]
         (Multi_period.plan m sol))
    both;
  (* From (0.7, 0.3) it cannot be done, and the report says what is in the
     way. *)
  match
    Cvx.compile ~solver:scs (Multi_period.problem m)
    |> Cvx.solve ~params:(Multi_period.bind m ~holdings:[| 0.7; 0.3 |] ~forecasts:flat)
  with
  | Error (Infeasible names) ->
    List.iter
      (fun name ->
         Alcotest.(check bool)
           (name ^ " in " ^ String.concat "; " names)
           true
           (List.mem name names))
      [ "turnover"; "target" ]
  | _ -> Alcotest.fail "expected Infeasible"
;;

(* A trade is the new weight less the old. Asset 1 is the one to hold, and
   at most 0.1 of asset 0 may be sold a period: 0.5 becomes 0.4, then 0.3. *)
let test_trade_direction () =
  let limits ~period:_ ~weights ~trades =
    [ Limit.long_only weights; Cvx.ge (Cvx.index trades 0) (Cvx.const (-0.1)) ]
  in
  let m = Multi_period.create ~assets:2 ~horizon:2 ~limits () in
  List.iter
    (fun (name, solver) ->
       let sol =
         solved
           solver
           m
           ~holdings:[| 0.5; 0.5 |]
           ~forecasts:[| [| 0.; 0.1 |]; [| 0.; 0.1 |] |]
       in
       close_plan name [| [| 0.4; 0.6 |]; [| 0.3; 0.7 |] |] (Multi_period.plan m sol);
       close_arr (name ^ " first trade") [| -0.1; 0.1 |] (Multi_period.first_trade m sol))
    both
;;

(* Costs paid out of the portfolio: what is bought and what it costs to
   trade come out of what is sold, so the weights sum to less than one after
   a trade. A risky asset that costs 0.01 per unit traded, and cash that
   costs nothing. Buying x takes 1.01 x of cash, so all the cash buys
   1 / 1.01. Selling it again the period after returns 0.99 of it. *)
let test_costs_paid_from_the_portfolio () =
  let costs ~period:_ ~weights:_ ~trades = Cost.linear ~rate:[| 0.01; 0. |] trades in
  let limits ~period:_ ~weights ~trades:_ = [ Limit.long_only weights ] in
  let cash = [| 0.; 1. |] in
  let bought = 1. /. 1.01 in
  List.iter
    (fun (name, solver) ->
       let one = Multi_period.create ~assets:2 ~horizon:1 ~costs ~limits () in
       let sol = solved solver one ~holdings:cash ~forecasts:[| [| 0.1; 0. |] |] in
       close_plan (name ^ ", bought") [| [| bought; 0. |] |] (Multi_period.plan one sol);
       let two = Multi_period.create ~assets:2 ~horizon:2 ~costs ~limits () in
       let sol =
         solved solver two ~holdings:cash ~forecasts:[| [| 0.1; 0. |]; [| 0.; 0.1 |] |]
       in
       close_plan
         (name ^ ", bought and sold")
         [| [| bought; 0. |]; [| 0.; 0.99 *. bought |] |]
         (Multi_period.plan two sol))
    both;
  (* Nothing worth buying: nothing is traded, and nothing is paid. Cash
     earns nothing, and still none of it is given away, though the budget is
     an inequality: what is left at the end counts. *)
  let one = Multi_period.create ~assets:2 ~horizon:1 ~costs ~limits () in
  let sol = solved scs one ~holdings:cash ~forecasts:[| [| -0.1; 0. |] |] in
  close_plan "nothing bought" [| cash |] (Multi_period.plan one sol);
  (* A forecast of 0.005 does not pay for a cost of 0.01: buying x would
     earn 0.005 x and cost 0.01 x. Over two periods it earns 0.01 x and
     selling is not forced, so it is exactly not worth it either; at 0.006
     a period it is, by 0.002 x. *)
  let sol = solved scs one ~holdings:cash ~forecasts:[| [| 0.005; 0. |] |] in
  close_plan "the cost is more than the gain" [| cash |] (Multi_period.plan one sol);
  let two = Multi_period.create ~assets:2 ~horizon:2 ~costs ~limits () in
  let sol =
    solved scs two ~holdings:cash ~forecasts:[| [| 0.006; 0. |]; [| 0.006; 0. |] |]
  in
  close_plan
    "worth it over two periods"
    [| [| bought; 0. |]; [| bought; 0. |] |]
    (Multi_period.plan two sol)
;;

let raises f =
  match f () with
  | _ -> false
  | exception Invalid_argument _ -> true
;;

let test_inputs () =
  let rejected name f = Alcotest.(check bool) name true (raises f) in
  rejected "no periods" (fun () -> Multi_period.create ~assets:2 ~horizon:0 ());
  rejected "no assets" (fun () -> Multi_period.create ~assets:0 ~horizon:2 ());
  let m = Multi_period.create ~assets:2 ~horizon:2 () in
  let row = [| 0.; 0. |] in
  rejected "a forecast per period" (fun () ->
    Multi_period.bind m ~holdings:row ~forecasts:[| row |]);
  rejected "a forecast per asset" (fun () ->
    Multi_period.bind m ~holdings:row ~forecasts:[| row; [| 0. |] |]);
  rejected "a holding per asset" (fun () ->
    Multi_period.bind m ~holdings:[| 1. |] ~forecasts:[| row; row |])
;;

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run
    "Multi-period"
    [ ( "plans"
      , [ case "periods separate without costs" test_periods_separate
        ; case "looking ahead" test_looking_ahead
        ; case "one period" test_one_period
        ; case "receding horizon" test_receding_horizon
        ; case "shifted plan" test_shifted
        ; case "limits and a target" test_limits
        ; case "trade direction" test_trade_direction
        ; case "costs paid from the portfolio" test_costs_paid_from_the_portfolio
        ] )
    ; "inputs", [ case "rejected" test_inputs ]
    ]
;;
