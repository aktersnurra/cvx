(* Three portfolio problems on made-up numbers: an efficient frontier from
   one compiled problem, the least tail risk on scenarios, and a few periods
   of multi-period trading with costs. *)

(* [Cvx.Syntax] is opened only where a problem is written: it gives [+],
   [-] and [*] to expressions, and takes them from numbers. *)

open Cvx
open Portfolio

let ok = function
  | Ok x -> x
  | Error e -> failwith (error_to_string e)
;;

let show w = String.concat " " (Array.to_list (Array.map (Printf.sprintf "%6.3f") w))

(* Three assets: volatilities 10%, 20% and 30%, correlations 0.3. *)
let mu = [| 0.04; 0.07; 0.10 |]

let sigma =
  psd
    [| [| 0.0100; 0.0060; 0.0090 |]
     ; [| 0.0060; 0.0400; 0.0180 |]
     ; [| 0.0090; 0.0180; 0.0900 |]
    |]
;;

let frontier () =
  let w = var ~name:"w" 3 in
  let gamma = Nonneg.param "gamma" in
  let problem =
    let open Syntax in
    maximize
      (Return.expected mu w - (gamma * Risk.variance sigma w))
      ~subject_to:[ Limit.budget w; Limit.long_only w ]
  in
  let compiled = compile ~solver:(Cvx_osqp.solver ()) problem in
  print_endline "risk aversion   weights                 return   volatility";
  List.iter
    (fun g ->
       let sol = solve compiled ~params:[ Nonneg.bind gamma g ] |> ok in
       Printf.printf
         "%13g   %s   %6.3f   %6.3f\n"
         g
         (show (Solution.value sol w))
         (Solution.value sol (Return.expected mu w)).(0)
         (Solution.value sol (Risk.volatility sigma w)).(0))
    [ 0.5; 2.; 8.; 32. ]
;;

(* Six equally likely scenarios of the three returns. *)
let scenarios =
  [| [| 0.02; 0.05; 0.12 |]
   ; [| 0.01; -0.03; -0.10 |]
   ; [| 0.00; 0.04; 0.08 |]
   ; [| 0.01; 0.02; -0.02 |]
   ; [| -0.01; -0.06; -0.15 |]
   ; [| 0.02; 0.06; 0.20 |]
  |]
;;

let tail_risk () =
  let w = var ~name:"w" 3 in
  let losses = neg (Return.scenarios scenarios w) in
  let problem =
    minimize
      (Risk.cvar ~level:0.8 losses)
      ~subject_to:
        [ Limit.budget w
        ; Limit.long_only w
        ; Limit.return (Return.expected mu w) ~at_least:0.06
        ]
  in
  let sol = compile ~solver:(Cvx_scs.solver ()) problem |> solve |> ok in
  let realized = Solution.value sol losses in
  Printf.printf
    "\nleast CVaR for a return of 6%%: weights %s, CVaR %.4f, worst loss %.4f\n"
    (show (Solution.value sol w))
    (Risk.Value.cvar ~level:0.8 realized)
    (Risk.Value.worst_case realized)
;;

let trading () =
  let horizon = 4 in
  let plan =
    Multi_period.create
      ~assets:3
      ~horizon
      ~penalty:(fun ~period:_ ~weights ~trades ->
        let open Syntax in
        (nonneg 4. * Risk.variance sigma weights)
        + Cost.linear ~rate:[| 0.001; 0.002; 0.004 |] trades
        + Cost.quadratic ~rate:[| 0.05; 0.05; 0.05 |] trades)
      ~limits:(fun ~period:_ ~weights ~trades:_ -> [ Limit.long_only weights ])
      ()
  in
  let compiled = compile ~solver:(Cvx_osqp.solver ()) (Multi_period.problem plan) in
  (* The forecast for the third asset fades from 10% to 4% over the run. *)
  let forecast step =
    [| 0.04; 0.07; Float.max 0.04 (0.10 -. (0.015 *. float_of_int step)) |]
  in
  let holdings = ref [| 1.; 0.; 0. |]
  and previous = ref None in
  print_endline "\nstep   trade                   holdings after";
  for step = 0 to 5 do
    let forecasts = Array.init horizon (fun ahead -> forecast (step + ahead)) in
    let sol =
      solve
        compiled
        ?warm_start:(Option.map (Multi_period.shifted plan) !previous)
        ~params:(Multi_period.bind plan ~holdings:!holdings ~forecasts)
      |> ok
    in
    holdings := (Multi_period.plan plan sol).(0);
    Printf.printf
      "%4d   %s   %s\n"
      step
      (show (Multi_period.first_trade plan sol))
      (show !holdings);
    previous := Some sol
  done
;;

(* A backtest. Each period the mean and covariance are estimated from the
   last twelve periods and one compiled problem is solved with them; the
   policy only ever sees the past. The returns are made up: a common factor
   and noise, from a fixed generator so that the run repeats. *)
let backtest () =
  let state = ref 12345 in
  let noise () =
    (* Twelve uniform numbers summed: near enough a normal one. *)
    let sum = ref 0. in
    for _ = 1 to 12 do
      state := ((!state * 1103515245) + 12345) land 0x3fffffff;
      sum := !sum +. (float_of_int !state /. 1073741824.)
    done;
    !sum -. 6.
  in
  let history =
    Array.init 60 (fun _ ->
      let market = 0.005 +. (0.03 *. noise ()) in
      [| 0.001
       ; 0.004 +. (0.5 *. market) +. (0.01 *. noise ())
       ; 0.006 +. (1.2 *. market) +. (0.02 *. noise ())
      |])
  in
  let w = var ~name:"w" 3 in
  let forecast = param "forecast" 3
  and holdings = param "holdings" 3 in
  let covariance = Risk.Covariance.create 3 in
  let rate = [| 0.; 0.002; 0.002 |] in
  let problem =
    let open Syntax in
    maximize
      (Return.expected_param forecast w
       - (nonneg 5. * Risk.Covariance.variance covariance w)
       - Cost.linear ~rate (w - holdings))
      ~subject_to:[ Limit.budget w; Limit.long_only w ]
  in
  let compiled =
    compile
      ~solver:
        (Cvx_osqp.solver
           ~settings:
             { Cvx_osqp.default_settings with
               eps_abs = 1e-7
             ; eps_rel = 1e-7
             ; polishing = true
             ; max_iter = 100_000
             }
           ())
      problem
  in
  let window = 12 in
  let policy ~history ~holdings:held ~drawdown:_ =
    let seen = Array.length history in
    if seen < window
    then held
    else (
      let recent = Array.sub history (seen - window) window in
      let sigma = Estimate.shrink ~intensity:0.2 (Estimate.covariance recent) in
      match
        solve
          compiled
          ~params:
            (bind forecast (Estimate.mean recent)
             :: bind holdings held
             :: Risk.Covariance.bind covariance sigma)
      with
      | Ok sol -> Solution.value sol w
      (* Nothing to trade on: stay put. *)
      | Error _ -> held)
  in
  let cost z = (evaluate (Cost.linear ~rate (vec z))).(0) in
  let report name steps =
    let s = Backtest.summary ~periods_per_year:12. steps in
    Printf.printf
      "%-14s return %6.1f%%  Sharpe %5.2f  largest fall %5.1f%%  turnover %5.1f%%  costs \
       %5.2f%%\n"
      name
      (100. *. s.total_return)
      s.sharpe
      (100. *. s.max_drawdown)
      (100. *. s.turnover)
      (100. *. s.costs)
  in
  let cash = [| 1.; 0.; 0. |] in
  print_endline "\nbacktest over 60 periods";
  report "optimized" (Backtest.run ~cost ~initial:cash ~policy history);
  report
    "equal weights"
    (Backtest.run
       ~cost
       ~initial:cash
       ~policy:(fun ~history:_ ~holdings:_ ~drawdown:_ ->
         [| 1. /. 3.; 1. /. 3.; 1. /. 3. |])
       history)
;;

let () =
  frontier ();
  tail_risk ();
  trading ();
  backtest ()
;;
