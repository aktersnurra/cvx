(* The portfolio terms keep the curvature types of cvx.
   Usage: test_portfolio_typing.exe DIRECTORY_OF_CVX_CMI DIRECTORY_OF_PORTFOLIO_CMI *)

open Cvx_test_support

let prelude =
  {|
open Portfolio
let w = var 2
let mu = [| 0.1; 0.2 |]
let sigma = psd [| [| 4.; 1. |]; [| 1.; 2. |] |]
let losses = neg (Return.scenarios [| mu; mu |] w)
let factors = psd [| [| 1. |] |]
let factor_variance w =
  Risk.factor_variance ~loadings:[| [| 1. |]; [| 2. |] |] ~factor_cov:factors
    ~specific:[| 1.; 1. |] w
|}
;;

let type_error body = Typecheck.type_error (prelude ^ "let _ = " ^ body)

let accepted =
  [ "minimize variance", "minimize (Risk.variance sigma w)"
  ; "minimize volatility", "minimize (Risk.volatility sigma w)"
  ; "minimize factor variance", "minimize (factor_variance w)"
  ; "maximize return", "maximize (Return.expected mu w)"
  ; "minimize return", "minimize (Return.expected mu w)"
  ; ( "risk-adjusted return"
    , "maximize (sub (Return.expected mu w) (scale_nonneg (Nonneg.param \"g\") \
       (Risk.variance sigma w)))" )
  ; "minimize cvar", "minimize (Risk.cvar ~level:0.9 losses)"
  ; "cvar of a convex loss", "minimize (Risk.cvar ~level:0.9 (abs w))"
  ; "worst case of a convex loss", "minimize (Risk.worst_case (abs w))"
  ; "shortfall of a convex loss", "minimize (Risk.lower_partial_moment ~order:3. (abs w))"
  ; "minimize deviation", "minimize (Risk.mean_absolute_deviation losses)"
  ; "minimize semivariance", "minimize (Risk.semivariance losses)"
  ; "cvar limit", "le (Risk.cvar ~level:0.9 losses) (const 0.1)"
  ; ( "return net of costs"
    , "maximize (sub (Return.expected mu w) (add (Cost.linear ~rate:mu w) (add \
       (Cost.quadratic ~rate:mu w) (add (Cost.borrow ~rate:mu w) (add (Cost.turnover w) \
       (Cost.market_impact ~sigma:mu ~volume:mu w))))))" )
  ; "a limit on any risk", "Limit.risk (Risk.cvar ~level:0.9 losses) ~at_most:0.1"
  ; "a limit on any return", "Limit.return (sqrt w) ~at_least:0.1"
  ; "worst-case variance", "minimize (Risk.worst_case_variance [ sigma; sigma ] w)"
  ; "tracking error", "minimize (Risk.tracking_error sigma ~benchmark:mu w)"
  ; ( "worst-case volatility"
    , "minimize (Risk.worst_case_volatility [| mu; mu |] ~radius:0.1 w)" )
  ; ( "worst case in a box"
    , "let m = [| mu; mu |] in let r = Risk.worst_case_variance_box ~lower:m ~upper:m w \
       in minimize r.value ~subject_to:[ r.subject_to ]" )
  ; ( "a covariance parameter"
    , "minimize (Risk.Covariance.variance (Risk.Covariance.create 2) w)" )
  ; ( "Huber tracking"
    , "minimize (Risk.huber_tracking_error [| mu; mu |] ~benchmark:mu ~threshold:0.1 w)" )
  ; "a penalty on exposure", "minimize (sum_squares (exposures ~loadings:[| mu; mu |] w))"
  ; ( "a limit on every fall"
    , "let d = Risk.drawdowns (Return.cumulative [| mu; mu |] w) in minimize \
       (Risk.evar        ~level:0.9 d.value).value ~subject_to:[ d.subject_to; le \
       d.value (const 0.1) ]" )
  ; ( "minimize the largest fall"
    , "let d = Risk.max_drawdown (Return.cumulative [| mu; mu |] w) in minimize d.value \
       ~subject_to:[ d.subject_to ]" )
  ; ( "return less a mean fall"
    , "let d = Risk.average_drawdown (Return.cumulative [| mu; mu |] w) in maximize (sub \
       (Return.expected mu w) d.value)" )
  ; "cdar limit", "Limit.risk (Risk.cdar ~level:0.9 w).value ~at_most:0.1"
  ; ( "a limit on the relative fall"
    , "Limit.relative_drawdown (Return.cumulative [| mu; mu |] w) ~at_most:0.1" )
  ; "minimize evar", "minimize (Risk.evar ~level:0.9 losses).value"
  ; "evar of a convex loss", "minimize (Risk.evar ~level:0.9 (abs w)).value"
  ; "maximize growth", "maximize (Return.log_growth [| mu; mu |] w)"
  ; ( "maximize a certainty equivalent"
    , "maximize (Return.certainty_equivalent ~risk_aversion:2. [ Return.{ probability = \
       1.; mean = mu; covariance = sigma } ] w)" )
  ; ( "maximize the worst-case return"
    , "maximize (Return.worst_case_expected mu ~radius:0.1 ~shape:sigma w)" )
  ; ( "a forecast as a parameter"
    , "maximize (sub (Return.expected_param (param \"mu\" 2) w) (Risk.variance sigma w))"
    )
  ; ( "tracking on scenarios"
    , "minimize (Risk.empirical_tracking_error [| mu; mu |] ~benchmark:mu w)" )
  ; ( "a multi-period penalty"
    , "Multi_period.create ~assets:2 ~horizon:3 ~penalty:(fun ~period:_ ~weights ~trades \
       -> add (Risk.variance sigma weights) (Cost.linear ~rate:mu trades)) ~limits:(fun \
       ~period:_ ~weights ~trades -> [ Limit.long_only weights; Limit.turnover trades \
       ~at_most:0.1 ]) ()" )
  ; "risk limit", "le (Risk.volatility sigma w) (const 0.1)"
  ; ( "limits"
    , "minimize (Risk.variance sigma w) ~subject_to:[ Limit.budget w; \
       Limit.dollar_neutral w; Limit.long_only w; Limit.leverage w 1.5; Limit.bounds \
       ~lower:mu ~upper:mu w ]" )
  ]
;;

let rejected =
  [ "maximize variance", "maximize (Risk.variance sigma w)"
  ; "maximize volatility", "maximize (Risk.volatility sigma w)"
  ; "maximize factor variance", "maximize (factor_variance w)"
  ; ( "minimize return minus risk"
    , "minimize (sub (Return.expected mu w) (Risk.variance sigma w))" )
  ; "maximize cvar", "maximize (Risk.cvar ~level:0.9 losses)"
  ; "cvar floor", "ge (Risk.cvar ~level:0.9 losses) (const 0.1)"
  ; "cvar of a concave loss", "Risk.cvar ~level:0.9 (sqrt w)"
  ; "worst case of a concave loss", "Risk.worst_case (sqrt w)"
  ; "shortfall of a concave loss", "Risk.lower_partial_moment ~order:1. (sqrt w)"
  ; "deviation of a convex loss", "Risk.mean_absolute_deviation (abs w)"
  ; "semivariance of a convex loss", "Risk.semivariance (abs w)"
  ; "maximize semivariance", "maximize (Risk.semivariance losses)"
  ; "maximize a cost", "maximize (Cost.linear ~rate:mu w)"
  ; "maximize impact", "maximize (Cost.market_impact ~sigma:mu ~volume:mu w)"
  ; "a cost of a convex trade", "Cost.quadratic ~rate:mu (abs w)"
  ; "borrow of a convex position", "Cost.borrow ~rate:mu (abs w)"
  ; "a risk limit on a concave term", "Limit.risk (sqrt w) ~at_most:0.1"
  ; "a return limit on a convex term", "Limit.return (abs w) ~at_least:0.1"
  ; "turnover limit on a convex trade", "Limit.turnover (abs w) ~at_most:0.1"
  ; "maximize the largest fall", "maximize (Risk.max_drawdown w).value"
  ; "a floor on the falls", "ge (Risk.drawdowns w).value (const 0.1)"
  ; "maximize evar", "maximize (Risk.evar ~level:0.9 losses).value"
  ; "evar of a concave loss", "Risk.evar ~level:0.9 (sqrt w)"
  ; "drawdown of a convex path", "Risk.max_drawdown (abs w)"
  ; "drawdown of a concave path", "Risk.max_drawdown (sqrt w)"
  ; "relative drawdown of a convex path", "Limit.relative_drawdown (abs w) ~at_most:0.1"
  ; "relative drawdown of a concave path", "Limit.relative_drawdown (sqrt w) ~at_most:0.1"
  ; "minimize growth", "minimize (Return.log_growth [| mu; mu |] w)"
  ; ( "minimize a certainty equivalent"
    , "minimize (Return.certainty_equivalent ~risk_aversion:2. [ Return.{ probability = \
       1.; mean = mu; covariance = sigma } ] w)" )
  ; ( "minimize the worst-case return"
    , "minimize (Return.worst_case_expected mu ~radius:0.1 ~shape:sigma w)" )
  ; ( "maximize a worst-case volatility"
    , "maximize (Risk.worst_case_volatility [| mu; mu |] ~radius:0.1 w)" )
  ; ( "maximize a worst case in a box"
    , "let m = [| mu; mu |] in maximize (Risk.worst_case_variance_box ~lower:m ~upper:m \
       w).value" )
  ; ( "maximize a Huber tracking error"
    , "maximize (Risk.huber_tracking_error [| mu; mu |] ~benchmark:mu ~threshold:0.1 w)" )
  ; ( "maximize a tracking error"
    , "maximize (Risk.empirical_tracking_error [| mu; mu |] ~benchmark:mu w)" )
  ; ( "a concave multi-period penalty"
    , "Multi_period.create ~assets:2 ~horizon:3 ~penalty:(fun ~period:_ ~weights \
       ~trades:_ -> sqrt weights) ()" )
  ; ( "a multi-period penalty that is a return"
    , "Multi_period.create ~assets:2 ~horizon:3 ~penalty:(fun ~period:_ ~weights \
       ~trades:_ -> Return.log_growth [| mu; mu |] weights) ()" )
  ; "risk floor", "ge (Risk.variance sigma w) (const 0.1)"
  ; "variance of a convex expression", "Risk.variance sigma (abs w)"
  ; "return of a convex expression", "Return.expected mu (abs w)"
  ; "budget of a convex expression", "Limit.budget (abs w)"
  ; "covariance as a plain matrix", "Risk.variance [| [| 1. |] |] w"
  ]
;;

let contains msg fragment =
  let n = String.length fragment in
  List.exists
    (fun i -> String.sub msg i n = fragment)
    (List.init (max 0 (String.length msg - n + 1)) Fun.id)
;;

let () =
  Typecheck.init ~cmi_dirs:[ Sys.argv.(1); Sys.argv.(2) ];
  let accepts (name, body) =
    Alcotest.test_case name `Quick (fun () ->
      Alcotest.(check (option string)) body None (type_error body))
  in
  (* A clash between two types, not an unbound name or a syntax error. *)
  let rejects (name, body) =
    Alcotest.test_case name `Quick (fun () ->
      match type_error body with
      | None -> Alcotest.failf "%s type-checks" body
      | Some msg ->
        if not (contains msg "but an expression was expected of type")
        then Alcotest.failf "%s fails for another reason: %s" body msg)
  in
  Alcotest.run
    ~argv:[| Sys.argv.(0) |]
    "Portfolio typing"
    [ "accepted", List.map accepts accepted; "rejected", List.map rejects rejected ]
;;
