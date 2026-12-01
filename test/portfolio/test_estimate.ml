(* Estimates of the inputs from a history of returns. The expected numbers
   are numpy's, from the same six rows:

     c = np.cov(r, rowvar=False, ddof=1)
     w = lam ** np.arange(T - 1, -1, -1); w /= w.sum()   # lam = 0.5 ** (1 / 2)
     np.cov(r, rowvar=False, aweights=w, ddof=0)
     np.linalg.eigh(c)

   and scikit-learn's (1.9.1) for the Ledoit-Wolf intensity:

     sklearn.covariance.ledoit_wolf_shrinkage(r)
     sklearn.covariance.LedoitWolf().fit(r).covariance_ *)

open Hegel
open Hegel.Generators
open Cvx_test_support
open Gen
open Portfolio

let returns =
  [| [| 0.02; 0.05; 0.12 |]
   ; [| 0.01; -0.03; -0.10 |]
   ; [| 0.00; 0.04; 0.08 |]
   ; [| 0.01; 0.02; -0.02 |]
   ; [| -0.01; -0.06; -0.15 |]
   ; [| 0.02; 0.06; 0.20 |]
  |]
;;

let close_arr = Alcotest.(check (array (float 1e-11)))
let close_mat = Alcotest.(check (array (array (float 1e-11))))

let covariance =
  [| [| 0.000136666667; 0.000406666667; 0.001123333333 |]
   ; [| 0.000406666667; 0.002306666667; 0.006213333333 |]
   ; [| 0.001123333333; 0.006213333333; 0.018176666667 |]
  |]
;;

let test_sample () =
  close_arr
    "mean"
    [| 0.008333333333; 0.013333333333; 0.021666666667 |]
    (Estimate.mean returns);
  close_mat "covariance" covariance (Cvx.Psd.to_matrix (Estimate.covariance returns))
;;

let test_weighted () =
  close_arr
    "mean"
    [| 0.008021748127; 0.014411873935; 0.036295815553 |]
    (Estimate.ewma_mean ~halflife:2. returns);
  close_mat
    "covariance"
    [| [| 0.000141989426; 0.000495631528; 0.001427683526 |]
     ; [| 0.000495631528; 0.002328991354; 0.006541825794 |]
     ; [| 0.001427683526; 0.006541825794; 0.019910921353 |]
    |]
    (Cvx.Psd.to_matrix (Estimate.ewma_covariance ~halflife:2. returns))
;;

(* 0.7 c + 0.3 (tr c / 3) I. *)
let test_shrink () =
  let c = Estimate.covariance returns in
  close_mat
    "towards equal variances"
    [| [| 0.002157666667; 0.000284666667; 0.000786333333 |]
     ; [| 0.000284666667; 0.003676666667; 0.004349333333 |]
     ; [| 0.000786333333; 0.004349333333; 0.014785666667 |]
    |]
    (Cvx.Psd.to_matrix (Estimate.shrink ~intensity:0.3 c));
  close_mat
    "not at all"
    (Cvx.Psd.to_matrix c)
    (Cvx.Psd.to_matrix (Estimate.shrink ~intensity:0. c))
;;

let close = Alcotest.(check (float 1e-10))

(* More assets than periods. *)
let wide =
  [| [| 0.03; -0.01; 0.02; 0.00; 0.01 |]
   ; [| -0.02; 0.04; 0.01; -0.03; 0.02 |]
   ; [| 0.01; 0.02; -0.04; 0.05; -0.01 |]
   ; [| 0.00; -0.03; 0.03; 0.01; 0.04 |]
  |]
;;

let test_ledoit_wolf () =
  close
    "six periods of three assets"
    0.159473804554587
    (Estimate.ledoit_wolf_intensity returns);
  close "more assets than periods" 0.75768784665943 (Estimate.ledoit_wolf_intensity wide);
  close
    "more error than dispersion, so all the way"
    1.
    (Estimate.ledoit_wolf_intensity
       [| [| 0.01; 0.; 0. |]
        ; [| 0.; 0.01; 0. |]
        ; [| 0.; 0.; 0.011 |]
        ; [| -0.01; 0.; 0. |]
       |]);
  let exactly name r =
    Alcotest.(check (float 0.)) name 0. (Estimate.ledoit_wolf_intensity r)
  in
  exactly "returns that never change" (Array.make 4 [| 0.25; 0.5 |]);
  exactly
    "equal variances and no correlation already"
    [| [| 1.; 0. |]; [| -1.; 0. |]; [| 0.; 1. |]; [| 0.; -1. |] |];
  exactly "one asset" [| [| 0.1 |]; [| 0.2 |]; [| 0.4 |] |];
  (* scikit-learn's own answer here is -1.4e-17, from rounding. *)
  exactly "two periods" [| [| 0.02; 0.05; 0.12 |]; [| 0.01; -0.03; -0.10 |] |]
;;

(* scikit-learn shrinks the covariance divided by T, the library the one
   divided by T - 1, by the same intensity: T / (T - 1) times as large. *)
let test_ledoit_wolf_covariance () =
  let fitted =
    [| [| 0.0010091571083; 0.0002848449885; 0.0007868259107 |]
     ; [| 0.0002848449885; 0.0025291086451; 0.0043520578564 |]
     ; [| 0.0007868259107; 0.0043520578564; 0.0136450675799 |]
    |]
  in
  close_mat
    "six fifths of LedoitWolf().fit(r).covariance_"
    (Array.map (Array.map (fun v -> v *. 6. /. 5.)) fitted)
    (Cvx.Psd.to_matrix
       (Estimate.shrink
          ~intensity:(Estimate.ledoit_wolf_intensity returns)
          (Estimate.covariance returns)))
;;

let model_matrix (m : Estimate.factor_model) =
  let n = Array.length m.loadings in
  let omega = Cvx.Psd.to_matrix m.factor_cov in
  let k = Array.length omega in
  Array.init n (fun i ->
    Array.init n (fun j ->
      let acc = ref (if i = j then m.specific.(i) else 0.) in
      for a = 0 to k - 1 do
        for b = 0 to k - 1 do
          acc := !acc +. (m.loadings.(i).(a) *. omega.(a).(b) *. m.loadings.(j).(b))
        done
      done;
      !acc))
;;

(* One factor: the leading eigenvector, its eigenvalue, and what is left of
   each variance. *)
let test_factor_model () =
  let c = Estimate.covariance returns in
  let one = Estimate.factor_model ~factors:1 c in
  Alcotest.(check (array (array (float 1e-10))))
    "factor variance"
    [| [| 2.039030077023e-02 |] |]
    (Cvx.Psd.to_matrix one.factor_cov);
  Alcotest.(check (array (float 1e-10)))
    "specific"
    [| 6.598416909560e-05; 1.454640498822e-04; 1.825101079451e-05 |]
    one.specific;
  let low = model_matrix { one with specific = [| 0.; 0.; 0. |] } in
  Alcotest.(check (array (array (float 1e-10))))
    "the part the factor explains"
    [| [| 7.068249757107e-05; 3.908442128412e-04; 1.132908721165e-03 |]
     ; [| 3.908442128412e-04; 2.161202616784e-03; 6.264504404351e-03 |]
     ; [| 1.132908721165e-03; 6.264504404351e-03; 1.815841565587e-02 |]
    |]
    low;
  (* As many factors as assets is the matrix itself. *)
  let all = Estimate.factor_model ~factors:3 c in
  close_mat "all the factors" (Cvx.Psd.to_matrix c) (model_matrix all);
  (* The model plugs into the risk term. *)
  let w = [| 0.2; 0.3; 0.5 |] in
  let direct =
    let m = model_matrix one in
    let acc = ref 0. in
    Array.iteri
      (fun i wi -> Array.iteri (fun j wj -> acc := !acc +. (wi *. m.(i).(j) *. wj)) w)
      w;
    !acc
  in
  Alcotest.(check (float 1e-12))
    "as a risk term"
    direct
    (Cvx.evaluate
       (Risk.factor_variance
          ~loadings:one.loadings
          ~factor_cov:one.factor_cov
          ~specific:one.specific
          (Cvx.vec w))).(0)
;;

(* Sixty assets, where only the leading factors are worked out and not the
   whole decomposition. The variances are numpy's largest eigenvalues of the
   same matrix; and whatever the method, the loadings must be eigenvectors:
   orthonormal, and each mapped by the covariance to itself times its
   variance. *)
let test_leading_factors () =
  let periods = 200
  and assets = 60 in
  let fl = float_of_int in
  let r =
    Array.init periods (fun t ->
      let t = fl t in
      Array.init assets (fun i ->
        let i = fl i in
        (0.02 *. Float.sin (0.11 *. t) *. Float.cos (0.5 *. i))
        +. (0.012 *. Float.cos (0.37 *. t) *. Float.sin ((0.21 *. i) +. 1.0))
        +. (0.008 *. Float.sin (0.05 *. t *. t) *. (i /. fl assets))
        +. (0.004 *. Float.sin ((1.7 *. t) +. (2.3 *. i *. i)))
        +. (0.003 *. Float.cos (0.9 *. t *. (i +. 1.0)))))
  in
  let c = Estimate.covariance r in
  let sigma = Cvx.Psd.to_matrix c in
  let expected =
    [| 6.029055547270269e-03
     ; 2.169520408821087e-03
     ; 6.691141440571828e-04
     ; 2.713482422069627e-04
     ; 1.884517847557726e-04
     ; 7.742334070017122e-06
    |]
  in
  List.iter
    (fun factors ->
       let m = Estimate.factor_model ~factors c in
       let variances =
         Array.init factors (fun a -> (Cvx.Psd.to_matrix m.factor_cov).(a).(a))
       in
       Alcotest.(check (array (float 1e-12)))
         (Printf.sprintf "%d variances" factors)
         (Array.sub expected 0 factors)
         variances;
       for a = 0 to factors - 1 do
         for b = 0 to factors - 1 do
           let dot = ref 0. in
           Array.iter (fun row -> dot := !dot +. (row.(a) *. row.(b))) m.loadings;
           Alcotest.(check (float 1e-9)) "orthonormal" (if a = b then 1. else 0.) !dot
         done;
         Array.iteri
           (fun i row ->
              let mapped = ref 0. in
              Array.iteri (fun j s -> mapped := !mapped +. (s *. m.loadings.(j).(a))) row;
              Alcotest.(check (float 1e-11))
                "an eigenvector"
                (variances.(a) *. m.loadings.(i).(a))
                !mapped)
           sigma
       done)
    [ 1; 4; 6 ]
;;

(* A variance far below the others is kept too. *)
let test_small_variances () =
  let c = Cvx.Psd.of_factor ~diag:[| 1.; 1e-11 |] [| [| 0.; 0. |] |] in
  let m = Estimate.factor_model ~factors:2 c in
  let model = model_matrix m in
  Alcotest.(check (float 1e-20)) "the small one" 1e-11 model.(1).(1);
  Alcotest.(check (float 1e-12)) "the large one" 1. model.(0).(0)
;;

(* Black and Litterman, against numpy and PyPortfolioOpt, which agree. The
   posterior there is written the other way round from the code here:

     prec = inv(tau S) + P.T inv(Om) P
     mu = solve(prec, inv(tau S) pi + P.T inv(Om) q)
     cov = S + inv(prec)

   The market holds 0.5, 0.3 and 0.2, with risk aversion 2.5 and tau 0.05.
   Two views: the third asset beats the second by 0.02, and the first
   returns 0.01. *)
let market = [| 0.5; 0.3; 0.2 |]
let views = [| [| 0.; -1.; 1. |]; [| 1.; 0.; 0. |] |]
let targets = [| 0.02; 0.01 |]

let test_implied_returns () =
  close_arr
    "implied by the market"
    [| 0.0010375; 0.005345; 0.0151525 |]
    (Estimate.implied_returns ~risk_aversion:2.5 ~market (Estimate.covariance returns))
;;

let test_black_litterman () =
  let sigma = Estimate.covariance returns in
  let prior = Estimate.implied_returns ~risk_aversion:2.5 ~market sigma in
  let p = Estimate.black_litterman ~prior ~views ~targets sigma in
  close_arr "mean" [| 0.00518376631; 0.016024130705; 0.043555810501 |] p.mean;
  close_mat
    "covariance"
    [| [| 0.000139632299; 0.000413258115; 0.001140065704 |]
     ; [| 0.000413258115; 0.002363408228; 0.006350459105 |]
     ; [| 0.001140065704; 0.006350459105; 0.018569004312 |]
    |]
    (Cvx.Psd.to_matrix p.covariance);
  let uncertainty = Cvx.Psd.of_matrix [| [| 4e-4; 1e-4 |]; [| 1e-4; 9e-4 |] |] in
  let p = Estimate.black_litterman ~uncertainty ~prior ~views ~targets sigma in
  close_arr
    "mean, with the uncertainty given"
    [| 0.001498738465; 0.007720755731; 0.022377792635 |]
    p.mean;
  close_mat
    "covariance, with the uncertainty given"
    [| [| 0.000141899958; 0.000418292659; 0.001152840942 |]
     ; [| 0.000418292659; 0.002374291497; 0.006377815131 |]
     ; [| 0.001152840942; 0.006377815131; 0.018637529191 |]
    |]
    (Cvx.Psd.to_matrix p.covariance);
  (* tau scales the default uncertainty with the prior's, so it leaves the
     mean alone. *)
  let other = Estimate.black_litterman ~tau:0.5 ~prior ~views ~targets sigma in
  close_arr
    "the mean does not depend on tau"
    [| 0.00518376631; 0.016024130705; 0.043555810501 |]
    other.mean;
  (* No views: the prior, and its own uncertainty on top of the covariance. *)
  let none = Estimate.black_litterman ~prior ~views:[||] ~targets:[||] sigma in
  close_arr "no views" prior none.mean;
  close_mat
    "no views, covariance"
    (Array.map (Array.map (fun v -> 1.05 *. v)) (Cvx.Psd.to_matrix sigma))
    (Cvx.Psd.to_matrix none.covariance)
;;

let history tc =
  let periods = draw tc ~label:"periods" (integers ~min_value:2 ~max_value:12 ()) in
  let assets = draw tc ~label:"assets" (integers ~min_value:1 ~max_value:5 ()) in
  Array.init periods (fun _ ->
    draw
      tc
      ~label:"row"
      (lists
         (floats ~min_value:(-1.) ~max_value:1. ())
         ~min_size:assets
         ~max_size:assets
         ())
    |> Array.of_list)
;;

(* Any number of factors keeps every variance, and never explains more than
   there is. *)
let factor_models_keep_the_variances tc =
  let r = history tc in
  let n = Array.length r.(0) in
  let c = Estimate.covariance r in
  let k = draw tc ~label:"factors" (integers ~min_value:1 ~max_value:n ()) in
  let m = Estimate.factor_model ~factors:k c in
  let full = Cvx.Psd.to_matrix c
  and model = model_matrix m in
  for i = 0 to n - 1 do
    require tc ~msg:"specific variance is not negative" (m.specific.(i) >= 0.);
    require
      tc
      ~msg:"variance kept"
      (Float.abs (model.(i).(i) -. full.(i).(i)) <= 1e-9 *. (1. +. full.(i).(i)))
  done
;;

(* A long half-life weighs every period alike: the plain estimates, with the
   covariance divided by T and not T - 1. *)
let long_halflife_is_the_plain_estimate tc =
  let r = history tc in
  let t = float_of_int (Array.length r) in
  let plain = Cvx.Psd.to_matrix (Estimate.covariance r) in
  let weighted = Cvx.Psd.to_matrix (Estimate.ewma_covariance ~halflife:1e9 r) in
  Array.iteri
    (fun i row ->
       Array.iteri
         (fun j v ->
            require
              tc
              ~msg:"covariance"
              (Float.abs (weighted.(i).(j) -. (v *. (t -. 1.) /. t)) <= 1e-6))
         row)
    plain;
  Array.iteri
    (fun i m ->
       require
         tc
         ~msg:"mean"
         (Float.abs ((Estimate.ewma_mean ~halflife:1e9 r).(i) -. m) <= 1e-6))
    (Estimate.mean r)
;;

(* The intensity is a share, fit for [shrink]. Away from returns that hardly
   vary and from a covariance that is already the target, where it is a ratio
   of two rounding errors, it does not depend on the unit of the returns or
   on the level of each asset's. *)
let the_intensity_is_a_share_free_of_scale_and_level tc =
  let r = history tc in
  let n = Array.length r.(0) in
  let a = Estimate.ledoit_wolf_intensity r in
  require tc ~msg:"between 0 and 1" (a >= 0. && a <= 1.);
  ignore (Estimate.shrink ~intensity:a (Estimate.covariance r));
  let c = Cvx.Psd.to_matrix (Estimate.covariance r) in
  let level = ref 0. in
  Array.iteri (fun i row -> level := !level +. (row.(i) /. float_of_int n)) c;
  let dispersion = ref 0. in
  Array.iteri
    (fun i row ->
       Array.iteri
         (fun j v ->
            let d = v -. if i = j then !level else 0. in
            dispersion := !dispersion +. (d *. d /. float_of_int n))
         row)
    c;
  assume tc (!level >= 1e-12 && (n = 1 || !dispersion >= 1e-6 *. !level *. !level));
  let size = draw tc ~label:"scale" (floats ~min_value:1e-3 ~max_value:1e3 ()) in
  let scale = if draw tc ~label:"negated" (booleans ()) then -.size else size in
  let shift =
    Array.init n (fun _ ->
      draw tc ~label:"shift" (floats ~min_value:(-1.) ~max_value:1. ()))
  in
  let same msg r' =
    require tc ~msg (Float.abs (Estimate.ledoit_wolf_intensity r' -. a) <= 1e-6)
  in
  same "scaled" (Array.map (Array.map (fun v -> scale *. v)) r);
  same "shifted" (Array.map (Array.mapi (fun i v -> v +. shift.(i))) r)
;;

(* A view held with certainty is met exactly, and a view the prior already
   agrees with changes nothing. *)
let views_pull_the_mean tc =
  let r = history tc in
  let n = Array.length r.(0) in
  let sigma = Estimate.shrink ~intensity:0.5 (Estimate.covariance r) in
  let row label =
    draw
      tc
      ~label
      (lists (floats ~min_value:(-1.) ~max_value:1. ()) ~min_size:n ~max_size:n ())
    |> Array.of_list
  in
  let prior = row "prior" in
  let view = row "view" in
  let m = Cvx.Psd.to_matrix sigma in
  let spread = ref 0. in
  Array.iteri
    (fun i vi ->
       Array.iteri (fun j vj -> spread := !spread +. (vi *. m.(i).(j) *. vj)) view)
    view;
  assume tc (!spread > 1e-6);
  let dot a b =
    let acc = ref 0. in
    Array.iteri (fun i x -> acc := !acc +. (x *. b.(i))) a;
    !acc
  in
  let target = draw tc ~label:"target" (floats ~min_value:(-1.) ~max_value:1. ()) in
  let certain = Cvx.Psd.of_matrix [| [| 0. |] |] in
  let p =
    Estimate.black_litterman
      ~uncertainty:certain
      ~prior
      ~views:[| view |]
      ~targets:[| target |]
      sigma
  in
  require tc ~msg:"a certain view is met" (Float.abs (dot view p.mean -. target) <= 1e-6);
  let p =
    Estimate.black_litterman ~prior ~views:[| view |] ~targets:[| dot view prior |] sigma
  in
  Array.iteri
    (fun i v ->
       require tc ~msg:"agreeing changes nothing" (Float.abs (v -. prior.(i)) <= 1e-6))
    p.mean
;;

let raises f =
  match f () with
  | _ -> false
  | exception Invalid_argument _ -> true
;;

let test_inputs () =
  let rejected name f = Alcotest.(check bool) name true (raises f) in
  rejected "no history" (fun () -> Estimate.mean [||]);
  rejected "one period for a covariance" (fun () -> Estimate.covariance [| [| 0.1 |] |]);
  rejected "rows of different lengths" (fun () ->
    Estimate.covariance [| [| 0.1; 0.2 |]; [| 0.1 |] |]);
  rejected "a return that is not a number" (fun () ->
    Estimate.mean [| [| Float.nan |]; [| 0.1 |] |]);
  rejected "one period for an intensity" (fun () ->
    Estimate.ledoit_wolf_intensity [| [| 0.1; 0.2 |] |]);
  rejected "no history for an intensity" (fun () -> Estimate.ledoit_wolf_intensity [||]);
  rejected "no assets for an intensity" (fun () ->
    Estimate.ledoit_wolf_intensity [| [||]; [||] |]);
  rejected "rows of different lengths for an intensity" (fun () ->
    Estimate.ledoit_wolf_intensity [| [| 0.1; 0.2 |]; [| 0.1 |] |]);
  rejected "an infinite return for an intensity" (fun () ->
    Estimate.ledoit_wolf_intensity [| [| 0.1 |]; [| Float.infinity |] |]);
  rejected "a half-life of zero" (fun () -> Estimate.ewma_mean ~halflife:0. returns);
  rejected "an intensity above one" (fun () ->
    Estimate.shrink ~intensity:1.5 (Estimate.covariance returns));
  let sigma = Estimate.covariance returns in
  let prior = [| 0.01; 0.01; 0.01 |] in
  rejected "a market of another length" (fun () ->
    Estimate.implied_returns ~risk_aversion:2.5 ~market:[| 1. |] sigma);
  rejected "a risk aversion that is no number" (fun () ->
    Estimate.implied_returns ~risk_aversion:Float.nan ~market sigma);
  rejected "a prior of another length" (fun () ->
    Estimate.black_litterman ~prior:[| 0.01 |] ~views ~targets sigma);
  rejected "a view of another length" (fun () ->
    Estimate.black_litterman ~prior ~views:[| [| 1.; 0. |] |] ~targets:[| 0.01 |] sigma);
  rejected "a target missing" (fun () ->
    Estimate.black_litterman ~prior ~views ~targets:[| 0.01 |] sigma);
  rejected "a tau of zero" (fun () ->
    Estimate.black_litterman ~tau:0. ~prior ~views ~targets sigma);
  rejected "an uncertainty of another size" (fun () ->
    Estimate.black_litterman
      ~uncertainty:(Cvx.Psd.of_matrix [| [| 1e-4 |] |])
      ~prior
      ~views
      ~targets
      sigma);
  rejected "the same view twice, both certain" (fun () ->
    Estimate.black_litterman
      ~uncertainty:(Cvx.Psd.of_matrix [| [| 0.; 0. |]; [| 0.; 0. |] |])
      ~prior
      ~views:[| views.(0); views.(0) |]
      ~targets
      sigma);
  rejected "no factors" (fun () ->
    Estimate.factor_model ~factors:0 (Estimate.covariance returns));
  rejected "more factors than assets" (fun () ->
    Estimate.factor_model ~factors:4 (Estimate.covariance returns))
;;

let () =
  let case name f = Alcotest.test_case name `Quick f in
  let property f () = run_hegel_test f in
  Alcotest.run
    "Estimates"
    [ ( "against numpy"
      , [ case "mean and covariance" test_sample
        ; case "exponentially weighted" test_weighted
        ; case "shrinkage" test_shrink
        ; case "factor model" test_factor_model
        ; case "small variances" test_small_variances
        ; case "leading factors of many assets" test_leading_factors
        ] )
    ; ( "Black and Litterman"
      , [ case "implied returns" test_implied_returns
        ; case "posterior" test_black_litterman
        ; case "views pull the mean" (property views_pull_the_mean)
        ] )
    ; ( "against scikit-learn"
      , [ case "Ledoit-Wolf intensity" test_ledoit_wolf
        ; case "Ledoit-Wolf covariance" test_ledoit_wolf_covariance
        ] )
    ; ( "properties"
      , [ case
            "factor models keep the variances"
            (property factor_models_keep_the_variances)
        ; case
            "a long half-life is the plain estimate"
            (property long_halflife_is_the_plain_estimate)
        ; case
            "the Ledoit-Wolf intensity is a share, free of scale and level"
            (property the_intensity_is_a_share_free_of_scale_and_level)
        ] )
    ; "inputs", [ case "rejected" test_inputs ]
    ]
;;
