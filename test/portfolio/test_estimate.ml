(* Estimates of the inputs from a history of returns. The expected numbers
   are numpy's, from the same six rows:

     c = np.cov(r, rowvar=False, ddof=1)
     w = lam ** np.arange(T - 1, -1, -1); w /= w.sum()   # lam = 0.5 ** (1 / 2)
     np.cov(r, rowvar=False, aweights=w, ddof=0)
     np.linalg.eigh(c) *)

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
  rejected "a half-life of zero" (fun () -> Estimate.ewma_mean ~halflife:0. returns);
  rejected "an intensity above one" (fun () ->
    Estimate.shrink ~intensity:1.5 (Estimate.covariance returns));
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
        ] )
    ; ( "properties"
      , [ case
            "factor models keep the variances"
            (property factor_models_keep_the_variances)
        ; case
            "a long half-life is the plain estimate"
            (property long_halflife_is_the_plain_estimate)
        ] )
    ; "inputs", [ case "rejected" test_inputs ]
    ]
;;
