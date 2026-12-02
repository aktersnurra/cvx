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

(* Sixty periods of five assets with two large moves, which the clip cuts. *)
let wavy =
  Array.init 60 (fun t ->
    let t = float_of_int t in
    let row =
      Array.init 5 (fun i ->
        let i = float_of_int i in
        (0.01 *. Float.sin ((1.3 *. t) +. (0.7 *. i)))
        +. (0.004 *. Float.cos (0.31 *. t *. (i +. 1.0)))
        +. (0.002 *. Float.sin ((0.05 *. t *. t) +. i)))
    in
    if t = 7.
    then Array.map (( *. ) 8.) row
    else if t = 23.
    then Array.map (( *. ) (-6.)) row
    else row)
;;

let close_mat13 = Alcotest.(check (array (array (float 1e-13))))

(* The expected numbers are numpy's, from section 2.5 of Johansson, Ogut,
   Pelger, Schmelzer and Boyd (2023) written out:

     beta = 0.5 ** (1 / hvol); var = 0; n = 0; rows = []
     for k, row in enumerate(r):
         if k > 0: rows.append(np.clip(row / np.sqrt(var / n), -clip, clip))
         var = beta * var + row * row; n = beta * n + 1
     sigma = np.sqrt(var / n)
     R = the EWMA (2.1) of np.outer(x, x) over rows, with half-life hcor
     d = np.sqrt(np.diag(R)); sigma[:, None] * (R / np.outer(d, d)) * sigma

   The EWMA code agrees with the authors' package cvxcovariance to 5e-16
   when the package's order of the steps is used. *)
let test_iewma () =
  let iewma ?clip v c r =
    Cvx.Psd.to_matrix
      (Estimate.iewma ?clip ~volatility_halflife:v ~correlation_halflife:c r)
  in
  close_mat13
    "half-lives 5 and 20"
    [| [| 6.661157468051183e-05
        ; 4.373949973684769e-05
        ; 1.599074420905500e-05
        ; -2.259096240714854e-05
        ; -6.281717496534932e-05
       |]
     ; [| 4.373949973684769e-05
        ; 6.719424362238350e-05
        ; 4.308015222449826e-05
        ; 1.459253587129364e-06
        ; -3.062842062369152e-05
       |]
     ; [| 1.599074420905500e-05
        ; 4.308015222449827e-05
        ; 4.926723089273095e-05
        ; 1.723038441454347e-05
        ; 3.877703063013301e-06
       |]
     ; [| -2.259096240714854e-05
        ; 1.459253587129364e-06
        ; 1.723038441454347e-05
        ; 2.985318213932252e-05
        ; 3.865489068584501e-05
       |]
     ; [| -6.281717496534933e-05
        ; -3.062842062369152e-05
        ; 3.877703063013301e-06
        ; 3.865489068584501e-05
        ; 8.690921225229777e-05
       |]
    |]
    (iewma 5. 20. wavy);
  close_mat13
    "without the clip"
    [| [| 6.661157468051183e-05
        ; 4.017922614537411e-05
        ; 1.308289464574690e-05
        ; -1.886205524581771e-05
        ; -6.217297463563622e-05
       |]
     ; [| 4.017922614537412e-05
        ; 6.719424362238350e-05
        ; 4.471382367698195e-05
        ; 1.309859258129330e-05
        ; -2.304167631340868e-05
       |]
     ; [| 1.308289464574690e-05
        ; 4.471382367698196e-05
        ; 4.926723089273096e-05
        ; 2.265091083825034e-05
        ; 9.379584221510451e-06
       |]
     ; [| -1.886205524581771e-05
        ; 1.309859258129330e-05
        ; 2.265091083825034e-05
        ; 2.985318213932252e-05
        ; 3.609624894234244e-05
       |]
     ; [| -6.217297463563622e-05
        ; -2.304167631340868e-05
        ; 9.379584221510449e-06
        ; 3.609624894234244e-05
        ; 8.690921225229777e-05
       |]
    |]
    (iewma ~clip:Float.infinity 5. 20. wavy);
  close_mat13
    "the first twelve periods, half-lives 3 and 6"
    [| [| 9.004242235891106e-05
        ; -3.672048897649570e-05
        ; -6.331680906668138e-05
        ; -1.910082617669499e-04
        ; -1.443173942833917e-04
       |]
     ; [| -3.672048897649570e-05
        ; 2.659400831536010e-04
        ; 2.667069184331527e-04
        ; 4.778462270166390e-04
        ; 1.764318064016739e-04
       |]
     ; [| -6.331680906668138e-05
        ; 2.667069184331527e-04
        ; 2.933601014887977e-04
        ; 5.603176961980633e-04
        ; 2.312189328486414e-04
       |]
     ; [| -1.910082617669499e-04
        ; 4.778462270166389e-04
        ; 5.603176961980633e-04
        ; 1.195115164311867e-03
        ; 5.615796416711127e-04
       |]
     ; [| -1.443173942833917e-04
        ; 1.764318064016739e-04
        ; 2.312189328486414e-04
        ; 5.615796416711126e-04
        ; 3.274288661529508e-04
       |]
    |]
    (iewma 3. 6. (Array.sub wavy 0 12))
;;

(* The variances are the volatility estimates alone: the weighted mean of the
   squared returns of each asset. And new units for an asset rescale its row
   and column, since the standardized returns do not see the units. *)
let test_iewma_structure () =
  let iewma r =
    Cvx.Psd.to_matrix (Estimate.iewma ~volatility_halflife:5. ~correlation_halflife:20. r)
  in
  let base = iewma wavy in
  let decay = Float.pow 0.5 (1. /. 5.) in
  Array.iteri
    (fun i row ->
       let sum = ref 0.
       and weight = ref 0. in
       Array.iter
         (fun r ->
            sum := (decay *. !sum) +. (r.(i) *. r.(i));
            weight := (decay *. !weight) +. 1.)
         wavy;
       Alcotest.(check (float 1e-15))
         (Printf.sprintf "variance of asset %d" i)
         (!sum /. !weight)
         row.(i))
    base;
  (* An asset with no volatility yet has no standardized return yet. *)
  let late =
    Array.mapi (fun t row -> if t = 0 then [| row.(0); 0.; row.(2) |] else row) returns
  in
  let m =
    Cvx.Psd.to_matrix
      (Estimate.iewma
         ~clip:Float.infinity
         ~volatility_halflife:5.
         ~correlation_halflife:20.
         late)
  in
  Alcotest.(check bool)
    "a first return of zero"
    true
    (Array.for_all (Array.for_all Float.is_finite) m);
  let units = [| 1.; 100.; 0.5; 3.; 0.01 |] in
  let scaled = iewma (Array.map (Array.mapi (fun i v -> units.(i) *. v)) wavy) in
  Array.iteri
    (fun i row ->
       Array.iteri
         (fun j v ->
            let expected = units.(i) *. units.(j) *. v in
            Alcotest.(check (float (1e-12 *. Float.abs expected)))
              (Printf.sprintf "entry %d %d in new units" i j)
              expected
              scaled.(i).(j))
         row)
    base
;;

(* Three iterated EWMAs with different half-lives predict periods 40 to 45
   of [wavy], each from the periods before. The expected numbers are from
   problem (3.3) of Johansson, Ogut, Pelger, Schmelzer and Boyd (2023) in
   CVXPY, with numpy for the factors:

     L[j][k] = np.linalg.cholesky(np.linalg.inv(iewma(r[:40 + j], *pairs[k])))
     Lc = sum(pi[k] * L[j][k]);  x = r[40 + j]
     maximize mean_j (sum(log(diag(Lc))) - sum_squares(Lc.T @ x) / 2
                      - 5 / 2 * log(2 pi))
     subject to pi >= 0, sum(pi) == 1 *)
let predictions =
  Array.init 6 (fun j ->
    let seen = Array.sub wavy 0 (40 + j) in
    ( Array.map
        (fun (v, c) ->
           Combination.whitener
             (Estimate.iewma ~volatility_halflife:v ~correlation_halflife:c seen))
        [| 3., 6.; 5., 20.; 10., 40. |]
    , wavy.(40 + j) ))
;;

let mean_log_likelihood whiteners =
  let total = ref 0. in
  Array.iteri
    (fun j (_, r) -> total := !total +. Combination.log_likelihood (whiteners j) r)
    predictions;
  !total /. 6.
;;

let test_combination () =
  let close8 = Alcotest.(check (float 1e-8)) in
  close8
    "log-likelihood of one prediction"
    1.965639539174e+01
    (Combination.log_likelihood (fst predictions.(0)).(0) wavy.(40));
  List.iteri
    (fun k expected ->
       close8
         (Printf.sprintf "predictor %d alone" k)
         expected
         (mean_log_likelihood (fun j -> (fst predictions.(j)).(k))))
    [ 2.060559725476e+01; 2.043123224383e+01; 1.995941994050e+01 ];
  close_mat13
    "the combination at given weights"
    [| [| 6.726695423970347e-05
        ; 4.000210349039015e-05
        ; 1.341185121003888e-05
        ; -1.703295858537050e-05
        ; -5.118405814679691e-05
       |]
     ; [| 4.000210349039022e-05
        ; 6.206401686145897e-05
        ; 4.786824387705048e-05
        ; 2.064463858328541e-05
        ; -2.308560251679035e-05
       |]
     ; [| 1.341185121003895e-05
        ; 4.786824387705052e-05
        ; 5.674187208670968e-05
        ; 3.740040035441067e-05
        ; -4.341747112354454e-08
       |]
     ; [| -1.703295858537044e-05
        ; 2.064463858328547e-05
        ; 3.740040035441072e-05
        ; 4.325436062688954e-05
        ; 2.705607693519868e-05
       |]
     ; [| -5.118405814679689e-05
        ; -2.308560251679029e-05
        ; -4.341747112347345e-08
        ; 2.705607693519873e-05
        ; 5.514420618581996e-05
       |]
    |]
    (Cvx.Psd.to_matrix (Combination.covariance [| 0.2; 0.5; 0.3 |] (fst predictions.(5))));
  let c = Combination.weights predictions in
  List.iter
    (fun (name, solver) ->
       match Cvx.solve (Cvx.compile ~solver c.problem) with
       | Error e -> Alcotest.failf "%s: %s" name (Cvx.error_to_string e)
       | Ok sol ->
         let pi = c.weights sol in
         Alcotest.(check (array (float 1e-4)))
           (name ^ ", weights")
           [| 8.396959229342e-01; 3.141587698531e-02; 1.288882000805e-01 |]
           pi;
         Alcotest.(check (float 1e-6))
           (name ^ ", mean log-likelihood")
           2.062303315597e+01
           (Cvx.Solution.objective sol);
         Alcotest.(check (float 1e-6))
           (name ^ ", the objective is that of the combination")
           (mean_log_likelihood (fun j ->
              Combination.whitener (Combination.covariance pi (fst predictions.(j)))))
           (Cvx.Solution.objective sol))
    [ ( "SCS"
      , Cvx_scs.solver
          ~settings:{ Cvx_scs.default_settings with eps_abs = 1e-9; eps_rel = 1e-9 }
          () )
    ]
;;

(* A predictor next to itself with a hundred times the variance, and with a
   hundredth: the weights can only change the scale, and a scale to one
   side needs a negative weight. The weights stay in the simplex, and the
   objective is what they give. *)
let test_combination_at_the_edge () =
  let scs =
    Cvx_scs.solver
      ~settings:{ Cvx_scs.default_settings with eps_abs = 1e-9; eps_rel = 1e-9 }
      ()
  in
  let edges =
    List.map
      (fun factor ->
         let periods =
           Array.init 6 (fun j ->
             let sigma =
               Estimate.iewma
                 ~volatility_halflife:3.
                 ~correlation_halflife:6.
                 (Array.sub wavy 0 (40 + j))
             in
             let scaled =
               Cvx.Psd.of_matrix
                 (Array.map (Array.map (( *. ) factor)) (Cvx.Psd.to_matrix sigma))
             in
             [| Combination.whitener sigma; Combination.whitener scaled |], wavy.(40 + j))
         in
         let c = Combination.weights periods in
         match Cvx.solve (Cvx.compile ~solver:scs c.problem) with
         | Error e -> Alcotest.failf "%s" (Cvx.error_to_string e)
         | Ok sol ->
           let pi = c.weights sol in
           let total = ref 0. in
           Array.iter
             (fun (whiteners, r) ->
                total
                := !total
                   +. Combination.log_likelihood
                        (Combination.whitener (Combination.covariance pi whiteners))
                        r)
             periods;
           Alcotest.(check (float 1e-5))
             (Printf.sprintf "factor %g, the objective is that of the weights" factor)
             (!total /. 6.)
             (Cvx.Solution.objective sol);
           pi.(1) < 1e-6)
      [ 100.; 0.01 ]
  in
  Alcotest.(check bool)
    "one of the two is left out"
    true
    (List.exists Fun.id edges && not (List.for_all Fun.id edges))
;;

(* One predictor is the combination, and its whitener gives it back. *)
let test_combination_of_one () =
  let sigma = Estimate.iewma ~volatility_halflife:5. ~correlation_halflife:20. wavy in
  let m = Cvx.Psd.to_matrix sigma in
  let back =
    Cvx.Psd.to_matrix (Combination.covariance [| 1. |] [| Combination.whitener sigma |])
  in
  Array.iteri
    (fun i row ->
       Array.iteri
         (fun j v ->
            Alcotest.(check (float (1e-10 *. Float.abs m.(i).(i))))
              (Printf.sprintf "entry %d %d" i j)
              v
              back.(i).(j))
         row)
    m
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
  let iewma ?clip ?(v = 5.) ?(c = 20.) r () =
    Estimate.iewma ?clip ~volatility_halflife:v ~correlation_halflife:c r
  in
  rejected "one period for an iterated EWMA" (iewma [| [| 0.1; 0.2 |] |]);
  rejected "no volatility half-life" (iewma ~v:0. returns);
  rejected "no correlation half-life" (iewma ~c:0. returns);
  rejected "a clip below zero" (iewma ~clip:(-1.) returns);
  rejected
    "an asset that never moves"
    (iewma [| [| 0.1; 0. |]; [| -0.2; 0. |]; [| 0.1; 0. |] |]);
  let good = fst predictions.(0) in
  rejected "a whitener of a singular covariance" (fun () ->
    Combination.whitener (Cvx.psd [| [| 1.; 1. |]; [| 1.; 1. |] |]));
  rejected "no period to fit weights on" (fun () -> Combination.weights [||]);
  rejected "no predictor" (fun () -> Combination.weights [| [||], wavy.(0) |]);
  rejected "another number of predictors in a period" (fun () ->
    Combination.weights [| good, wavy.(0); Array.sub good 0 2, wavy.(1) |]);
  rejected "a return per asset" (fun () -> Combination.weights [| good, [| 0.1 |] |]);
  rejected "a return per asset for a likelihood" (fun () ->
    Combination.log_likelihood good.(0) [| 0.1 |]);
  rejected "a weight per predictor" (fun () -> Combination.covariance [| 1. |] good);
  rejected "a weight below zero" (fun () ->
    Combination.covariance [| 1.5; -0.5; 0. |] good);
  rejected "weights that do not sum to one" (fun () ->
    Combination.covariance [| 0.5; 0.2; 0.2 |] good);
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
        ; case "iterated EWMA" test_iewma
        ; case "iterated EWMA, variances and units" test_iewma_structure
        ; case "combination of predictors" test_combination
        ; case "combination at the edge" test_combination_at_the_edge
        ; case "combination of one predictor" test_combination_of_one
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
