(* Estimators for heavy-tailed returns (Palomar 3.3.3 and 3.5) and factor
   models by regression (Palomar 3.6.2).

   The expected numbers are numpy's, from the same sixty rows: the fixed-point
   equations (3.6) and (3.10) iterated with np.linalg.inv until they no longer
   move, the Weiszfeld iteration for the median, and np.linalg.lstsq for the
   regressions. The equations themselves are also checked directly. *)

open Portfolio

let periods = 60
and assets = 5

(* Two periods are outliers. *)
let returns =
  Array.init periods (fun t ->
    let scale =
      match t with
      | 7 -> 8.0
      | 23 -> -6.0
      | _ -> 1.0
    in
    let t = float_of_int t in
    Array.init assets (fun i ->
      let i = float_of_int i in
      scale
      *. ((0.01 *. Float.sin ((1.3 *. t) +. (0.7 *. i)))
          +. (0.004 *. Float.cos (0.31 *. t *. (i +. 1.0)))
          +. (0.002 *. Float.sin ((0.05 *. t *. t) +. i)))))
;;

let close_arr tolerance = Alcotest.(check (array (float tolerance)))
let close_mat tolerance = Alcotest.(check (array (array (float tolerance))))

let median =
  [| 6.552948367334610e-04
   ; 7.606478700602575e-04
   ; 6.125419320585462e-04
   ; 1.065803868780764e-04
   ; -6.574554906457344e-04
  |]
;;

let norm v = Float.sqrt (Array.fold_left (fun acc x -> acc +. (x *. x)) 0.0 v)
let minus a b = Array.mapi (fun i x -> x -. b.(i)) a

(* At the median the unit vectors towards the observations cancel. *)
let test_spatial_median () =
  let m = Estimate.spatial_median returns in
  close_arr 1e-10 "numpy" median m;
  let pull = Array.make assets 0.0 in
  Array.iter
    (fun row ->
       let d = minus row m in
       let length = norm d in
       Array.iteri (fun i x -> pull.(i) <- pull.(i) +. (x /. length)) d)
    returns;
  close_arr 1e-6 "no pull" (Array.make assets 0.0) pull;
  (* With one asset it is the median. *)
  close_arr
    1e-9
    "one asset"
    [| 3.0 |]
    (Estimate.spatial_median [| [| 1.0 |]; [| 3.0 |]; [| 50.0 |]; [| 2.0 |]; [| 4.0 |] |])
;;

(* x' m^-1 x by Gaussian elimination, independent of the library's solve. *)
let distance (m : float array array) (x : float array) =
  let n = Array.length x in
  let a = Array.map Array.copy m
  and b = Array.copy x in
  for k = 0 to n - 1 do
    for i = k + 1 to n - 1 do
      let factor = a.(i).(k) /. a.(k).(k) in
      for j = k to n - 1 do
        a.(i).(j) <- a.(i).(j) -. (factor *. a.(k).(j))
      done;
      b.(i) <- b.(i) -. (factor *. b.(k))
    done
  done;
  for i = n - 1 downto 0 do
    for j = i + 1 to n - 1 do
      b.(i) <- b.(i) -. (a.(i).(j) *. b.(j))
    done;
    b.(i) <- b.(i) /. a.(i).(i)
  done;
  Array.fold_left ( +. ) 0.0 (Array.mapi (fun i v -> v *. x.(i)) b)
;;

(* The mean over the periods of weight_t * x_t x_t'. *)
let weighted_products weight rows =
  let total = Array.make_matrix assets assets 0.0 in
  Array.iter
    (fun x ->
       let w = weight x in
       for i = 0 to assets - 1 do
         for j = 0 to assets - 1 do
           total.(i).(j) <- total.(i).(j) +. (w *. x.(i) *. x.(j) /. float_of_int periods)
         done
       done)
    rows;
  total
;;

let t_mean =
  [| 6.020472902724370e-04
   ; 5.136356856406942e-04
   ; 8.608144454383924e-04
   ; 4.971193564155155e-04
   ; -1.070746435586019e-05
  |]
;;

let t_covariance =
  [| [| 1.361686585949688e-04
      ; 9.951419387065946e-05
      ; 3.553772276693478e-05
      ; -3.695609947306599e-05
      ; -1.196153080035344e-04
     |]
   ; [| 9.951419387065946e-05
      ; 1.354988949374038e-04
      ; 9.591555520075220e-05
      ; 2.620266465886991e-05
      ; -7.196604097167695e-05
     |]
   ; [| 3.553772276693478e-05
      ; 9.591555520075220e-05
      ; 1.212930344327524e-04
      ; 7.467554665737333e-05
      ; -2.649333657211630e-06
     |]
   ; [| -3.695609947306599e-05
      ; 2.620266465886991e-05
      ; 7.467554665737333e-05
      ; 9.731431707038584e-05
      ; 6.575651879536021e-05
     |]
   ; [| -1.196153080035344e-04
      ; -7.196604097167695e-05
      ; -2.649333657211630e-06
      ; 6.575651879536021e-05
      ; 1.438909553979089e-04
     |]
  |]
;;

let test_student_t () =
  let mean, covariance = Estimate.student_t returns in
  let covariance = Cvx.Psd.to_matrix covariance in
  close_arr 1e-11 "mean, numpy" t_mean mean;
  close_mat 1e-11 "covariance, numpy" t_covariance covariance;
  (* The fixed-point equations (3.6), with nu = 4 and scatter = covariance / 2. *)
  let scatter = Array.map (Array.map (fun v -> v /. 2.0)) covariance in
  let weight x = (4.0 +. float_of_int assets) /. (4.0 +. distance scatter x) in
  let centered = Array.map (fun row -> minus row mean) returns in
  close_mat 1e-11 "scatter equation" scatter (weighted_products weight centered);
  let pull = Array.make assets 0.0 in
  Array.iter
    (fun x -> Array.iteri (fun i v -> pull.(i) <- pull.(i) +. (weight x *. v)) x)
    centered;
  close_arr 1e-9 "mean equation" (Array.make assets 0.0) pull;
  (* Light tails: the sample mean, and the sample covariance but for its
     divisor. *)
  let mean, covariance = Estimate.student_t ~nu:1e9 returns in
  let scale = float_of_int periods /. float_of_int (periods - 1) in
  close_arr 1e-9 "light tails, mean" (Estimate.mean returns) mean;
  close_mat
    1e-9
    "light tails, covariance"
    (Cvx.Psd.to_matrix (Estimate.covariance returns))
    (Array.map (Array.map (fun v -> v *. scale)) (Cvx.Psd.to_matrix covariance))
;;

(* The two outliers carry most of the sample variance and little of the
   heavy-tailed estimate. *)
let test_outliers () =
  let calm =
    Array.of_list (List.filteri (fun t _ -> t <> 7 && t <> 23) (Array.to_list returns))
  in
  let trace m = Array.fold_left ( +. ) 0.0 (Array.mapi (fun i row -> row.(i)) m) in
  let sample r = trace (Cvx.Psd.to_matrix (Estimate.covariance r))
  and heavy r = trace (Cvx.Psd.to_matrix (snd (Estimate.student_t r))) in
  Alcotest.(check bool)
    "the sample variance more than doubles"
    true
    (sample returns > 2.0 *. sample calm);
  Alcotest.(check bool)
    "the heavy-tailed one moves by less than a third"
    true
    (Float.abs (heavy returns -. heavy calm) < heavy calm /. 3.0)
;;

let tyler =
  [| [| 1.092493450830945e+00
      ; 8.477667682071700e-01
      ; 3.434575996106248e-01
      ; -2.885068793149057e-01
      ; -9.449363973449006e-01
     |]
   ; [| 8.477667682071700e-01
      ; 1.110674419637005e+00
      ; 8.100377432007067e-01
      ; 1.892539108286614e-01
      ; -5.934875731076029e-01
     |]
   ; [| 3.434575996106248e-01
      ; 8.100377432007067e-01
      ; 9.563339658893261e-01
      ; 5.774065322908554e-01
      ; -6.011142645753540e-02
     |]
   ; [| -2.885068793149057e-01
      ; 1.892539108286614e-01
      ; 5.774065322908554e-01
      ; 7.461653221062342e-01
      ; 5.293176138529654e-01
     |]
   ; [| -9.449363973449006e-01
      ; -5.934875731076029e-01
      ; -6.011142645753540e-02
      ; 5.293176138529654e-01
      ; 1.094332841536490e+00
     |]
  |]
;;

let test_tyler () =
  let shape = Cvx.Psd.to_matrix (Estimate.tyler returns) in
  close_mat 1e-8 "numpy" tyler shape;
  (* The fixed-point equation with the weights (3.10), about the median. *)
  let centered = Array.map (fun row -> minus row median) returns in
  let weight x = float_of_int assets /. distance shape x in
  let again = weighted_products weight centered in
  let trace = Array.fold_left ( +. ) 0.0 (Array.mapi (fun i row -> row.(i)) again) in
  close_mat
    1e-8
    "equation"
    shape
    (Array.map (Array.map (fun v -> v *. float_of_int assets /. trace)) again);
  (* Only the direction of an observation from the center counts. *)
  let center = Array.make assets 0.0 in
  let stretched =
    Array.mapi (fun t row -> Array.map (fun v -> v *. float_of_int (t + 1)) row) returns
  in
  close_mat
    1e-9
    "lengths do not matter"
    (Cvx.Psd.to_matrix (Estimate.tyler ~center returns))
    (Cvx.Psd.to_matrix (Estimate.tyler ~center stretched));
  (* Scaled to variances: kappa is the mean of variance / diagonal. *)
  let variances = [| 1e-4; 2e-4; 3e-4; 4e-4; 5e-4 |] in
  let kappa =
    Array.fold_left ( +. ) 0.0 (Array.mapi (fun i v -> v /. tyler.(i).(i)) variances)
    /. float_of_int assets
  in
  close_mat
    1e-11
    "scaled"
    (Array.map (Array.map (fun v -> v *. kappa)) tyler)
    (Cvx.Psd.to_matrix (Estimate.tyler ~variances returns))
;;

(* The estimators with shrinkage. The numbers are numpy's again: for Tyler
   the iteration (8) and (9) of Chen, Wiesel and Hero (2011) and their
   coefficient (13) with the matrix (14), for Student t the fixed point with
   the scatter drawn to a multiple of the identity. Four periods for five
   assets is a history that the estimators without shrinkage refuse. *)
let four = Array.sub returns 0 4

let tyler_03 =
  [| [| 1.080246011350148e+00
      ; 6.165806577996125e-01
      ; 2.106951646008200e-01
      ; -2.273062151474378e-01
      ; -7.325030097013415e-01
     |]
   ; [| 6.165806577996125e-01
      ; 1.048608177935889e+00
      ; 5.554967979352708e-01
      ; 1.365011771440968e-01
      ; -4.441824838908991e-01
     |]
   ; [| 2.106951646008200e-01
      ; 5.554967979352708e-01
      ; 9.520937253926276e-01
      ; 4.434822281726782e-01
      ; 7.193682069340938e-03
     |]
   ; [| -2.273062151474378e-01
      ; 1.365011771440968e-01
      ; 4.434822281726782e-01
      ; 8.029672033720899e-01
      ; 4.033240326828639e-01
     |]
   ; [| -7.325030097013416e-01
      ; -4.441824838908992e-01
      ; 7.193682069340932e-03
      ; 4.033240326828642e-01
      ; 1.116084881949245e+00
     |]
  |]
;;

let tyler_03_four =
  [| [| 6.461619080804697e-01
      ; 5.558892789371750e-01
      ; 3.783749221641926e-01
      ; -4.824122284667701e-04
      ; -4.151896971108682e-01
     |]
   ; [| 5.558892789371748e-01
      ; 1.123153373568747e+00
      ; 9.783922727965182e-01
      ; 5.416898141089923e-01
      ; -1.556963437523074e-01
     |]
   ; [| 3.783749221641926e-01
      ; 9.783922727965184e-01
      ; 1.357674106790285e+00
      ; 8.974056990778885e-01
      ; 2.042671471462180e-01
     |]
   ; [| -4.824122284667654e-04
      ; 5.416898141089923e-01
      ; 8.974056990778885e-01
      ; 1.050145965230296e+00
      ; 5.246532332924436e-01
     |]
   ; [| -4.151896971108682e-01
      ; -1.556963437523074e-01
      ; 2.042671471462181e-01
      ; 5.246532332924437e-01
      ; 8.228646463302013e-01
     |]
  |]
;;

let t_mean_03 =
  [| 4.378393690294616e-04
   ; 6.521346150177811e-04
   ; 7.075700746015115e-04
   ; 3.247271452419193e-04
   ; -3.150792138249091e-04
  |]
;;

let t_cov_03 =
  [| [| 1.703064174487245e-04
      ; 9.160637323962877e-05
      ; 3.101840683236077e-05
      ; -3.516011535267464e-05
      ; -1.112576624817239e-04
     |]
   ; [| 9.160637323962877e-05
      ; 1.735763341559833e-04
      ; 8.813795999418117e-05
      ; 2.669350935363012e-05
      ; -6.769292772253336e-05
     |]
   ; [| 3.101840683236078e-05
      ; 8.813795999418117e-05
      ; 1.604125740441930e-04
      ; 7.350066815568228e-05
      ; 3.096585753853676e-06
     |]
   ; [| -3.516011535267464e-05
      ; 2.669350935363012e-05
      ; 7.350066815568228e-05
      ; 1.408062913510870e-04
      ; 6.387380934458198e-05
     |]
   ; [| -1.112576624817239e-04
      ; -6.769292772253336e-05
      ; 3.096585753853675e-06
      ; 6.387380934458201e-05
      ; 1.831344793809554e-04
     |]
  |]
;;

let t_mean_03_four =
  [| 6.294404917270231e-03
   ; 5.096282855611397e-03
   ; 1.572366238817357e-03
   ; -2.500065562119470e-03
   ; -4.648782895055529e-03
  |]
;;

let t_cov_03_four =
  [| [| 1.110309717635164e-04
      ; 9.575340257004489e-05
      ; 6.160061486731629e-05
      ; -6.863502324119954e-06
      ; -7.942395880620052e-05
     |]
   ; [| 9.575340257004489e-05
      ; 2.044795574703874e-04
      ; 1.916625763280524e-04
      ; 1.140783403233331e-04
      ; -1.788952235029690e-05
     |]
   ; [| 6.160061486731630e-05
      ; 1.916625763280524e-04
      ; 2.722028709477125e-04
      ; 1.960465389075207e-04
      ; 5.869176769311562e-05
     |]
   ; [| -6.863502324119954e-06
      ; 1.140783403233331e-04
      ; 1.960465389075207e-04
      ; 2.221333387167646e-04
      ; 1.195285111902121e-04
     |]
   ; [| -7.942395880620052e-05
      ; -1.788952235029691e-05
      ; 5.869176769311562e-05
      ; 1.195285111902122e-04
      ; 1.619053629283454e-04
     |]
  |]
;;

let identity =
  Array.init assets (fun i -> Array.init assets (fun j -> if i = j then 1.0 else 0.0))
;;

let test_shrunk_tyler () =
  let shape ?shrinkage r = Cvx.Psd.to_matrix (Estimate.tyler ?shrinkage r) in
  close_mat 1e-8 "numpy" tyler_03 (shape ~shrinkage:0.3 returns);
  close_mat
    1e-8
    "numpy, fewer periods than assets"
    tyler_03_four
    (shape ~shrinkage:0.3 four);
  close_mat 1e-12 "none" (shape returns) (shape ~shrinkage:0.0 returns);
  close_mat 1e-9 "all" identity (shape ~shrinkage:1.0 returns);
  (* The scale is put on after the shrinkage. *)
  let variances = [| 1e-4; 2e-4; 3e-4; 4e-4; 5e-4 |] in
  let kappa =
    Array.fold_left ( +. ) 0.0 (Array.mapi (fun i v -> v /. tyler_03.(i).(i)) variances)
    /. float_of_int assets
  in
  close_mat
    1e-11
    "scaled"
    (Array.map (Array.map (fun v -> v *. kappa)) tyler_03)
    (Cvx.Psd.to_matrix (Estimate.tyler ~shrinkage:0.3 ~variances returns))
;;

let test_tyler_shrinkage () =
  let close = Alcotest.(check (float 1e-10)) in
  close "numpy" 0.06185278992175879 (Estimate.tyler_shrinkage returns);
  close
    "numpy, fewer periods than assets"
    0.3993065940389419
    (Estimate.tyler_shrinkage four);
  (* Directions that are spread evenly leave nothing to estimate: all of the
     weight goes to the identity. *)
  let axes =
    Array.init (2 * assets) (fun t ->
      Array.init assets (fun i ->
        if i = t / 2 then if t mod 2 = 0 then 1.0 else -1.0 else 0.0))
  in
  close
    "even directions"
    1.0
    (Estimate.tyler_shrinkage ~center:(Array.make assets 0.0) axes)
;;

let test_shrunk_student_t () =
  let mean, covariance = Estimate.student_t ~shrinkage:0.3 returns in
  close_arr 1e-10 "mean" t_mean_03 mean;
  close_mat 1e-11 "covariance" t_cov_03 (Cvx.Psd.to_matrix covariance);
  let mean, covariance = Estimate.student_t ~shrinkage:0.3 four in
  close_arr 1e-10 "mean, fewer periods than assets" t_mean_03_four mean;
  close_mat
    1e-11
    "covariance, fewer periods than assets"
    t_cov_03_four
    (Cvx.Psd.to_matrix covariance);
  let plain = Cvx.Psd.to_matrix (snd (Estimate.student_t returns)) in
  close_mat
    1e-14
    "none"
    plain
    (Cvx.Psd.to_matrix (snd (Estimate.student_t ~shrinkage:0.0 returns)));
  (* With all of the weight on it, the covariance is the mean of the sample
     variances on the diagonal. *)
  let even = Estimate.mean returns in
  let level =
    Array.fold_left
      (fun acc row ->
         acc
         +. Array.fold_left
              ( +. )
              0.0
              (Array.mapi (fun i v -> (v -. even.(i)) ** 2.0) row))
      0.0
      returns
    /. float_of_int (periods * assets)
  in
  close_mat
    1e-14
    "all"
    (Array.map (Array.map (fun v -> v *. level)) identity)
    (Cvx.Psd.to_matrix (snd (Estimate.student_t ~shrinkage:1.0 returns)))
;;

let factors =
  Array.init periods (fun t ->
    let t = float_of_int t in
    Array.init 2 (fun k ->
      let k = float_of_int k in
      (0.01 *. Float.cos ((0.9 *. t) +. k))
      +. (0.008 *. Float.sin (0.37 *. t *. (k +. 1.0)))))
;;

let test_macroeconomic () =
  let m = Estimate.macroeconomic_factor_model ~factors returns in
  close_mat
    1e-10
    "loadings"
    [| [| 2.483169643182246e-01; -1.512542674288135e-01 |]
     ; [| -6.781222628699143e-02; -1.024673241253636e-01 |]
     ; [| -2.084513735706665e-02; 1.001997431898284e-01 |]
     ; [| -3.143467844429131e-01; 5.744346027663484e-02 |]
     ; [| -2.210292879215763e-01; 1.710441155346295e-01 |]
    |]
    m.loadings;
  close_mat
    1e-12
    "factor covariance"
    [| [| 8.291405668379459e-05; 2.040031203438488e-05 |]
     ; [| 2.040031203438488e-05; 7.515568438942520e-05 |]
    |]
    (Cvx.Psd.to_matrix m.factor_cov);
  close_arr
    1e-12
    "specific"
    [| 8.038851418186082e-05
     ; 1.231067857143278e-04
     ; 1.236440693084033e-04
     ; 2.551309504493222e-04
     ; 1.287117731395878e-04
    |]
    m.specific;
  (* Returns that are the factors through known loadings, and a constant. *)
  let known = [| [| 1.0; 0.5 |]; [| -2.0; 0.0 |]; [| 0.25; 3.0 |] |] in
  let made =
    Array.map
      (fun f ->
         Array.mapi
           (fun i row ->
              (0.001 *. float_of_int i) +. (row.(0) *. f.(0)) +. (row.(1) *. f.(1)))
           known)
      factors
  in
  let m = Estimate.macroeconomic_factor_model ~factors made in
  close_mat 1e-9 "known loadings" known m.loadings;
  close_arr 1e-15 "nothing left" [| 0.0; 0.0; 0.0 |] m.specific
;;

let loadings =
  [| [| 1.0; 0.0 |]; [| 1.0; 0.5 |]; [| 0.0; 1.0 |]; [| 0.5; 1.0 |]; [| 1.0; -1.0 |] |]
;;

let test_fundamental () =
  let m = Estimate.fundamental_factor_model ~loadings returns in
  close_mat 0.0 "loadings as given" loadings m.loadings;
  close_mat
    1e-12
    "factor covariance"
    [| [| 4.588782090758516e-05; 5.164750074916237e-05 |]
     ; [| 5.164750074916237e-05; 6.964291952082883e-05 |]
    |]
    (Cvx.Psd.to_matrix m.factor_cov);
  close_arr
    1e-12
    "specific"
    [| 1.166577065791623e-04
     ; 2.211223696451729e-05
     ; 1.898728903713031e-05
     ; 9.692344994012726e-05
     ; 1.006965746746664e-04
    |]
    m.specific;
  (* Returns made of the factors alone are explained in full. *)
  let made =
    Array.map
      (fun f -> Array.map (fun row -> (row.(0) *. f.(0)) +. (row.(1) *. f.(1))) loadings)
      factors
  in
  let m = Estimate.fundamental_factor_model ~loadings made in
  close_mat
    1e-12
    "the factors' covariance"
    (Cvx.Psd.to_matrix (Estimate.covariance factors))
    (Cvx.Psd.to_matrix m.factor_cov);
  close_arr 1e-15 "nothing left" (Array.make assets 0.0) m.specific
;;

let test_inputs () =
  let rejected name f =
    Alcotest.(check bool)
      name
      true
      (match f () with
       | _ -> false
       | exception Invalid_argument _ -> true)
  in
  let few = Array.sub returns 0 assets in
  rejected "t: tails too heavy for a covariance" (fun () ->
    Estimate.student_t ~nu:2.0 returns);
  rejected "t: too few periods" (fun () ->
    Estimate.student_t (Array.sub returns 0 (assets + 1)));
  rejected "Tyler: too few periods" (fun () -> Estimate.tyler few);
  rejected "Tyler: a center of the wrong length" (fun () ->
    Estimate.tyler ~center:[| 0.0 |] returns);
  rejected "Tyler: a variance that is not positive" (fun () ->
    Estimate.tyler ~variances:[| 1.0; 1.0; 0.0; 1.0; 1.0 |] returns);
  rejected "t: shrinkage above one" (fun () -> Estimate.student_t ~shrinkage:1.5 returns);
  rejected "t: shrinkage below zero" (fun () ->
    Estimate.student_t ~shrinkage:(-0.1) returns);
  rejected "Tyler: shrinkage above one" (fun () -> Estimate.tyler ~shrinkage:1.5 returns);
  rejected "Tyler: shrinkage that is no number" (fun () ->
    Estimate.tyler ~shrinkage:Float.nan returns);
  rejected "macroeconomic: periods differ" (fun () ->
    Estimate.macroeconomic_factor_model ~factors:(Array.sub factors 0 10) returns);
  rejected "macroeconomic: a factor repeated" (fun () ->
    Estimate.macroeconomic_factor_model
      ~factors:(Array.map (fun f -> [| f.(0); f.(0) |]) factors)
      returns);
  rejected "fundamental: a row per asset" (fun () ->
    Estimate.fundamental_factor_model ~loadings:(Array.sub loadings 0 3) returns);
  rejected "fundamental: a loading repeated" (fun () ->
    Estimate.fundamental_factor_model
      ~loadings:(Array.map (fun l -> [| l.(0); l.(0) |]) loadings)
      returns)
;;

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run
    "Heavy tails and factor regressions"
    [ ( "heavy tails"
      , [ case "spatial median" test_spatial_median
        ; case "Student t" test_student_t
        ; case "outliers" test_outliers
        ; case "Tyler" test_tyler
        ; case "Tyler with shrinkage" test_shrunk_tyler
        ; case "Tyler's shrinkage" test_tyler_shrinkage
        ; case "Student t with shrinkage" test_shrunk_student_t
        ] )
    ; ( "factor models"
      , [ case "macroeconomic" test_macroeconomic; case "fundamental" test_fundamental ] )
    ; "inputs", [ case "rejected" test_inputs ]
    ]
;;
