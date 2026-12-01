(* Each atom has the curvature and monotonicity it claims, checked on sampled
   points. This is what makes the types in cvx.mli true statements. *)

open Cvx_test_support
open Hegel
open Hegel.Generators

let point tc label (domain : Atoms.domain) n =
  let elements =
    match domain with
    | Reals -> floats ~min_value:(-10.) ~max_value:10. ()
    | Positive -> floats ~min_value:0.01 ~max_value:10. ()
  in
  draw tc ~label (lists elements ~min_size:n ~max_size:n ()) |> Array.of_list
;;

let slack a b c = 1e-9 *. (1.0 +. Float.abs a +. Float.abs b +. Float.abs c)

let has_claimed_shape (atom : Atoms.t) (num : Atoms.numeric) tc =
  let n = draw tc ~label:"n" (integers ~min_value:2 ~max_value:5 ()) in
  let x = point tc "x" num.domain n
  and y = point tc "y" num.domain n in
  let mid = Array.map2 (fun a b -> 0.5 *. (a +. b)) x y in
  let fx = num.value x
  and fy = num.value y
  and fm = num.value mid in
  let chord = 0.5 *. (fx +. fy) in
  note tc (Printf.sprintf "f(x) = %g, f(y) = %g, f(mid) = %g" fx fy fm);
  match atom.shape with
  | Convex -> require tc ~msg:"not midpoint convex" (fm <= chord +. slack fx fy fm)
  | Concave -> require tc ~msg:"not midpoint concave" (fm >= chord -. slack fx fy fm)
  | Affine -> ()
;;

let has_claimed_monotonicity (atom : Atoms.t) (num : Atoms.numeric) tc =
  let n = draw tc ~label:"n" (integers ~min_value:2 ~max_value:5 ()) in
  let x = point tc "x" num.domain n in
  let step =
    draw
      tc
      ~label:"step"
      (lists (floats ~min_value:0. ~max_value:5. ()) ~min_size:n ~max_size:n ())
    |> Array.of_list
  in
  let y = Array.map2 ( +. ) x step in
  let fx = num.value x
  and fy = num.value y in
  note tc (Printf.sprintf "f(x) = %g, f(x + step) = %g" fx fy);
  match atom.mono with
  | Incr -> require tc ~msg:"not nondecreasing" (fx <= fy +. slack fx fy 0.0)
  | Decr -> require tc ~msg:"not nonincreasing" (fx >= fy -. slack fx fy 0.0)
  | Nonmono -> ()
;;

(* The two matrix atoms, on generated symmetric matrices. *)

let symmetric tc label n =
  let g =
    Gen.matrix
      ~label
      tc
      ~elements:(floats ~min_value:(-3.) ~max_value:3. ())
      ~nrows:n
      ~ncols:n
  in
  Array.init n (fun i -> Array.init n (fun j -> 0.5 *. (g.(i).(j) +. g.(j).(i))))
;;

(* G G' + I, which is positive definite. *)
let positive_definite tc label n =
  let g =
    Gen.matrix
      ~label
      tc
      ~elements:(floats ~min_value:(-3.) ~max_value:3. ())
      ~nrows:n
      ~ncols:n
  in
  Array.init n (fun i ->
    Array.init n (fun j ->
      let acc = ref (if i = j then 1.0 else 0.0) in
      for k = 0 to n - 1 do
        acc := !acc +. (g.(i).(k) *. g.(j).(k))
      done;
      !acc))
;;

let midpoint a b = Array.map2 (Array.map2 (fun x y -> 0.5 *. (x +. y))) a b
let at f m = (Cvx.evaluate (f (Cvx.Sym.const m))).(0)

let lambda_max_is_convex tc =
  let n = draw tc ~label:"n" (integers ~min_value:1 ~max_value:4 ()) in
  let a = symmetric tc "a" n
  and b = symmetric tc "b" n in
  let fa = at Cvx.lambda_max a
  and fb = at Cvx.lambda_max b in
  let fm = at Cvx.lambda_max (midpoint a b) in
  require tc ~msg:"not midpoint convex" (fm <= (0.5 *. (fa +. fb)) +. slack fa fb fm)
;;

(* The largest eigenvalue is the largest value of v'Av over unit vectors v,
   and the eigenvalues sum to the trace. *)
let lambda_max_bounds tc =
  let n = draw tc ~label:"n" (integers ~min_value:1 ~max_value:4 ()) in
  let a = symmetric tc "a" n in
  let top = at Cvx.lambda_max a in
  let v = point tc "v" Reals n in
  let vv = Array.fold_left (fun acc x -> acc +. (x *. x)) 0.0 v in
  let vav = ref 0.0
  and trace = ref 0.0 in
  for i = 0 to n - 1 do
    trace := !trace +. a.(i).(i);
    for j = 0 to n - 1 do
      vav := !vav +. (v.(i) *. a.(i).(j) *. v.(j))
    done
  done;
  require tc ~msg:"below a Rayleigh quotient" (!vav <= (top *. vv) +. slack !vav top vv);
  require
    tc
    ~msg:"below the mean eigenvalue"
    (top >= (!trace /. float_of_int n) -. slack top !trace 0.0);
  (* Shifting by the identity shifts every eigenvalue. *)
  let shifted =
    Array.mapi (fun i row -> Array.mapi (fun j x -> if i = j then x +. 2.0 else x) row) a
  in
  let top' = at Cvx.lambda_max shifted in
  require
    tc
    ~msg:"shift"
    (Float.abs (top' -. top -. 2.0) <= 1e-8 *. (1.0 +. Float.abs top))
;;

let log_det_is_concave tc =
  let n = draw tc ~label:"n" (integers ~min_value:1 ~max_value:4 ()) in
  let a = positive_definite tc "a" n
  and b = positive_definite tc "b" n in
  let fa = at Cvx.log_det a
  and fb = at Cvx.log_det b in
  let fm = at Cvx.log_det (midpoint a b) in
  require tc ~msg:"not midpoint concave" (fm >= (0.5 *. (fa +. fb)) -. slack fa fb fm)
;;

(* det (c A) = c^n det A, and a diagonal matrix has the product of its
   diagonal as determinant. *)
let log_det_scales tc =
  let n = draw tc ~label:"n" (integers ~min_value:1 ~max_value:4 ()) in
  let a = positive_definite tc "a" n in
  let c = draw tc ~label:"c" (floats ~min_value:0.1 ~max_value:10. ()) in
  let fa = at Cvx.log_det a in
  let fc = at Cvx.log_det (Array.map (Array.map (fun x -> c *. x)) a) in
  let expected = fa +. (float_of_int n *. Float.log c) in
  require
    tc
    ~msg:"scaling"
    (Float.abs (fc -. expected) <= 1e-8 *. (1.0 +. Float.abs expected));
  let d = point tc "d" Positive n in
  let diagonal =
    Array.init n (fun i -> Array.init n (fun j -> if i = j then d.(i) else 0.0))
  in
  let sum_logs = Array.fold_left (fun acc x -> acc +. Float.log x) 0.0 d in
  require
    tc
    ~msg:"diagonal"
    (Float.abs (at Cvx.log_det diagonal -. sum_logs) <= 1e-9 *. (1.0 +. Float.abs sum_logs)
    )
;;

let () =
  let property f () = run_hegel_test f in
  let cases =
    List.filter_map
      (fun (atom : Atoms.t) ->
         Option.map
           (fun num ->
              ( atom.name
              , [ Alcotest.test_case
                    "shape"
                    `Quick
                    (property (has_claimed_shape atom num))
                ; Alcotest.test_case
                    "monotonicity"
                    `Quick
                    (property (has_claimed_monotonicity atom num))
                ] ))
           atom.numeric)
      Atoms.all
  in
  let matrix_cases =
    [ ( "lambda_max"
      , [ Alcotest.test_case "shape" `Quick (property lambda_max_is_convex)
        ; Alcotest.test_case "bounds" `Quick (property lambda_max_bounds)
        ] )
    ; ( "log_det"
      , [ Alcotest.test_case "shape" `Quick (property log_det_is_concave)
        ; Alcotest.test_case "scaling" `Quick (property log_det_scales)
        ] )
    ]
  in
  Alcotest.run "Atoms" (cases @ matrix_cases)
;;
