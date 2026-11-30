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

let slack a b c = 1e-9 *. (1.0 +. Float.abs a +. Float.abs b +. Float.abs c)

let has_claimed_shape (atom : Atoms.t) (num : Atoms.numeric) tc =
  let n = draw tc ~label:"n" (integers ~min_value:2 ~max_value:5 ()) in
  let x = point tc "x" num.domain n and y = point tc "y" num.domain n in
  let mid = Array.map2 (fun a b -> 0.5 *. (a +. b)) x y in
  let fx = num.value x and fy = num.value y and fm = num.value mid in
  let chord = 0.5 *. (fx +. fy) in
  note tc (Printf.sprintf "f(x) = %g, f(y) = %g, f(mid) = %g" fx fy fm);
  match atom.shape with
  | Convex -> require tc ~msg:"not midpoint convex" (fm <= chord +. slack fx fy fm)
  | Concave -> require tc ~msg:"not midpoint concave" (fm >= chord -. slack fx fy fm)
  | Affine -> ()

let has_claimed_monotonicity (atom : Atoms.t) (num : Atoms.numeric) tc =
  let n = draw tc ~label:"n" (integers ~min_value:2 ~max_value:5 ()) in
  let x = point tc "x" num.domain n in
  let step =
    draw tc ~label:"step"
      (lists (floats ~min_value:0. ~max_value:5. ()) ~min_size:n ~max_size:n ())
    |> Array.of_list
  in
  let y = Array.map2 ( +. ) x step in
  let fx = num.value x and fy = num.value y in
  note tc (Printf.sprintf "f(x) = %g, f(x + step) = %g" fx fy);
  match atom.mono with
  | Incr -> require tc ~msg:"not nondecreasing" (fx <= fy +. slack fx fy 0.0)
  | Decr -> require tc ~msg:"not nonincreasing" (fx >= fy -. slack fx fy 0.0)
  | Nonmono -> ()

let () =
  let property f () = run_hegel_test f in
  let cases =
    List.filter_map
      (fun (atom : Atoms.t) ->
        Option.map
          (fun num ->
            ( atom.name,
              [
                Alcotest.test_case "shape" `Quick (property (has_claimed_shape atom num));
                Alcotest.test_case "monotonicity" `Quick
                  (property (has_claimed_monotonicity atom num));
              ] ))
          atom.numeric)
      Atoms.all
  in
  Alcotest.run "Atoms" cases
