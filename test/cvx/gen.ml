(* Matrix generators shared by the tests in this directory. *)

open Hegel
open Hegel.Generators

let property f () = run_hegel_test f
let finite = floats ~allow_nan:false ~allow_infinity:false ()
let dimension tc label = draw tc ~label (integers ~min_value:1 ~max_value:12 ())

let matrix ?(label = "m") tc ~elements ~nrows ~ncols =
  let row = lists elements ~min_size:ncols ~max_size:ncols () in
  draw tc ~label (lists row ~min_size:nrows ~max_size:nrows ())
  |> List.map Array.of_list |> Array.of_list

let square ?label tc ~elements =
  let n = dimension tc "n" in
  matrix ?label tc ~elements ~nrows:n ~ncols:n

(* Mirrors the upper triangle into the lower one. *)
let symmetrize m =
  let n = Array.length m in
  Array.init n (fun i -> Array.init n (fun j -> m.(min i j).(max i j)))

(* A = BᵀB + I is symmetric positive definite for any B. *)
let positive_definite tc =
  let b =
    square ~label:"b" tc ~elements:(floats ~min_value:(-10.) ~max_value:10. ())
  in
  let n = Array.length b in
  Array.init n (fun i ->
      Array.init n (fun j ->
          let s = ref (if i = j then 1.0 else 0.0) in
          for k = 0 to n - 1 do
            s := !s +. (b.(k).(i) *. b.(k).(j))
          done;
          !s))

let rectangular tc ~elements =
  let nrows = dimension tc "nrows" in
  let ncols = dimension tc "ncols" in
  matrix tc ~elements ~nrows ~ncols
