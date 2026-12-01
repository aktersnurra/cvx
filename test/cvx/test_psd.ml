open Cvx
open Hegel
open Hegel.Generators
open Cvx_test_support
open Gen

let entries = floats ~min_value:(-10.) ~max_value:10. ()

(* BᵀB for a k x n matrix B: positive semidefinite, singular when k < n. *)
let gram b n =
  Array.init n (fun i ->
      Array.init n (fun j ->
          Array.fold_left (fun acc row -> acc +. (row.(i) *. row.(j))) 0.0 b))

let near a b =
  let scale =
    Array.fold_left
      (Array.fold_left (fun m v -> Float.max m (Float.abs v)))
      1.0 a
  in
  let ok = ref true in
  Array.iteri
    (fun i row ->
      Array.iteri
        (fun j v ->
          if Float.abs (v -. b.(i).(j)) > 1e-7 *. scale then ok := false)
        row)
    a;
  !ok

let rejects f =
  match f () with _ -> false | exception Invalid_argument _ -> true

let accepts_and_reproduces_gram tc =
  let n = dimension tc "n" in
  let k = draw tc ~label:"k" (integers ~min_value:0 ~max_value:n ()) in
  let b =
    if k = 0 then [||]
    else matrix ~label:"b" tc ~elements:entries ~nrows:k ~ncols:n
  in
  let a = gram b n in
  let p = Psd.of_matrix a in
  require tc ~msg:"dimension" (Psd.dim p = n);
  require tc ~msg:"FᵀF differs from the matrix" (near a (Psd.to_matrix p));
  require tc ~msg:"more factor rows than the dimension"
    (Array.length (Psd.factor p) <= n)

let of_factor_reproduces tc =
  let n = dimension tc "n" in
  let k = draw tc ~label:"k" (integers ~min_value:1 ~max_value:4 ()) in
  let f = matrix ~label:"f" tc ~elements:entries ~nrows:k ~ncols:n in
  let d =
    draw tc ~label:"d"
      (lists
         (floats ~min_value:0. ~max_value:10. ())
         ~min_size:n ~max_size:n ())
    |> Array.of_list
  in
  let expected = gram f n in
  Array.iteri (fun i v -> expected.(i).(i) <- expected.(i).(i) +. v) d;
  require tc ~msg:"FᵀF + diag differs"
    (near expected (Psd.to_matrix (Psd.of_factor ~diag:d f)))

let rejects_negative_direction tc =
  let n = dimension tc "n" in
  let b = matrix ~label:"b" tc ~elements:entries ~nrows:n ~ncols:n in
  let a = gram b n in
  let i = draw tc ~label:"i" (integers ~min_value:0 ~max_value:(n - 1) ()) in
  let shift =
    draw tc ~label:"shift" (floats ~min_value:0.5 ~max_value:10. ())
  in
  (* Subtracting more than its largest eigenvalue from the whole diagonal
     leaves no nonnegative eigenvalue at all; here one entry goes below zero,
     which is already enough. *)
  a.(i).(i) <- -.shift;
  require tc ~msg:"a matrix with a negative diagonal entry was accepted"
    (rejects (fun () -> Psd.of_matrix a))

let rejects_asymmetric tc =
  let n = dimension tc "n" in
  assume tc (n >= 2);
  let a = gram (matrix ~label:"b" tc ~elements:entries ~nrows:n ~ncols:n) n in
  let i = draw tc ~label:"i" (integers ~min_value:0 ~max_value:(n - 2) ()) in
  let bad =
    draw_silent tc
      (sampled_from [ a.(i).(i + 1) +. 1.0; Float.nan; Float.infinity ])
  in
  a.(i).(i + 1) <- bad;
  require tc ~msg:"an asymmetric or non-finite matrix was accepted"
    (rejects (fun () -> Psd.of_matrix a))

let test_boundaries () =
  let accepted m =
    match Psd.of_matrix m with
    | _ -> true
    | exception Invalid_argument _ -> false
  in
  Alcotest.(check bool)
    "zero matrix" true
    (accepted [| [| 0.0; 0.0 |]; [| 0.0; 0.0 |] |]);
  Alcotest.(check int)
    "zero matrix has no factor rows" 0
    (Array.length (Psd.factor (Psd.of_matrix [| [| 0.0 |] |])));
  Alcotest.(check bool)
    "rank one" true
    (accepted [| [| 1.0; 1.0 |]; [| 1.0; 1.0 |] |]);
  Alcotest.(check bool)
    "indefinite, zero diagonal" false
    (accepted [| [| 0.0; 1.0 |]; [| 1.0; 0.0 |] |]);
  Alcotest.(check bool)
    "indefinite" false
    (accepted [| [| 1.0; 2.0 |]; [| 2.0; 1.0 |] |]);
  Alcotest.(check bool) "negative definite" false (accepted [| [| -1.0 |] |]);
  Alcotest.(check bool) "not square" false (accepted [| [| 1.0; 0.0 |] |]);
  Alcotest.(check bool) "empty" false (accepted [||]);
  Alcotest.(check bool)
    "negative diag in of_factor" true
    (rejects (fun () -> Psd.of_factor ~diag:[| -1.0 |] [||]))

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run "Psd"
    [
      ( "of_matrix",
        [
          case "accepts BᵀB of any rank" (property accepts_and_reproduces_gram);
          case "rejects a negative diagonal entry"
            (property rejects_negative_direction);
          case "rejects asymmetric and non-finite" (property rejects_asymmetric);
          case "boundaries" test_boundaries;
        ] );
      ( "of_factor",
        [ case "reproduces FᵀF + diag" (property of_factor_reproduces) ] );
    ]
