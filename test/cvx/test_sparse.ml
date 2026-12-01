open Cvx.Sparse
open Hegel
open Hegel.Generators
open Cvx_test_support
open Gen

let float_arr = Alcotest.(array (float 1e-10))
let int_arr = Alcotest.(array int)

(* Reference reading of the CSC layout, independent of the constructors. *)
let dense_of_csc (c : Csc.t) =
  let m = Array.make_matrix c.nrows c.ncols 0.0 in
  for j = 0 to c.ncols - 1 do
    for k = c.col_pointers.(j) to c.col_pointers.(j + 1) - 1 do
      m.(c.row_indices.(k)).(j) <- c.values.(k)
    done
  done;
  m
;;

let count_matrix p m =
  Array.fold_left
    (fun acc row -> Array.fold_left (fun acc v -> if p v then acc + 1 else acc) acc row)
    0
    m
;;

let require_well_formed tc (c : Csc.t) =
  let nnz = Array.length c.values in
  require tc ~msg:"one row index per value" (Array.length c.row_indices = nnz);
  require tc ~msg:"ncols + 1 column pointers" (Array.length c.col_pointers = c.ncols + 1);
  require tc ~msg:"column pointers start at 0" (c.col_pointers.(0) = 0);
  require tc ~msg:"column pointers end at nnz" (c.col_pointers.(c.ncols) = nnz);
  for j = 0 to c.ncols - 1 do
    let lo = c.col_pointers.(j)
    and hi = c.col_pointers.(j + 1) in
    require tc ~msg:"column pointers are nondecreasing" (lo <= hi);
    for k = lo to hi - 1 do
      let i = c.row_indices.(k) in
      require tc ~msg:"row index in range" (0 <= i && i < c.nrows);
      require
        tc
        ~msg:"row indices strictly increase within a column"
        (k = lo || c.row_indices.(k - 1) < i)
    done
  done
;;

let raises_invalid_argument f =
  match f () with
  | _ -> false
  | exception Invalid_argument _ -> true
;;

(* Triplets inside an nrows x ncols matrix. Dimensions may be zero, in which
   case there are no valid positions and the list is empty. *)
let triplets tc =
  let nrows = draw tc ~label:"nrows" (integers ~min_value:0 ~max_value:8 ()) in
  let ncols = draw tc ~label:"ncols" (integers ~min_value:0 ~max_value:8 ()) in
  let entries =
    if nrows = 0 || ncols = 0
    then []
    else
      draw
        tc
        ~label:"entries"
        (lists
           (tuples3
              (integers ~min_value:0 ~max_value:(nrows - 1) ())
              (integers ~min_value:0 ~max_value:(ncols - 1) ())
              finite)
           ())
  in
  nrows, ncols, entries
;;

(* Csc.of_triplets *)

let triplets_sum_at_each_position tc =
  let nrows, ncols, entries = triplets tc in
  let expected = Array.make_matrix nrows ncols 0.0 in
  List.iter (fun (i, j, v) -> expected.(i).(j) <- expected.(i).(j) +. v) entries;
  let c = Csc.of_triplets ~nrows ~ncols entries in
  require tc ~msg:"dimensions" (c.nrows = nrows && c.ncols = ncols);
  require tc ~msg:"matrix differs from the summed triplets" (dense_of_csc c = expected)
;;

let triplets_well_formed tc =
  let nrows, ncols, entries = triplets tc in
  require_well_formed tc (Csc.of_triplets ~nrows ~ncols entries)
;;

(* The matrix stores exactly [expected] entries. *)
let stores tc c expected =
  let stored = Csc.nnz c in
  require
    tc
    ~msg:(Printf.sprintf "%d entries stored, %d expected" stored expected)
    (stored = expected)
;;

let triplets_store_every_position tc =
  let nrows, ncols, entries = triplets tc in
  let positions = List.sort_uniq compare (List.map (fun (i, j, _) -> i, j) entries) in
  let c = Csc.of_triplets ~nrows ~ncols entries in
  stores tc c (List.length positions)
;;

(* The pattern must not depend on the values, zeros included: a later update
   writes new values into the same slots. *)
let triplets_pattern_ignores_values tc =
  let nrows, ncols, entries = triplets tc in
  let others =
    List.map
      (fun (i, j, _) ->
         let v =
           draw tc ~label:"v" (one_of [ finite; floats ~min_value:0.0 ~max_value:0.0 () ])
         in
         i, j, v)
      entries
  in
  let a = Csc.of_triplets ~nrows ~ncols entries in
  let b = Csc.of_triplets ~nrows ~ncols others in
  require tc ~msg:"same positions gave different patterns" (Csc.same_pattern a b);
  require tc ~msg:"row indices differ" (a.row_indices = b.row_indices);
  require tc ~msg:"column pointers differ" (a.col_pointers = b.col_pointers)
;;

let triplets_reject_bad_input tc =
  let nrows = dimension tc "nrows"
  and ncols = dimension tc "ncols" in
  let bad =
    draw_silent
      tc
      (sampled_from
         [ nrows, 0, 1.0
         ; 0, ncols, 1.0
         ; -1, 0, 1.0
         ; 0, -1, 1.0
         ; 0, 0, Float.nan
         ; 0, 0, Float.infinity
         ; 0, 0, Float.neg_infinity
         ])
  in
  let i, j, v = bad in
  note tc (Printf.sprintf "bad entry: (%d, %d, %f)" i j v);
  require
    tc
    ~msg:"bad entry accepted"
    (raises_invalid_argument (fun () -> Csc.of_triplets ~nrows ~ncols [ 0, 0, 1.0; bad ]))
;;

let same_pattern_detects_a_moved_entry tc =
  let nrows = dimension tc "nrows"
  and ncols = dimension tc "ncols" in
  assume tc (nrows * ncols >= 2);
  let cell = integers ~min_value:0 ~max_value:((nrows * ncols) - 1) () in
  let a = draw tc ~label:"a" cell
  and b = draw tc ~label:"b" cell in
  assume tc (a <> b);
  let at k = Csc.of_triplets ~nrows ~ncols [ k / ncols, k mod ncols, 1.0 ] in
  require
    tc
    ~msg:"different positions reported as the same pattern"
    (not (Csc.same_pattern (at a) (at b)))
;;

(* Csc.upper_triangle *)

let upper_triangle_keeps_upper_only tc =
  let m = square tc ~elements:finite in
  let u = Csc.upper_triangle (Csc.of_dense m) in
  let expected =
    Array.mapi (fun i row -> Array.mapi (fun j v -> if j >= i then v else 0.0) row) m
  in
  require_well_formed tc u;
  require tc ~msg:"not upper triangular" (Csc.is_upper_triangular u);
  require tc ~msg:"upper triangle changed" (dense_of_csc u = expected)
;;

let is_upper_triangular_matches_dense tc =
  let m =
    square tc ~elements:(one_of [ finite; floats ~min_value:0.0 ~max_value:0.0 () ])
  in
  let below = ref false in
  Array.iteri
    (fun i row -> Array.iteri (fun j v -> if j < i && v <> 0.0 then below := true) row)
    m;
  require
    tc
    ~msg:"disagrees with the dense matrix"
    (Csc.is_upper_triangular (Csc.of_dense m) = not !below)
;;

(* Csc.of_dense *)

let csc_roundtrip tc =
  let m = rectangular tc ~elements:finite in
  require
    tc
    ~msg:"dense -> csc -> dense changed the matrix"
    (dense_of_csc (Csc.of_dense m) = m)
;;

let csc_well_formed tc =
  let m = rectangular tc ~elements:finite in
  let c = Csc.of_dense m in
  require tc ~msg:"dimensions" (c.nrows = Array.length m && c.ncols = Array.length m.(0));
  require_well_formed tc c
;;

let csc_stores_exactly_the_nonzeros tc =
  let m = rectangular tc ~elements:finite in
  let c = Csc.of_dense m in
  require tc ~msg:"a stored value is zero" (Array.for_all (fun v -> v <> 0.0) c.values);
  stores tc c (count_matrix (fun v -> v <> 0.0) m)
;;

let csc_eps_drops_small_entries tc =
  let m = rectangular tc ~elements:finite in
  let eps = draw tc ~label:"eps" (floats ~min_value:0.0 ~max_value:1e6 ()) in
  let c = Csc.of_dense ~eps m in
  require
    tc
    ~msg:"a stored value is within eps of zero"
    (Array.for_all (fun v -> Float.abs v > eps) c.values);
  stores tc c (count_matrix (fun v -> Float.abs v > eps) m)
;;

let csc_rejects_non_finite tc =
  let m = rectangular tc ~elements:finite in
  let i = draw tc ~label:"i" (integers ~min_value:0 ~max_value:(Array.length m - 1) ()) in
  let j =
    draw tc ~label:"j" (integers ~min_value:0 ~max_value:(Array.length m.(0) - 1) ())
  in
  m.(i).(j)
  <- draw_silent tc (sampled_from [ Float.nan; Float.infinity; Float.neg_infinity ]);
  require
    tc
    ~msg:"non-finite entry accepted"
    (raises_invalid_argument (fun () -> Csc.of_dense m))
;;

let csc_rejects_ragged tc =
  let m = rectangular tc ~elements:finite in
  assume tc (Array.length m >= 2);
  let i =
    draw tc ~label:"row" (integers ~min_value:1 ~max_value:(Array.length m - 1) ())
  in
  m.(i) <- Array.append m.(i) [| 1.0 |];
  require
    tc
    ~msg:"ragged matrix accepted"
    (raises_invalid_argument (fun () -> Csc.of_dense m))
;;

(* Exact layouts *)

let test_csc_full () =
  let csc = Csc.of_dense [| [| 1.0; 2.0 |]; [| 3.0; 4.0 |] |] in
  Alcotest.(check int) "nrows" 2 csc.nrows;
  Alcotest.(check int) "ncols" 2 csc.ncols;
  Alcotest.check float_arr "values" [| 1.0; 3.0; 2.0; 4.0 |] csc.values;
  Alcotest.check int_arr "row_indices" [| 0; 1; 0; 1 |] csc.row_indices;
  Alcotest.check int_arr "col_pointers" [| 0; 2; 4 |] csc.col_pointers
;;

let test_csc_all_zeros () =
  let csc = Csc.of_dense [| [| 0.0; 0.0 |]; [| 0.0; 0.0 |] |] in
  Alcotest.check float_arr "values" [||] csc.values;
  Alcotest.check int_arr "row_indices" [||] csc.row_indices;
  Alcotest.check int_arr "col_pointers" [| 0; 0; 0 |] csc.col_pointers
;;

let test_csc_single_column () =
  let csc = Csc.of_dense [| [| 1.0 |]; [| 0.0 |]; [| 3.0 |] |] in
  Alcotest.(check int) "nrows" 3 csc.nrows;
  Alcotest.(check int) "ncols" 1 csc.ncols;
  Alcotest.check float_arr "values" [| 1.0; 3.0 |] csc.values;
  Alcotest.check int_arr "row_indices" [| 0; 2 |] csc.row_indices;
  Alcotest.check int_arr "col_pointers" [| 0; 2 |] csc.col_pointers
;;

let test_csc_rejects_empty () =
  Alcotest.check_raises
    "no rows"
    (Invalid_argument "Csc.of_dense: matrix has no rows")
    (fun () -> ignore (Csc.of_dense [||]));
  Alcotest.check_raises
    "no cols"
    (Invalid_argument "Csc.of_dense: matrix has no cols")
    (fun () -> ignore (Csc.of_dense [| [||] |]))
;;

let test_triplets_layout () =
  (* Out of order, with a duplicate and an explicit zero. *)
  let csc =
    Csc.of_triplets ~nrows:3 ~ncols:2 [ 2, 1, 5.0; 0, 0, 1.0; 2, 0, 0.0; 0, 0, 2.0 ]
  in
  Alcotest.check float_arr "values" [| 3.0; 0.0; 5.0 |] csc.values;
  Alcotest.check int_arr "row_indices" [| 0; 2; 2 |] csc.row_indices;
  Alcotest.check int_arr "col_pointers" [| 0; 2; 3 |] csc.col_pointers
;;

let test_triplets_empty () =
  let csc = Csc.of_triplets ~nrows:0 ~ncols:3 [] in
  Alcotest.(check int) "nnz" 0 (Csc.nnz csc);
  Alcotest.check int_arr "col_pointers" [| 0; 0; 0; 0 |] csc.col_pointers
;;

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run
    "Sparse"
    [ ( "Csc.of_triplets"
      , [ case "sums triplets at each position" (property triplets_sum_at_each_position)
        ; case "layout is well formed" (property triplets_well_formed)
        ; case "stores every position given" (property triplets_store_every_position)
        ; case "pattern ignores values" (property triplets_pattern_ignores_values)
        ; case "rejects bad input" (property triplets_reject_bad_input)
        ; case
            "same_pattern detects a moved entry"
            (property same_pattern_detects_a_moved_entry)
        ; case "layout" test_triplets_layout
        ; case "no rows" test_triplets_empty
        ] )
    ; ( "Csc.upper_triangle"
      , [ case "keeps the upper triangle only" (property upper_triangle_keeps_upper_only)
        ; case
            "is_upper_triangular matches dense"
            (property is_upper_triangular_matches_dense)
        ] )
    ; ( "Csc.of_dense"
      , [ case "roundtrip through dense" (property csc_roundtrip)
        ; case "layout is well formed" (property csc_well_formed)
        ; case "stores exactly the nonzeros" (property csc_stores_exactly_the_nonzeros)
        ; case "eps drops small entries" (property csc_eps_drops_small_entries)
        ; case "rejects non-finite entries" (property csc_rejects_non_finite)
        ; case "rejects ragged rows" (property csc_rejects_ragged)
        ; case "full matrix" test_csc_full
        ; case "all zeros" test_csc_all_zeros
        ; case "single column" test_csc_single_column
        ; case "rejects empty" test_csc_rejects_empty
        ] )
    ]
;;
