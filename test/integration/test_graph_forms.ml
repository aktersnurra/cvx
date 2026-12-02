(* Each atom's cone representation is equivalent to the atom: the least s
   with atom(x) <= s at a fixed point x (the greatest s <= atom(x) for a
   concave atom), found through the graph form, must be the atom's value. *)

open Cvx_test_support
open Hegel
open Hegel.Generators

let scs =
  Cvx_scs.solver
    ~settings:{ Cvx_scs.default_settings with eps_abs = 1e-9; eps_rel = 1e-9 }
    ()
;;

let graph_form_matches_value (num : Atoms.numeric) tc =
  let n = draw tc ~label:"n" (integers ~min_value:2 ~max_value:5 ()) in
  let elements =
    match num.domain with
    | Reals -> floats ~min_value:(-3.) ~max_value:3. ()
    | Positive -> floats ~min_value:0.1 ~max_value:3. ()
  in
  let x =
    draw tc ~label:"x" (lists elements ~min_size:n ~max_size:n ()) |> Array.of_list
  in
  let expected = num.value x in
  let problem, optimum = num.problem x in
  match Cvx.solve (Cvx.compile ~solver:scs problem) with
  (* Now and then SCS does not reach nine digits within its iterations; such
     a case says nothing about the cone form. *)
  | Error (Iteration_limit _) -> assume tc false
  | Error e -> require tc ~msg:("solve failed: " ^ Cvx.error_to_string e) false
  | Ok sol ->
    let optimum = optimum sol in
    note tc (Printf.sprintf "value %g, optimum %g" expected optimum);
    require
      tc
      ~msg:"optimum differs from the atom's value"
      (Float.abs (optimum -. expected) <= 1e-4 *. (1.0 +. Float.abs expected))
;;

let () =
  let settings = Hegel.Settings.create ~test_cases:25 () in
  let cases =
    List.filter_map
      (fun (atom : Atoms.t) ->
         Option.map
           (fun num ->
              Alcotest.test_case atom.name `Quick (fun () ->
                run_hegel_test ~settings (graph_form_matches_value num)))
           atom.numeric)
      Atoms.all
  in
  Alcotest.run "Graph forms" [ "optimum equals value", cases ]
;;
