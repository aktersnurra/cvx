let () =
  let open Bindings in
  let found =
    Layout_check.mismatches ~header:"osqp/osqp.h"
      [
        Struct osqp_csc_matrix;
        Struct osqp_solution;
        Struct osqp_settings;
        Struct osqp_info;
        Struct osqp_solver;
      ]
  in
  List.iter prerr_endline found;
  if found <> [] then exit 1
