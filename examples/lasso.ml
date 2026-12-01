(* Least squares with an l1 penalty. A larger penalty drives more entries of
   x to zero. *)

let () =
  let a =
    [| [| 1.0; 2.0; 0.0; 1.0 |]
     ; [| 0.0; 1.0; -1.0; 0.5 |]
     ; [| 3.0; 0.0; 1.0; -1.0 |]
     ; [| 1.0; 1.0; 1.0; 1.0 |]
     ; [| -2.0; 0.5; 0.0; 1.0 |]
    |]
  in
  let b = [| 1.0; 0.5; 2.0; 1.0; -0.5 |] in
  let x = Cvx.var ~name:"x" 4 in
  let problem lam =
    let open Cvx in
    let open Syntax in
    minimize
      (sum_squares ((mat a *@ x) - vec b) + (nonneg lam * norm1 x))
      ~subject_to:[ x >=. -1.; x <=. 1. ]
  in
  Format.printf "%a@.@." Cvx.pp (problem 1.0);
  (* No second-order cone is needed, so OSQP is chosen. *)
  let solver = Cvx.Solver.first_supported [ Cvx_osqp.solver (); Cvx_scs.solver () ] in
  List.iter
    (fun lam ->
       match Cvx.solve (Cvx.compile ~solver (problem lam)) with
       | Error e -> prerr_endline (Cvx.error_to_string e)
       | Ok sol ->
         Printf.printf
           "lambda = %4.1f  objective = %.4f  x = [%s]  (%s)\n"
           lam
           (Cvx.Solution.objective sol)
           (String.concat
              "; "
              (Array.to_list
                 (Array.map (Printf.sprintf "%.3f") (Cvx.Solution.value sol x))))
           (Cvx.Solution.solver sol))
    [ 0.0; 1.0; 5.0 ]
;;
