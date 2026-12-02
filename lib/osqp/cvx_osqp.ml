open Cvx

type settings = Osqp.settings

let default_settings = Osqp.default_settings

(* OSQP treats any bound of this magnitude or more as infinite. *)
let infinity_bound = 1e30

let describe : Osqp.error -> string = function
  | Setup_failed n -> Printf.sprintf "setup failed (%d)" n
  | Solve_failed _ -> "solve failed"
  | Setting_failed n -> Printf.sprintf "setting failed (%d)" n
  | Solution_failed n -> Printf.sprintf "reading the solution failed (%d)" n
  | Warm_start_failed n -> Printf.sprintf "warm start failed (%d)" n
  | Update_vectors_failed n -> Printf.sprintf "vector update failed (%d)" n
  | Update_matrices_failed n -> Printf.sprintf "matrix update failed (%d)" n
  | Invalid_data msg -> "invalid data: " ^ msg
;;

(* Ax + s = b with s = 0 is b <= Ax <= b; with s >= 0 it is Ax <= b. *)
let lower (cones : Cone_program.cones) b =
  Array.mapi (fun i v -> if i < cones.zero then v else -.infinity_bound) b
;;

let solver ?(settings = default_settings) () : Solver.t =
  (module struct
    type t =
      { osqp : Osqp.t
      ; cones : Cone_program.cones
      }

    let name = "OSQP"
    let supports = Cone_program.is_qp
    let used _ = name
    let error r = Result.map_error (fun e -> "OSQP: " ^ describe e) r

    let setup (program : Cone_program.t) =
      if not (supports program)
      then Error "OSQP: the program has cones other than zero and nonnegative"
      else
        Osqp.setup
          ~settings
          ~p:program.p
          ~q:program.q
          ~a:program.a
          ~l:(lower program.cones program.b)
          ~u:program.b
          ()
        |> Result.map (fun osqp -> { osqp; cones = program.cones })
        |> error
    ;;

    let update t ?p ?q ?a ?b () =
      let matrices =
        if p = None && a = None then Ok () else Osqp.update_matrices t.osqp ?p ?a ()
      in
      Result.bind matrices (fun () ->
        Osqp.update_vectors t.osqp ?q ?l:(Option.map (lower t.cones) b) ?u:b ())
      |> error
    ;;

    let solve ?warm_start t : (Solver.raw, Solver.failure) result =
      let started =
        match warm_start with
        | None -> Ok ()
        | Some (w : Solver.raw) -> Osqp.warm_start t.osqp ~x:w.x ~y:w.y ()
      in
      match Result.bind started (fun () -> Osqp.solve t.osqp) with
      | Ok sol when sol.accurate -> Ok { x = sol.x; y = sol.y }
      (* What OSQP marks inaccurate is where it stood when it ran out of
         iterations: close by a looser measure, but not what was asked for. *)
      | Ok sol -> Error (Iteration_limit (Some { x = sol.x; y = sol.y }))
      | Error (Solve_failed Primal_infeasible) ->
        Error
          (Infeasible (Result.to_option (Osqp.primal_infeasibility_certificate t.osqp)))
      | Error (Solve_failed Dual_infeasible) -> Error Unbounded
      | Error
          (Solve_failed
             ( Max_iter_reached
             | Time_limit_reached
             | Primal_infeasible_inaccurate
             | Dual_infeasible_inaccurate )) -> Error (Iteration_limit None)
      | Error e -> Error (Failed ("OSQP: " ^ describe e))
    ;;
  end)
;;
