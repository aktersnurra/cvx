open Cvx
open Cvx.Sparse

type settings = Scs.settings

let default_settings = Scs.default_settings

let describe : Scs.error -> string = function
  | Init_failed -> "setup failed"
  | Solve_failed _ -> "solve failed"
  | Invalid_data msg -> "invalid data: " ^ msg
  | Update_failed n -> Printf.sprintf "update failed (%d)" n

let scs_cone (c : Cone_program.cones) : Scs.cone =
  {
    z = c.zero;
    l = c.nonneg;
    bu = [||];
    bl = [||];
    q = Array.of_list c.soc;
    s = [||];
    cs = [||];
    ep = c.exp;
    ed = 0;
    p = Array.of_list c.power;
  }

(* s = b - Ax *)
let slack (a : Csc.t) b x =
  let s = Array.copy b in
  for j = 0 to a.ncols - 1 do
    for k = a.col_pointers.(j) to a.col_pointers.(j + 1) - 1 do
      let i = a.row_indices.(k) in
      s.(i) <- s.(i) -. (a.values.(k) *. x.(j))
    done
  done;
  s

let solver ?(settings = default_settings) () : Solver.t =
  (module struct
    type t = { scs : Scs.t; a : Csc.t; mutable b : float array }

    let name = "SCS"
    let supports _ = true
    let used _ = name
    let error r = Result.map_error (fun e -> "SCS: " ^ describe e) r

    let setup (program : Cone_program.t) =
      Scs.setup ~settings ~c:program.q ~a:program.a ~b:program.b ~p:program.p
        ~cone:(scs_cone program.cones) ()
      |> Result.map (fun scs -> { scs; a = program.a; b = program.b })
      |> error

    let update t ?q ?b () =
      let result = Scs.update t.scs ?b ?c:q () |> error in
      (match (result, b) with Ok (), Some b -> t.b <- b | _ -> ());
      result

    let solve ?warm_start t : (Solver.raw, Solver.failure) result =
      let prev_sol =
        Option.map
          (fun (w : Solver.raw) : Scs.solution ->
            { x = w.x; y = w.y; s = slack t.a t.b w.x })
          warm_start
      in
      match
        Scs.solve ~warm_start:(Option.is_some warm_start) ?prev_sol t.scs ()
      with
      | Ok (sol, info) ->
          let status : Solver.status =
            match info.status with
            | Solved -> Optimal
            | _ -> Optimal_inaccurate
          in
          Ok { x = sol.x; y = sol.y; status }
      | Error (Solve_failed (Infeasible | Infeasible_inaccurate)) ->
          Error Infeasible
      | Error (Solve_failed (Unbounded | Unbounded_inaccurate)) ->
          Error Unbounded
      | Error (Solve_failed Max_iter_reached) -> Error Iteration_limit
      | Error e -> Error (Failed ("SCS: " ^ describe e))
  end)
