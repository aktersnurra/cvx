open Cvx
open Cvx.Sparse

type settings = Scs.settings

let default_settings = Scs.default_settings

let describe : Scs.error -> string = function
  | Init_failed -> "setup failed"
  | Solve_failed _ -> "solve failed"
  | Invalid_data msg -> "invalid data: " ^ msg
  | Update_failed n -> Printf.sprintf "update failed (%d)" n
;;

let scs_cone (c : Cone_program.cones) : Scs.cone =
  { z = c.zero
  ; l = c.nonneg
  ; bu = [||]
  ; bl = [||]
  ; q = Array.of_list c.soc
  ; s = Array.of_list c.psd
  ; cs = [||]
  ; ep = c.exp
  ; ed = 0
  ; p = Array.of_list c.power
  }
;;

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
;;

let solver ?(settings = default_settings) () : Solver.t =
  (module struct
    (* SCS cannot replace P or A in a workspace, so the data is kept here and
       a change to either matrix sets the workspace up again. *)
    type t =
      { mutable scs : Scs.t
      ; mutable p : Csc.t
      ; mutable q : float array
      ; mutable a : Csc.t
      ; mutable b : float array
      ; cone : Scs.cone
      }

    let name = "SCS"
    let supports _ = true
    let used _ = name
    let error r = Result.map_error (fun e -> "SCS: " ^ describe e) r

    let setup (program : Cone_program.t) =
      let { Cone_program.p; q; a; b; cones } = program in
      let cone = scs_cone cones in
      Scs.setup ~settings ~c:q ~a ~b ~p ~cone ()
      |> Result.map (fun scs -> { scs; p; q; a; b; cone })
      |> error
    ;;

    let update t ?p ?q ?a ?b () =
      let or_current current = Option.value ~default:current in
      let p' = or_current t.p p
      and q' = or_current t.q q in
      let a' = or_current t.a a
      and b' = or_current t.b b in
      let result =
        if p = None && a = None
        then Scs.update t.scs ?b ?c:q ()
        else
          Scs.setup ~settings ~c:q' ~a:a' ~b:b' ~p:p' ~cone:t.cone ()
          |> Result.map (fun scs -> t.scs <- scs)
      in
      if Result.is_ok result
      then (
        t.p <- p';
        t.q <- q';
        t.a <- a';
        t.b <- b');
      error result
    ;;

    let solve ?warm_start t : (Solver.raw, Solver.failure) result =
      let prev_sol =
        Option.map
          (fun (w : Solver.raw) : Scs.solution ->
             { x = w.x; y = w.y; s = slack t.a t.b w.x })
          warm_start
      in
      match Scs.solve ~warm_start:(Option.is_some warm_start) ?prev_sol t.scs () with
      (* SCS has no status of its own for running out of iterations or
         time: it stops with its best guess and marks it inaccurate. *)
      | Ok (sol, { status = Solved; _ }) -> Ok { x = sol.x; y = sol.y }
      | Ok (sol, _) -> Error (Iteration_limit (Some { x = sol.x; y = sol.y }))
      | Error (Solve_failed (Infeasible, sol)) -> Error (Infeasible (Some sol.y))
      | Error (Solve_failed (Unbounded, _)) -> Error Unbounded
      | Error
          (Solve_failed
             ((Infeasible_inaccurate | Unbounded_inaccurate | Max_iter_reached), _)) ->
        Error (Iteration_limit None)
      | Error e -> Error (Failed ("SCS: " ^ describe e))
    ;;
  end)
;;
