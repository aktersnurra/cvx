(* Receding-horizon control of a double integrator. The problem is compiled
   once; each step only supplies the current state and re-solves. *)

let horizon = 20

let () =
  let open Cvx in
  let x = var_seq ~name:"x" (horizon + 1) 2 in
  let u = var_seq ~name:"u" horizon 1 in
  let x0 = param "x0" 2 in
  let problem =
    let open Syntax in
    let a = mat [| [| 1.0; 0.1 |]; [| 0.0; 1.0 |] |] in
    let b = mat [| [| 0.005 |]; [| 0.1 |] |] in
    let q = psd [| [| 1.0; 0.0 |]; [| 0.0; 0.1 |] |]
    and r = psd [| [| 0.01 |] |] in
    minimize
      (sum_for horizon (fun t -> quad_form x.%(succ t) q + quad_form u.%(t) r))
      ~subject_to:
        [
          x.%(0) == x0;
          for_all horizon (fun t ->
              [
                x.%(succ t) == (a *@ x.%(t)) + (b *@ u.%(t));
                norm_inf u.%(t) <=. 1.;
              ]);
        ]
  in
  match compile ~solver:(Cvx_osqp.solver ()) problem with
  | Error e -> prerr_endline (error_to_string e)
  | Ok compiled ->
      let state = ref [| 2.0; 0.0 |] in
      let previous = ref None in
      for step = 0 to 14 do
        match
          solve ?warm_start:!previous ~params:[ bind x0 !state ] compiled
        with
        | Error e -> prerr_endline (error_to_string e)
        | Ok sol ->
            let input = (Solution.value sol (get u 0)).(0) in
            Printf.printf
              "step %2d  position %7.4f  velocity %7.4f  input %7.4f\n" step
              !state.(0) !state.(1) input;
            previous := Some sol;
            (* Apply the first input; the plant follows the model. *)
            state := Solution.value sol (get x 1)
      done
