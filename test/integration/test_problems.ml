(* Whole problems, written in the DSL and solved by the real solvers. *)

let osqp =
  Cvx_osqp.solver
    ~settings:
      { Cvx_osqp.default_settings with eps_abs = 1e-8; eps_rel = 1e-8; polishing = true }
    ()
;;

let scs =
  Cvx_scs.solver
    ~settings:{ Cvx_scs.default_settings with eps_abs = 1e-9; eps_rel = 1e-9 }
    ()
;;

let both = [ "OSQP", osqp; "SCS", scs ]

let ok = function
  | Ok x -> x
  | Error e -> Alcotest.failf "unexpected error: %s" (Cvx.error_to_string e)
;;

let solve_with solver problem = Cvx.compile ~solver problem |> Cvx.solve |> ok
let close = Alcotest.(check (float 1e-4))
let close_arr = Alcotest.(check (array (float 1e-4)))

(* Projection of (0.5, 0.2, -0.3) onto the simplex is (0.65, 0.35, 0). *)
let test_least_squares () =
  let open Cvx in
  let open Syntax in
  let x = var ~name:"x" 3 in
  let problem =
    minimize
      (sum_squares (x - vec [| 0.5; 0.2; -0.3 |]))
      ~subject_to:[ sum x ==. 1.; x >=. 0. ]
  in
  List.iter
    (fun (name, solver) ->
       let sol = solve_with solver problem in
       close_arr (name ^ " x") [| 0.65; 0.35; 0.0 |] (Solution.value sol x);
       close (name ^ " objective") 0.135 (Solution.objective sol))
    both
;;

(* The QP used in the OSQP wrapper tests: optimum (0.3, 0.7). *)
let test_box_qp () =
  let open Cvx in
  let open Syntax in
  let x = var 2 in
  let p = psd [| [| 4.0; 1.0 |]; [| 1.0; 2.0 |] |] in
  let problem =
    minimize
      ((nonneg 0.5 * quad_form x p) + dot [| 1.0; 1.0 |] x)
      ~subject_to:[ sum x ==. 1.; x >=. 0.; x <=. 0.7 ]
  in
  List.iter
    (fun (name, solver) ->
       let sol = solve_with solver problem in
       close_arr (name ^ " x") [| 0.3; 0.7 |] (Solution.value sol x);
       close (name ^ " objective") 1.88 (Solution.objective sol))
    both
;;

let test_lp_maximize () =
  let open Cvx in
  let open Syntax in
  let x = var 2 in
  let problem = maximize (dot [| 1.0; 2.0 |] x) ~subject_to:[ sum x <=. 1.; x >=. 0. ] in
  List.iter
    (fun (name, solver) ->
       let sol = solve_with solver problem in
       close_arr (name ^ " x") [| 0.0; 1.0 |] (Solution.value sol x);
       close (name ^ " objective") 2.0 (Solution.objective sol))
    both
;;

(* The lasso example of the spec. It has no second-order cone, so OSQP
   solves it too. *)
let lasso a b lam =
  let open Cvx in
  let open Syntax in
  let x = var ~name:"x" 3 in
  ( x
  , minimize
      (sum_squares ((mat a *@ x) - vec b) + (nonneg lam * norm1 x))
      ~subject_to:[ sum x ==. 1.; x >=. 0. ] )
;;

let test_lasso () =
  let a =
    [| [| 1.0; 2.0; 0.0 |]
     ; [| 0.0; 1.0; -1.0 |]
     ; [| 3.0; 0.0; 1.0 |]
     ; [| 1.0; 1.0; 1.0 |]
    |]
  in
  let b = [| 1.0; 0.5; 2.0; 1.0 |] in
  let x, problem = lasso a b 0.3 in
  let o = solve_with osqp problem
  and s = solve_with scs problem in
  close_arr "solvers agree" (Cvx.Solution.value o x) (Cvx.Solution.value s x);
  close "sum" 1.0 (Array.fold_left ( +. ) 0.0 (Cvx.Solution.value o x));
  Alcotest.(check string) "solver name" "OSQP" (Cvx.Solution.solver o)
;;

(* Linear-quadratic MPC with a parameter for the initial state. *)
let mpc ~input_bound ~a ~b ~horizon:h =
  let open Cvx in
  let open Syntax in
  let x = var_seq ~name:"x" Stdlib.(h + 1) 2 in
  let u = var_seq ~name:"u" h 1 in
  let x0 = param "x0" 2 in
  let a = mat a
  and b = mat b in
  let q = psd [| [| 1.0; 0.0 |]; [| 0.0; 1.0 |] |]
  and r = psd [| [| 0.1 |] |] in
  ( x0
  , x
  , u
  , minimize
      (sum_for h (fun t -> quad_form x.%(succ t) q + quad_form u.%(t) r))
      ~subject_to:
        [ x.%(0) == x0
        ; for_all h (fun t ->
            [ x.%(succ t) == (a *@ x.%(t)) + (b *@ u.%(t)); input_bound u.%(t) <=. 1. ])
        ] )
;;

let dynamics_a = [| [| 1.0; 0.1 |]; [| 0.0; 1.0 |] |]
let dynamics_b = [| [| 0.005 |]; [| 0.1 |] |]

(* Receding horizon on one compiled problem. Each step must match a problem
   built from scratch with the state as a constant. *)
let test_mpc_loop () =
  let open Cvx in
  let h = 10 in
  let x0, x, u, problem =
    mpc ~input_bound:norm_inf ~a:dynamics_a ~b:dynamics_b ~horizon:h
  in
  let compiled = compile ~solver:osqp problem in
  Alcotest.(check bool) "a QP" true (Cone_program.is_qp (Compiled.program compiled));
  let state = ref [| 1.0; -0.5 |] in
  let previous = ref None in
  for _ = 1 to 5 do
    let sol = solve ?warm_start:!previous ~params:[ bind x0 !state ] compiled |> ok in
    previous := Some sol;
    let fresh =
      let open Syntax in
      let x' = var_seq Stdlib.(h + 1) 2
      and u' = var_seq h 1 in
      let a = mat dynamics_a
      and b = mat dynamics_b in
      let p =
        minimize
          (sum_for h (fun t ->
             sum_squares x'.%(succ t) + (nonneg 0.1 * sum_squares u'.%(t))))
          ~subject_to:
            [ x'.%(0) == vec !state
            ; for_all h (fun t ->
                [ x'.%(succ t) == (a *@ x'.%(t)) + (b *@ u'.%(t))
                ; norm_inf u'.%(t) <=. 1.
                ])
            ]
      in
      let s = solve_with osqp p in
      Solution.objective s, Solution.value s (get u' 0)
    in
    close "objective matches a fresh compile" (fst fresh) (Solution.objective sol);
    close_arr
      "first input matches a fresh compile"
      (snd fresh)
      (Solution.value sol (get u 0));
    close_arr "starts at the given state" !state (Solution.value sol (get x 0));
    state := Solution.value sol (get x 1)
  done
;;

let test_mpc_soc () =
  let open Cvx in
  let x0, _, u, problem = mpc ~input_bound:norm2 ~a:dynamics_a ~b:dynamics_b ~horizon:5 in
  (match compile ~solver:osqp problem with
   | exception Invalid_argument msg ->
     Alcotest.(check bool)
       "names the cone"
       true
       (String.ends_with ~suffix:"the second-order cone this problem needs" msg)
   | _ -> Alcotest.fail "OSQP accepted a second-order cone");
  let auto = Solver.first_supported [ osqp; scs ] in
  let compiled = compile ~solver:auto problem in
  Alcotest.(check string) "falls back to SCS" "SCS" (Compiled.solver compiled);
  let sol = solve ~params:[ bind x0 [| 5.0; 0.0 |] ] compiled |> ok in
  Alcotest.(check bool)
    "input within its bound"
    true
    (Float.abs (Solution.value sol (get u 0)).(0) <= 1.0 +. 1e-6)
;;

let test_missing_parameter () =
  let open Cvx in
  let x0, _, _, problem =
    mpc ~input_bound:norm_inf ~a:dynamics_a ~b:dynamics_b ~horizon:2
  in
  let compiled = compile ~solver:osqp problem in
  (match solve compiled with
   | exception Invalid_argument msg ->
     Alcotest.(check string) "message" "Cvx.solve: parameter x0 has no value" msg
   | _ -> Alcotest.fail "expected a missing parameter to be refused");
  match bind x0 [| Float.nan; 0.0 |] with
  | exception Invalid_argument _ -> ()
  | _ -> Alcotest.fail "expected a value that is not a number to be refused"
;;

(* A parameter in the linear term of the objective lands in q. *)
let test_parameter_in_objective () =
  let open Cvx in
  let open Syntax in
  let w = var 3 in
  let mu = param "mu" 3 in
  let problem =
    maximize (dot_param mu w - sum_squares w) ~subject_to:[ sum w ==. 1.; w >=. 0. ]
  in
  List.iter
    (fun (name, solver) ->
       let compiled = compile ~solver problem in
       List.iter
         (fun values ->
            let sol = solve ~params:[ mu := values ] compiled |> ok in
            let fresh =
              solve_with
                solver
                (maximize
                   (dot values w - sum_squares w)
                   ~subject_to:[ sum w ==. 1.; w >=. 0. ])
            in
            close_arr
              (name ^ " matches a fresh compile")
              (Solution.value fresh w)
              (Solution.value sol w))
         [ [| 0.1; 0.2; 0.3 |]; [| 3.0; 0.0; -1.0 |]; [| 0.0; 0.0; 0.0 |] ])
    both
;;

(* A parameter that multiplies a variable in a constraint lands in A.
   Minimizing |w|^2 subject to mu'w >= 1 gives w = mu / |mu|^2. *)
let test_parameter_in_constraint_matrix () =
  let open Cvx in
  let open Syntax in
  let w = var 2
  and mu = param "mu" 2 in
  let problem = minimize (sum_squares w) ~subject_to:[ dot_param mu w >=. 1. ] in
  List.iter
    (fun (name, solver) ->
       let compiled = compile ~solver problem in
       let previous = ref None in
       List.iter
         (fun (m : float array) ->
            let sol =
              solve ?warm_start:previous.contents ~params:[ bind mu m ] compiled |> ok
            in
            previous.contents <- Some sol;
            let expected =
              Stdlib.(Array.map (fun v -> v /. ((m.(0) *. m.(0)) +. (m.(1) *. m.(1)))) m)
            in
            close_arr name expected (Solution.value sol w))
         [ [| 1.0; 1.0 |]; [| 3.0; -4.0 |]; [| 0.0; 2.0 |]; [| 1.0; 1.0 |] ])
    both
;;

(* A nonnegative parameter on a squared term lands in P. Maximizing
   mu'w - gamma |w|^2 gives w = mu / (2 gamma). *)
let test_nonneg_parameter_in_objective () =
  let open Cvx in
  let open Syntax in
  let mu = [| 1.0; -2.0; 0.5 |] in
  let w = var 3
  and gamma = Nonneg.param "gamma" in
  let problem = maximize (dot mu w - (gamma * sum_squares w)) in
  List.iter
    (fun (name, solver) ->
       let compiled = compile ~solver problem in
       List.iter
         (fun g ->
            let sol = solve ~params:[ Nonneg.bind gamma g ] compiled |> ok in
            close_arr
              name
              Stdlib.(Array.map (fun m -> m /. (2.0 *. g)) mu)
              (Solution.value sol w);
            close
              (name ^ " objective")
              Stdlib.(Array.fold_left (fun acc m -> acc +. (m *. m /. (4.0 *. g))) 0.0 mu)
              (Solution.objective sol))
         [ 0.5; 2.0; 1.0 ])
    both
;;

(* A nonnegative parameter on a curved term in a constraint. Maximizing
   sum w subject to gamma |w|_2 <= 1 gives w_i = 1 / (gamma sqrt n). *)
let test_nonneg_parameter_in_constraint () =
  let open Cvx in
  let open Syntax in
  let w = var 4
  and gamma = Nonneg.param "gamma" in
  let compiled =
    compile ~solver:scs (maximize (sum w) ~subject_to:[ gamma * norm2 w <=. 1. ])
  in
  List.iter
    (fun g ->
       let sol = solve ~params:[ Nonneg.bind gamma g ] compiled |> ok in
       close_arr "w" (Array.make 4 Stdlib.(1.0 /. (g *. 2.0))) (Solution.value sol w))
    [ 1.0; 4.0; 0.25 ]
;;

(* Cone atoms, one textbook problem each. *)

let scalar_optimum problem = Cvx.Solution.objective (solve_with scs problem)

let test_norm2 () =
  let open Cvx in
  let open Syntax in
  let x = var 2 in
  (* Distance from (3, 4) to the line x0 + x1 = 0. *)
  close
    "distance"
    (7.0 /. Float.sqrt 2.0)
    (scalar_optimum
       (minimize (norm2 (x - vec [| 3.0; 4.0 |])) ~subject_to:[ sum x ==. 0. ]))
;;

let test_exponential () =
  let open Cvx in
  let open Syntax in
  let x = var 1 in
  close "exp" (Float.exp 1.0) (scalar_optimum (minimize (exp x) ~subject_to:[ x >=. 1. ]));
  close "log" (Float.log 2.0) (scalar_optimum (maximize (log x) ~subject_to:[ x <=. 2. ]));
  let p = var 4 in
  let sol = solve_with scs (maximize (sum (entr p)) ~subject_to:[ sum p ==. 1. ]) in
  close "maximum entropy" (Float.log 4.0) (Solution.objective sol);
  close_arr "is uniform" (Array.make 4 0.25) (Solution.value sol p)
;;

let test_power () =
  let open Cvx in
  let open Syntax in
  let x = var 1 in
  close
    "x^3 on x >= 2"
    8.0
    (scalar_optimum (minimize (power x 3.0) ~subject_to:[ x >=. 2. ]));
  (* x^2.5 - 5x is least where 2.5 x^1.5 = 5. *)
  let sol = solve_with scs (minimize (power x 2.5 - (5.0 *. x))) in
  close "stationary point" (Float.pow 2.0 (2.0 /. 3.0)) (Solution.value sol x).(0)
;;

(* A power of a convex argument: (|x| - 1)^2 where |x| is above 1. *)
let test_power_pos_of_convex () =
  let open Cvx in
  let open Syntax in
  let x = var 1 in
  let excess = abs x - const 1. in
  close
    "on x >= 3"
    4.
    (scalar_optimum (minimize (power_pos excess 2.) ~subject_to:[ x >=. 3. ]));
  close
    "on x <= -4"
    27.
    (scalar_optimum (minimize (power_pos excess 3.) ~subject_to:[ x <=. -4. ]));
  close
    "zero inside"
    0.
    (scalar_optimum (minimize (power_pos excess 2.) ~subject_to:[ x >=. 0.5 ]))
;;

let test_inv_power () =
  let open Cvx in
  let open Syntax in
  let x = var 1 in
  (* x + x^-2 is least where 2 x^-3 = 1. *)
  let sol = solve_with scs (minimize (x + inv_power x 2.)) in
  close "stationary point" (Float.pow 2.0 (1.0 /. 3.0)) (Solution.value sol x).(0);
  close
    "1 / x on x <= 4"
    0.25
    (scalar_optimum (minimize (inv_power x 1.) ~subject_to:[ x <=. 4. ]));
  (* Of a concave argument: 1 / sqrt x. *)
  close
    "of a concave argument"
    0.5
    (scalar_optimum (minimize (inv_power (sqrt x) 1.) ~subject_to:[ x <=. 4. ]))
;;

let test_sqrt_and_geo_mean () =
  let open Cvx in
  let open Syntax in
  let x = var 1 in
  let sol = solve_with scs (maximize (sqrt x - x)) in
  close "sqrt x - x at x = 1/4" 0.25 (Solution.objective sol);
  List.iter
    (fun n ->
       let y = var n in
       let sol =
         solve_with scs (maximize (geo_mean y) ~subject_to:[ sum y ==. float_of_int n ])
       in
       close (Printf.sprintf "geo_mean of %d" n) 1.0 (Solution.objective sol);
       close_arr "all ones" (Array.make n 1.0) (Solution.value sol y))
    [ 1; 2; 3; 4; 5 ]
;;

let test_quad_over_lin () =
  let open Cvx in
  let open Syntax in
  let x = var 1
  and y = var 1 in
  (* 4 / y + y is least at y = 2. *)
  let sol = solve_with scs (minimize (quad_over_lin x y + y) ~subject_to:[ x ==. 2. ]) in
  close "objective" 4.0 (Solution.objective sol);
  close "y" 2.0 (Solution.value sol y).(0)
;;

(* The concave maximization of the spec. *)
let test_utility () =
  let open Cvx in
  let open Syntax in
  let mu = [| 0.1; 0.2; 0.15 |] in
  let sigma = [| [| 0.1; 0.02; 0.0 |]; [| 0.02; 0.2; 0.01 |]; [| 0.0; 0.01; 0.15 |] |] in
  let w = var 3 in
  let sol =
    solve_with
      scs
      (maximize
         (dot mu w - (nonneg 2. * quad_form w (psd sigma)) + log (sum w))
         ~subject_to:[ sum w ==. 1. ])
  in
  close "budget" 1.0 (Array.fold_left ( +. ) 0.0 (Solution.value sol w))
;;

(* A squared term outside the objective goes through a second-order cone. *)
let test_quadratic_constraint () =
  let open Cvx in
  let open Syntax in
  let x = var 2 in
  let sol = solve_with scs (maximize (sum x) ~subject_to:[ sum_squares x <=. 2. ]) in
  close_arr "on the circle" [| 1.0; 1.0 |] (Solution.value sol x)
;;

(* Squared positive parts in the objective stay a quadratic program. Per
   coordinate: max(x, 0)^2 + (x - 1)^2 is least at 1/2, and
   max(x, 0)^2 + (x + 1)^2 at -1. *)
let test_sum_squares_pos () =
  let open Cvx in
  let open Syntax in
  let x = var 2 in
  let problem = minimize (sum_squares_pos x + sum_squares (x - vec [| 1.0; -1.0 |])) in
  List.iter
    (fun (name, solver) ->
       let compiled = compile ~solver problem in
       Alcotest.(check bool) "a QP" true (Cone_program.is_qp (Compiled.program compiled));
       let sol = solve compiled |> ok in
       close_arr (name ^ " x") [| 0.5; -1.0 |] (Solution.value sol x);
       close (name ^ " objective") 0.5 (Solution.objective sol))
    both
;;

(* The mean of the worst two of five outcomes, minimized over a mix of two
   assets: an expected-shortfall problem written with sum_largest. *)
let test_sum_largest () =
  let open Cvx in
  let open Syntax in
  let w = var 2 in
  let losses =
    mat
      [| [| 1.0; -1.0 |]
       ; [| -1.0; 1.0 |]
       ; [| 2.0; 0.0 |]
       ; [| 0.0; 2.0 |]
       ; [| 0.0; 0.0 |]
      |]
  in
  let sol =
    solve_with
      osqp
      (minimize (sum_largest (losses *@ w) 2) ~subject_to:[ sum w ==. 1.; w >=. 0. ])
  in
  (* By symmetry w = (1/2, 1/2); the losses are (0, 0, 1, 1, 0). *)
  close_arr "w" [| 0.5; 0.5 |] (Solution.value sol w);
  close "objective" 2.0 (Solution.objective sol)
;;

let test_duals () =
  let open Cvx in
  let open Syntax in
  let x = var 1 in
  List.iter
    (fun (name, solver) ->
       (* minimize x^2 subject to x >= 1 + d has value (1 + d)^2: rate 2. *)
       let bound = x >=. 1. in
       let sol = solve_with solver (minimize (sum_squares x) ~subject_to:[ bound ]) in
       close (name ^ " inequality") 2.0 (Solution.dual sol bound).(0);
       (* x == 1 + d read as x <= 1 + d: the value changes at rate 2 = -dual. *)
       let fixed = x ==. 1. in
       let sol = solve_with solver (minimize (sum_squares x) ~subject_to:[ fixed ]) in
       close (name ^ " equality") (-2.0) (Solution.dual sol fixed).(0))
    both
;;

let test_infeasible_and_unbounded () =
  let open Cvx in
  let open Syntax in
  let x = var 1 in
  List.iter
    (fun (name, solver) ->
       (match
          compile ~solver (minimize x ~subject_to:[ x >=. 1.; x <=. 0. ]) |> solve
        with
        | Error (Infeasible _) -> ()
        | _ -> Alcotest.failf "%s: expected Infeasible" name);
       match compile ~solver (minimize x ~subject_to:[ x <=. 0. ]) |> solve with
       | Error Unbounded -> ()
       | _ -> Alcotest.failf "%s: expected Unbounded" name)
    both
;;

(* An infeasible problem names the constraints that contradict each other,
   and leaves out the ones that play no part. *)
let test_infeasibility_names_constraints () =
  let open Cvx in
  let open Syntax in
  let conflict name solver constraints expected =
    let x = var ~name:"x" 2
    and y = var ~name:"y" 1 in
    match
      compile
        ~solver
        (minimize (sum_squares x + sum_squares y) ~subject_to:(constraints x y))
      |> solve
    with
    | Error (Infeasible names) ->
      Alcotest.(check (list string)) name expected (List.sort compare names)
    | _ -> Alcotest.failf "%s: expected Infeasible" name
  in
  List.iter
    (fun (name, solver) ->
       conflict
         name
         solver
         (fun x y ->
            [ Constraint.named "floor" (index x 0 >=. 1.)
            ; Constraint.named "unrelated" (y <=. 5.)
            ; Constraint.named "cap" (sum x <=. 0.)
            ; Constraint.named "second floor" (index x 1 >=. 0.5)
            ; Constraint.named "also unrelated" (index x 1 <=. 7.)
            ])
         [ "cap"; "floor"; "second floor" ];
       conflict
         (name ^ ", unnamed")
         solver
         (fun x _ -> [ index x 0 >=. 1.; index x 0 ==. 0. ])
         [ "1 <= x[0]"; "x[0] == 0" ])
    both;
  (* The rows an atom adds belong to the constraint the atom is in. The
     certificate SCS returns for a cone problem also puts a little weight on
     constraints that play no part, so only the two that matter are checked. *)
  let x = var 2 in
  (match
     compile
       ~solver:scs
       (minimize
          (sum_squares x)
          ~subject_to:
            [ Constraint.named "ball" (norm2 x <=. 1.)
            ; Constraint.named "far" (index x 0 >=. 2.)
            ])
     |> solve
   with
   | Error (Infeasible names) ->
     Alcotest.(check (list string)) "atom" [ "ball"; "far" ] (List.sort compare names)
   | _ -> Alcotest.fail "atom: expected Infeasible");
  (* Here the contradiction is with the domain of sqrt, which only the rows
     of its cone express: the bound on its value plays no part. *)
  let z = var 1 in
  match
    compile
      ~solver:scs
      (minimize
         (sum_squares z)
         ~subject_to:
           [ Constraint.named "root" (sqrt z >=. -5.)
           ; Constraint.named "negative" (z <=. -1.)
           ])
    |> solve
  with
  | Error (Infeasible names) ->
    Alcotest.(check (list string))
      "domain"
      [ "negative"; "root" ]
      (List.sort compare names)
  | _ -> Alcotest.fail "domain: expected Infeasible"
;;

let infeasible_names name = function
  | Error (Cvx.Infeasible names) -> names
  | _ -> Alcotest.failf "%s: expected Infeasible" name
;;

(* With coefficients this far apart a solver stops with a multiplier of
   zero on the second constraint, although the first is feasible alone. Both
   names are then given.

   SCS is only kept from a solution. Its iterates on this problem are wild
   for thousands of steps, and its verdict depends on the rounding of the
   machine. On one CI runner it was unbounded: the direction of falling x
   breaks the first constraint by 1e-7, which is the tolerance of SCS for
   such a direction. *)
let test_infeasibility_with_uneven_scales () =
  let open Cvx in
  let open Syntax in
  let x = var 1 in
  let result solver =
    compile
      ~solver
      (minimize
         x
         ~subject_to:
           [ Constraint.named "big" (1e-7 *. x >=. 1.)
           ; Constraint.named "nonpos" (x <=. 0.)
           ])
    |> solve
  in
  Alcotest.(check (list string))
    "OSQP"
    [ "big"; "nonpos" ]
    (infeasible_names "OSQP" (result osqp));
  match result scs with
  | Error (Infeasible names) ->
    Alcotest.(check (list string)) "SCS" [ "big"; "nonpos" ] names
  | Error (Unbounded | Iteration_limit _) -> ()
  | Error (Solver_failed msg) -> Alcotest.failf "SCS: %s" msg
  | Ok _ -> Alcotest.fail "SCS: a solution of an infeasible problem"
;;

(* The objective's own domain can be one half of the contradiction. *)
let test_infeasible_objective_domain () =
  let open Cvx in
  let open Syntax in
  let x = var 1 in
  let names =
    compile
      ~solver:scs
      (maximize (log x) ~subject_to:[ Constraint.named "negative" (x <=. -1.) ])
    |> solve
    |> infeasible_names "log"
  in
  Alcotest.(check (list string)) "log" [ "the domain of the objective"; "negative" ] names;
  let names =
    compile
      ~solver:scs
      (minimize (inv_power x 2.) ~subject_to:[ Constraint.named "negative" (x <=. -1.) ])
    |> solve
    |> infeasible_names "inv_power"
  in
  Alcotest.(check (list string))
    "inv_power"
    [ "the domain of the objective"; "negative" ]
    names
;;

(* Every atom with a domain keeps its argument inside it: forcing the
   argument out makes the problem infeasible, and the atom's constraint is
   part of the reason although the bound on its value is never active. *)
let test_atoms_enforce_their_domains () =
  let open Cvx in
  let open Syntax in
  let one = const 1. in
  let check name atom =
    let x = var 1 in
    let names =
      compile
        ~solver:scs
        (minimize
           (sum_squares x)
           ~subject_to:
             [ Constraint.named "atom" (atom x); Constraint.named "negative" (x <=. -1.) ])
      |> solve
      |> infeasible_names name
    in
    List.iter
      (fun n -> Alcotest.(check bool) (name ^ ": " ^ n) true (List.mem n names))
      [ "atom"; "negative" ]
  in
  check "power" (fun x -> power x 2. <=. 100.);
  check "inv_power" (fun x -> inv_power x 2. <=. 100.);
  check "quad_over_lin" (fun x -> quad_over_lin one x <=. 100.);
  check "rel_entr, first" (fun x -> rel_entr x one <=. 100.);
  check "rel_entr, second" (fun x -> rel_entr one x <=. 100.);
  check "sqrt" (fun x -> sqrt x >=. -100.);
  check "geo_mean" (fun x -> geo_mean (concat [ x; one ]) >=. -100.);
  check "log" (fun x -> log x >=. -100.);
  check "entr" (fun x -> entr x >=. -100.)
;;

(* SCS reports its best guess when it runs out of iterations; that is not a
   solution. The guess is in the error. *)
let test_scs_iteration_limit () =
  let open Cvx in
  let open Syntax in
  let x = var 3 in
  let solver =
    Cvx_scs.solver ~settings:{ Cvx_scs.default_settings with max_iters = 5 } ()
  in
  match
    compile ~solver (minimize (norm2 (x - vec [| 1.; 2.; 3. |]) + exp (index x 0)))
    |> solve
  with
  | Error (Iteration_limit (Some close)) ->
    Alcotest.(check int) "the guess" 3 (Array.length (Solution.value close x))
  | Error (Iteration_limit None) -> Alcotest.fail "expected the guess of SCS"
  | Ok _ -> Alcotest.fail "expected Iteration_limit, got a solution"
  | Error e -> Alcotest.failf "expected Iteration_limit, got %s" (error_to_string e)
;;

(* OSQP has a status for stopping at its iteration limit close to a
   solution. That is not a solution either: whatever the limit, the answer
   is one that met the tolerances or it is Iteration_limit. *)
let test_osqp_iteration_limit () =
  let open Cvx in
  let open Syntax in
  let w = var 3 in
  let sigma =
    Psd.of_matrix [| [| 0.04; 0.01; 0. |]; [| 0.01; 0.09; 0.02 |]; [| 0.; 0.02; 0.16 |] |]
  in
  let problem =
    maximize
      (dot [| 0.05; 0.08; 0.12 |] w - (nonneg 2. * quad_form w sigma))
      ~subject_to:[ sum w ==. 1.; w >=. 0. ]
  in
  let osqp max_iter =
    Cvx_osqp.solver
      ~settings:
        { Cvx_osqp.default_settings with eps_abs = 1e-7; eps_rel = 1e-7; max_iter }
      ()
  in
  let stopped = ref 0
  and close = ref 0
  and solved = ref 0 in
  for max_iter = 1 to 300 do
    match solve (compile ~solver:(osqp max_iter) problem) with
    | Error (Iteration_limit None) -> incr stopped
    | Error (Iteration_limit (Some near)) ->
      incr stopped;
      incr close;
      (* What OSQP calls inaccurate is still near the budget. *)
      Alcotest.(check (float 1e-3))
        (Printf.sprintf "the weights nearly sum to one after %d iterations" max_iter)
        1.
        (Array.fold_left ( +. ) 0. (Solution.value near w))
    | Ok sol ->
      incr solved;
      (* The tolerance asked for on the budget row is 1e-7 of each side. *)
      Alcotest.(check (float 2.5e-7))
        (Printf.sprintf "the weights sum to one after %d iterations" max_iter)
        1.
        (Array.fold_left ( +. ) 0. (Solution.value sol w))
    | Error e -> Alcotest.failf "after %d iterations: %s" max_iter (error_to_string e)
  done;
  Alcotest.(check bool) "some limits are too low" true (!stopped > 0);
  Alcotest.(check bool) "some of those stop close" true (!close > 0);
  Alcotest.(check bool) "and some do not" true (!close < !stopped);
  Alcotest.(check bool) "some are enough" true (!solved > 0)
;;

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run
    "Problems"
    [ ( "quadratic programs"
      , [ case "constrained least squares" test_least_squares
        ; case "box-constrained QP" test_box_qp
        ; case "linear program, maximize" test_lp_maximize
        ; case "lasso" test_lasso
        ] )
    ; ( "parameters"
      , [ case "MPC loop on OSQP" test_mpc_loop
        ; case "MPC with a second-order cone" test_mpc_soc
        ; case "missing and invalid values" test_missing_parameter
        ; case "in the objective" test_parameter_in_objective
        ; case "times a variable in a constraint" test_parameter_in_constraint_matrix
        ; case
            "nonnegative, on a squared objective term"
            test_nonneg_parameter_in_objective
        ; case "nonnegative, on a curved constraint" test_nonneg_parameter_in_constraint
        ] )
    ; ( "cone atoms"
      , [ case "norm2" test_norm2
        ; case "exp, log, entr" test_exponential
        ; case "power" test_power
        ; case "inverse power" test_inv_power
        ; case "power of a convex argument" test_power_pos_of_convex
        ; case "sqrt, geo_mean" test_sqrt_and_geo_mean
        ; case "quad_over_lin" test_quad_over_lin
        ; case "utility maximization" test_utility
        ; case "quadratic constraint" test_quadratic_constraint
        ; case "sum_squares_pos" test_sum_squares_pos
        ; case "sum_largest" test_sum_largest
        ] )
    ; ( "solutions"
      , [ case "duals" test_duals
        ; case "infeasible and unbounded" test_infeasible_and_unbounded
        ; case "infeasibility names the constraints" test_infeasibility_names_constraints
        ; case "infeasibility with uneven scales" test_infeasibility_with_uneven_scales
        ; case "infeasible objective domain" test_infeasible_objective_domain
        ; case "atoms enforce their domains" test_atoms_enforce_their_domains
        ; case "SCS iteration limit" test_scs_iteration_limit
        ; case "OSQP iteration limit" test_osqp_iteration_limit
        ] )
    ]
;;
