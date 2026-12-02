(* Problems with known answers, one for each cone, solved by Clarabel. *)

let clarabel = Cvx_clarabel.solver ()

let ok = function
  | Ok x -> x
  | Error e -> Alcotest.failf "unexpected error: %s" (Cvx.error_to_string e)
;;

let solved problem = Cvx.compile ~solver:clarabel problem |> Cvx.solve |> ok
let close = Alcotest.(check (float 1e-6))
let close_arr = Alcotest.(check (array (float 1e-6)))

(* Where the objective is flat about its optimum, a value right to eight
   digits leaves the point right to about four. *)
let near = Alcotest.(check (float 1e-4))
let near_arr = Alcotest.(check (array (float 1e-4)))

(* Projection of (0.5, 0.2, -0.3) onto the simplex is (0.65, 0.35, 0). *)
let test_quadratic () =
  let open Cvx in
  let open Syntax in
  let x = var 3 in
  let sol =
    solved
      (minimize
         (sum_squares (x - vec [| 0.5; 0.2; -0.3 |]))
         ~subject_to:[ sum x ==. 1.; x >=. 0. ])
  in
  close_arr "x" [| 0.65; 0.35; 0.0 |] (Solution.value sol x)
;;

let test_second_order () =
  let open Cvx in
  let open Syntax in
  let w = var 4 in
  let sol = solved (maximize (sum w) ~subject_to:[ norm2 w <=. 1. ]) in
  close "sum on the unit ball" 2.0 (Solution.objective sol)
;;

let test_exponential () =
  let open Cvx in
  let open Syntax in
  let p = var 4 in
  let sol = solved (maximize (sum (entr p)) ~subject_to:[ sum p ==. 1. ]) in
  close "maximum entropy" (Float.log 4.0) (Solution.objective sol);
  near_arr "is uniform" (Array.make 4 0.25) (Solution.value sol p)
;;

(* x^2.5 - 5x is least where 2.5 x^1.5 = 5. *)
let test_power () =
  let open Cvx in
  let open Syntax in
  let x = var 1 in
  let sol = solved (minimize (power x 2.5 - (5.0 *. x))) in
  let at = Float.pow 2.0 (2.0 /. 3.0) in
  close "least value" Stdlib.(Float.pow at 2.5 -. (5.0 *. at)) (Solution.objective sol);
  near "stationary point" at (Solution.value sol x).(0)
;;

(* [[1, 0, a], [0, 1, b], [a, b, t]] is positive semidefinite exactly when
   t >= a^2 + b^2. The three entries off the diagonal differ, so a triangle
   handed over in the wrong order gives another answer. *)
let test_semidefinite () =
  let open Cvx in
  let open Syntax in
  let x = Sym.var 3 in
  let sol =
    solved
      (minimize
         (Sym.get x 2 2)
         ~subject_to:
           [ Sym.psd x
           ; Sym.get x 0 0 ==. 1.
           ; Sym.get x 1 1 ==. 1.
           ; Sym.get x 0 1 ==. 0.
           ; Sym.get x 0 2 ==. 0.6
           ; Sym.get x 1 2 ==. 0.3
           ])
  in
  close "least corner" 0.45 (Solution.objective sol);
  close_arr "last row" [| 0.6; 0.3; 0.45 |] (Solution.sym sol x).(2)
;;

(* The same matrix as a cone program, for the multipliers: they come back in
   the program's order of rows, a lower triangle column by column with the
   entries off the diagonal times root 2. The multiplier is v v' with
   v = (-a, -b, 1). *)
let test_semidefinite_multipliers () =
  let open Cvx in
  let r = Float.sqrt 2.0 in
  let program =
    Cone_program.create
      ~p:(Sparse.Csc.of_triplets ~nrows:1 ~ncols:1 [])
      ~q:[| 1.0 |]
      ~a:(Sparse.Csc.of_triplets ~nrows:6 ~ncols:1 [ 5, 0, -1.0 ])
      ~b:[| 1.0; 0.0; 0.6 *. r; 1.0; 0.3 *. r; 0.0 |]
      ~cones:{ Cone_program.no_cones with psd = [ 3 ] }
  in
  let (module S) = clarabel in
  match Result.map S.solve (S.setup program) with
  | Ok (Ok raw) ->
    close_arr "t" [| 0.45 |] raw.x;
    near_arr "multipliers" [| 0.36; 0.18 *. r; -0.6 *. r; 0.09; -0.3 *. r; 1.0 |] raw.y
  | _ -> Alcotest.fail "expected a solution"
;;

(* Two semidefinite cones after a second-order cone: the second matrix's rows
   start where the first's end. *)
let test_two_matrices () =
  let open Cvx in
  let open Syntax in
  let a = Sym.const [| [| 2.0; 1.0; 0.0 |]; [| 1.0; 2.0; 0.0 |]; [| 0.0; 0.0; -5.0 |] |]
  and b = Sym.const [| [| 0.0; 0.0; 2.0 |]; [| 0.0; 1.0; 0.0 |]; [| 2.0; 0.0; 0.0 |] |] in
  let s = var 2 in
  let sol =
    solved
      (minimize
         (sum s + norm2 s)
         ~subject_to:
           [ lambda_max a <= dot [| 1.; 0. |] s; lambda_max b <= dot [| 0.; 1. |] s ])
  in
  close_arr "largest eigenvalues" [| 3.0; 2.0 |] (Solution.value sol s)
;;

let test_duals () =
  let open Cvx in
  let open Syntax in
  let x = var 1 in
  (* minimize x^2 subject to x >= 1 + d has value (1 + d)^2: rate 2. *)
  let bound = x >=. 1. in
  let sol = solved (minimize (sum_squares x) ~subject_to:[ bound ]) in
  close "inequality" 2.0 (Solution.dual sol bound).(0);
  let fixed = x ==. 1. in
  let sol = solved (minimize (sum_squares x) ~subject_to:[ fixed ]) in
  close "equality" (-2.0) (Solution.dual sol fixed).(0)
;;

let test_infeasible_and_unbounded () =
  let open Cvx in
  let open Syntax in
  let x = var 1 in
  let low = x >=. 1.
  and high = x <=. 0. in
  (match compile ~solver:clarabel (minimize x ~subject_to:[ low; high ]) |> solve with
   | Error (Infeasible names) ->
     Alcotest.(check int) "both constraints named" 2 (List.length names)
   | _ -> Alcotest.fail "expected Infeasible");
  match compile ~solver:clarabel (minimize x ~subject_to:[ x <=. 0. ]) |> solve with
  | Error Unbounded -> ()
  | _ -> Alcotest.fail "expected Unbounded"
;;

let test_iteration_limit () =
  let open Cvx in
  let open Syntax in
  let solver =
    Cvx_clarabel.solver ~settings:{ Cvx_clarabel.default_settings with max_iter = 1 } ()
  in
  let p = var 4 in
  match
    compile ~solver (maximize (sum (entr p)) ~subject_to:[ sum p ==. 1. ]) |> solve
  with
  | Error (Iteration_limit None) -> ()
  | _ -> Alcotest.fail "expected Iteration_limit without a point"
;;

(* A tolerance of zero cannot be met. Clarabel then stops where it can go no
   further and calls the point almost solved: it is in the error, and it is
   the solution to the accuracy of the arithmetic. The nearest point to
   (0.3, 0.9, -0.2) with a sum of one and no negative entry is
   (0.2, 0.8, 0). *)
let test_almost_solved () =
  let open Cvx in
  let open Syntax in
  let solver =
    Cvx_clarabel.solver
      ~settings:
        { Cvx_clarabel.default_settings with
          tol_feas = 0.
        ; tol_gap_abs = 0.
        ; tol_gap_rel = 0.
        }
      ()
  in
  let w = var 3 in
  match
    compile
      ~solver
      (minimize
         (sum_squares (w - vec [| 0.3; 0.9; -0.2 |]))
         ~subject_to:[ sum w ==. 1.; w >=. 0. ])
    |> solve
  with
  | Error (Iteration_limit (Some close)) ->
    Alcotest.(check (array (float 1e-6)))
      "the point"
      [| 0.2; 0.8; 0. |]
      (Solution.value close w)
  | Ok _ -> Alcotest.fail "a tolerance of zero was met"
  | Error e -> Alcotest.failf "expected a point: %s" (error_to_string e)
;;

(* New values for a parameter in q, in A and in P, on one compiled problem. *)
let test_parameters () =
  let open Cvx in
  let open Syntax in
  let w = var 2 in
  let mu = param "mu" 2
  and gamma = Nonneg.param "gamma" in
  let compiled =
    compile
      ~solver:clarabel
      (maximize
         (dot_param mu w - (gamma * sum_squares w))
         ~subject_to:[ dot_param mu w <=. 10. ])
  in
  (* mu'w - g |w|^2 is greatest at w = mu / 2g. *)
  List.iter
    (fun (m, g) ->
       let sol = solve ~params:[ bind mu m; Nonneg.bind gamma g ] compiled |> ok in
       close_arr
         "w"
         (Array.map (fun v -> Stdlib.(v /. (2.0 *. g))) m)
         (Solution.value sol w))
    [ [| 1.0; 2.0 |], 1.0; [| -1.0; 0.5 |], 1.0; [| -1.0; 0.5 |], 4.0 ]
;;

let test_many_solvers () =
  Gc_stress.with_gc_at_every_allocation (fun () ->
    let open Cvx in
    let open Syntax in
    let x = var 3 in
    let sol =
      solved
        (minimize
           (sum_squares (x - vec [| 0.5; 0.2; -0.3 |]))
           ~subject_to:[ sum x ==. 1.; x >=. 0. ])
    in
    close_arr "x" [| 0.65; 0.35; 0.0 |] (Solution.value sol x))
;;

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run
    "Clarabel"
    [ ( "cones"
      , [ case "quadratic program" test_quadratic
        ; case "second-order" test_second_order
        ; case "exponential" test_exponential
        ; case "power" test_power
        ; case "semidefinite" test_semidefinite
        ; case "semidefinite multipliers" test_semidefinite_multipliers
        ; case "two matrices" test_two_matrices
        ] )
    ; ( "results"
      , [ case "duals" test_duals
        ; case "infeasible and unbounded" test_infeasible_and_unbounded
        ; case "iteration limit" test_iteration_limit
        ; case "almost solved" test_almost_solved
        ; case "parameters" test_parameters
        ; case "workspaces freed" test_many_solvers
        ] )
    ]
;;
