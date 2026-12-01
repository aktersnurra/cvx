(* Symmetric matrix variables and the semidefinite cone, solved by SCS. *)

let scs =
  Cvx_scs.solver
    ~settings:{ Cvx_scs.default_settings with eps_abs = 1e-9; eps_rel = 1e-9 }
    ()

let ok = function
  | Ok x -> x
  | Error e -> Alcotest.failf "unexpected error: %s" (Cvx.error_to_string e)

let solved problem = Cvx.compile ~solver:scs problem |> Cvx.solve |> ok
let close = Alcotest.(check (float 1e-4))
let close_matrix = Alcotest.(check (array (array (float 1e-4))))

(* The eigenvalues of [[1, 2], [2, 1]] are 3 and -1, with eigenvectors
   (1, 1) and (1, -1). The nearest positive semidefinite matrix in the
   Frobenius norm drops the negative one: 3/2 [[1, 1], [1, 1]]. *)
let test_projection () =
  let open Cvx in
  let open Syntax in
  let a = [| [| 1.0; 2.0 |]; [| 2.0; 1.0 |] |] in
  let x = Sym.var ~name:"X" 2 in
  let sol =
    solved
      (minimize
         (sum_squares (Sym.entries (Sym.sub x (Sym.const a))))
         ~subject_to:[ Sym.psd x ])
  in
  close_matrix "X" [| [| 1.5; 1.5 |]; [| 1.5; 1.5 |] |] (Solution.sym sol x);
  (* Distance squared is the dropped eigenvalue squared. *)
  close "objective" 1.0 (Solution.objective sol)

(* The largest eigenvalue of [[2, 1, 0], [1, 2, 0], [0, 0, -5]] is 3. It is
   read from a separate variable so that the cone form is what is tested. *)
let test_lambda_max () =
  let open Cvx in
  let open Syntax in
  let a =
    Sym.const
      [| [| 2.0; 1.0; 0.0 |]; [| 1.0; 2.0; 0.0 |]; [| 0.0; 0.0; -5.0 |] |]
  in
  let s = var 1 in
  let sol = solved (minimize s ~subject_to:[ lambda_max a <= s ]) in
  close "lambda_max" 3.0 (Solution.value sol s).(0);
  close "evaluated" 3.0 (evaluate (lambda_max a)).(0)

(* log det of [[2, 1], [1, 2]] is log 3, read from a separate variable. *)
let test_log_det_value () =
  let open Cvx in
  let open Syntax in
  let a = Sym.const [| [| 2.0; 1.0 |]; [| 1.0; 2.0 |] |] in
  let s = var 1 in
  let sol = solved (maximize s ~subject_to:[ s <= log_det a ]) in
  close "log_det" (Float.log 3.0) (Solution.value sol s).(0);
  close "evaluated" (Float.log 3.0) (evaluate (log_det a)).(0)

(* det [[4, 1, 0], [1, 3, 1], [0, 1, 2]] = 4 (6 - 1) - 1 (2 - 0) = 18. *)
let test_log_det_three () =
  let open Cvx in
  let open Syntax in
  let a =
    Sym.const
      [| [| 4.0; 1.0; 0.0 |]; [| 1.0; 3.0; 1.0 |]; [| 0.0; 1.0; 2.0 |] |]
  in
  let s = var 1 in
  let sol = solved (maximize s ~subject_to:[ s <= log_det a ]) in
  close "log_det" (Float.log 18.0) (Solution.value sol s).(0)

(* tr(C X) counts both triangles of C, which need not be symmetric. *)
let test_dot_and_entries () =
  let open Cvx in
  let x =
    Sym.const
      [| [| 1.0; 2.0; 3.0 |]; [| 2.0; 4.0; 5.0 |]; [| 3.0; 5.0; 6.0 |] |]
  in
  let c =
    [| [| 1.0; 10.0; 0.0 |]; [| 0.0; 1.0; 100.0 |]; [| 1000.0; 0.0; 1.0 |] |]
  in
  close "dot" (11.0 +. 20.0 +. 500.0 +. 3000.0) (evaluate (Sym.dot c x)).(0);
  Alcotest.(check (array (float 0.)))
    "entries"
    [| 1.; 2.; 3.; 2.; 4.; 5.; 3.; 5.; 6. |]
    (evaluate (Sym.entries x));
  Alcotest.(check (array (float 0.)))
    "diag" [| 1.; 4.; 6. |]
    (evaluate (Sym.diag x));
  close "trace" 11.0 (evaluate (Sym.trace x)).(0);
  close "get" 5.0 (evaluate (Sym.get x 1 2)).(0);
  close "get mirrored" 5.0 (evaluate (Sym.get x 2 1)).(0);
  let raises f =
    match f () with _ -> false | exception Invalid_argument _ -> true
  in
  Alcotest.(check bool)
    "not symmetric" true
    (raises (fun () -> Sym.const [| [| 1.0; 2.0 |]; [| 3.0; 1.0 |] |]));
  Alcotest.(check bool)
    "not square" true
    (raises (fun () -> Sym.const [| [| 1.0; 2.0 |] |]));
  Alcotest.(check bool)
    "sizes differ" true
    (raises (fun () -> Sym.add (Sym.var 2) (Sym.var 3)));
  Alcotest.(check bool) "outside" true (raises (fun () -> Sym.get x 0 3));
  Alcotest.(check bool)
    "vector entry" true
    (raises (fun () -> Sym.init 2 (fun _ _ -> var 2)))

(* Maximizing log det X - tr(S X) gives X = S^-1. With S = [[2, 1], [1, 2]]
   that is [[2, -1], [-1, 2]] / 3, and the value is -log det S - 2. *)
let test_max_likelihood () =
  let open Cvx in
  let open Syntax in
  let s = [| [| 2.0; 1.0 |]; [| 1.0; 2.0 |] |] in
  let x = Sym.var 2 in
  let sol = solved (maximize (log_det x - Sym.dot s x)) in
  let third = 1.0 /. 3.0 in
  close_matrix "X"
    Stdlib.[| [| 2.0 *. third; -.third |]; [| -.third; 2.0 *. third |] |]
    (Solution.sym sol x);
  close "objective" Stdlib.(-.Float.log 3.0 -. 2.0) (Solution.objective sol)

(* Schur complement: [[1, x], [x, t]] is positive semidefinite iff t >= x^2,
   so with x fixed at 3 the least t is 9. *)
let test_schur_complement () =
  let open Cvx in
  let open Syntax in
  let x = var 1 and t = var 1 in
  let block =
    Sym.init 2 (fun i j -> if i = 0 then const 1. else if j = 0 then x else t)
  in
  let sol = solved (minimize t ~subject_to:[ Sym.psd block; x ==. 3. ]) in
  close "t" 9.0 (Solution.value sol t).(0)

(* Minimize the trace over X >= I in the semidefinite order, X_01 = 2:
   X - I = [[a, 2], [2, b]] needs a b >= 4, so a = b = 2 and tr X = 6. *)
let test_trace () =
  let open Cvx in
  let open Syntax in
  let x = Sym.var 2 in
  let identity = Sym.const [| [| 1.0; 0.0 |]; [| 0.0; 1.0 |] |] in
  let above = Constraint.named "above" (Sym.psd (Sym.sub x identity)) in
  let sol =
    solved (minimize (Sym.trace x) ~subject_to:[ above; Sym.get x 0 1 ==. 2. ])
  in
  close_matrix "X" [| [| 3.0; 2.0 |]; [| 2.0; 3.0 |] |] (Solution.sym sol x);
  close "diag" 6.0
    (Array.fold_left ( +. ) 0.0 (Solution.value sol (Sym.diag x)))

let test_osqp_refuses () =
  let open Cvx in
  let x = Sym.var 2 in
  match
    compile ~solver:(Cvx_osqp.solver ())
      (minimize (Sym.trace x) ~subject_to:[ Sym.psd x ])
  with
  | exception Invalid_argument msg ->
      Alcotest.(check string)
        "message"
        "Cvx.compile: OSQP does not support the semidefinite cone this problem \
         needs"
        msg
  | _ -> Alcotest.fail "expected the problem to be refused"

let test_infeasible () =
  let open Cvx in
  let open Syntax in
  let x = Sym.var 2 in
  match
    compile ~solver:scs
      (minimize (Sym.trace x)
         ~subject_to:
           [
             Constraint.named "psd" (Sym.psd x);
             Constraint.named "corner" (Sym.get x 0 0 <=. -1.);
           ])
    |> Cvx.solve
  with
  | Error (Infeasible names) ->
      Alcotest.(check (list string))
        "names" [ "corner"; "psd" ] (List.sort compare names)
  | _ -> Alcotest.fail "expected Infeasible"

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run "Matrices"
    [
      ( "semidefinite cone",
        [
          case "projection" test_projection;
          case "Schur complement" test_schur_complement;
          case "trace" test_trace;
          case "infeasible" test_infeasible;
          case "OSQP refuses" test_osqp_refuses;
        ] );
      ( "atoms",
        [
          case "lambda_max" test_lambda_max;
          case "log_det value" test_log_det_value;
          case "log_det, three by three" test_log_det_three;
          case "linear functions" test_dot_and_entries;
          case "maximum likelihood" test_max_likelihood;
        ] );
    ]
