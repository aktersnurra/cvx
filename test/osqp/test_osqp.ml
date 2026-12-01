open Cvx.Sparse

let settings = Osqp.default_settings
let upper m = Csc.upper_triangle (Csc.of_dense m)

let test_problem () =
  let p = upper [| [| 4.0; 1.0 |]; [| 1.0; 2.0 |] |] in
  let q = [| 1.0; 1.0 |] in
  let a = Csc.of_dense [| [| 1.0; 1.0 |]; [| 1.0; 0.0 |]; [| 0.0; 1.0 |] |] in
  let l = [| 1.0; 0.0; 0.0 |] in
  let u = [| 1.0; 0.7; 0.7 |] in
  (p, q, a, l, u)

let unwrap = function Ok x -> x | Error _ -> Alcotest.fail "unexpected error"

let test_solve () =
  let p, q, a, l, u = test_problem () in
  let t = Osqp.setup ~settings ~p ~q ~a ~l ~u () |> unwrap in
  let sol = Osqp.solve t |> unwrap in
  Alcotest.(check (float 1e-2)) "x[0]" 0.3 sol.x.(0);
  Alcotest.(check (float 1e-2)) "x[1]" 0.7 sol.x.(1)

(* With too few iterations OSQP fails, with enough it meets its tolerances,
   and at some count in between it stops having met only the relaxed ones. *)
let test_accuracy () =
  let p, q, a, l, u = test_problem () in
  let solve max_iter =
    let settings =
      {
        settings with
        max_iter;
        eps_abs = 1e-9;
        eps_rel = 1e-9;
        polishing = false;
        adaptive_rho = 0;
        check_termination = 1;
      }
    in
    Osqp.solve (Osqp.setup ~settings ~p ~q ~a ~l ~u () |> unwrap)
  in
  let outcomes = List.init 400 (fun i -> solve (i + 1)) in
  let count f = List.length (List.filter f outcomes) in
  let inaccurate =
    count (function Ok (s : Osqp.solution) -> not s.accurate | _ -> false)
  in
  let accurate =
    count (function Ok (s : Osqp.solution) -> s.accurate | _ -> false)
  in
  let failed =
    count (function
      | Error (Osqp.Solve_failed Max_iter_reached) -> true
      | _ -> false)
  in
  Alcotest.(check bool) "some fail" true (failed > 0);
  Alcotest.(check bool) "some are inaccurate" true (inaccurate > 0);
  Alcotest.(check bool) "some are accurate" true (accurate > 0);
  Alcotest.(check int) "nothing else" 400 (failed + inaccurate + accurate)

let test_warm_start () =
  let p, q, a, l, u = test_problem () in
  let t = Osqp.setup ~settings ~p ~q ~a ~l ~u () |> unwrap in
  let sol = Osqp.solve t |> unwrap in
  Osqp.warm_start t ~x:sol.x ~y:sol.y () |> unwrap;
  let sol2 = Osqp.solve t |> unwrap in
  Alcotest.(check (float 1e-2)) "x[0]" sol.x.(0) sol2.x.(0);
  Alcotest.(check (float 1e-2)) "x[1]" sol.x.(1) sol2.x.(1)

let test_update_vectors () =
  let p, q, a, l, u = test_problem () in
  let t = Osqp.setup ~settings ~p ~q ~a ~l ~u () |> unwrap in
  let _ = Osqp.solve t |> unwrap in
  Osqp.update_vectors t ~q:[| 2.0; 1.0 |] () |> unwrap;
  let sol = Osqp.solve t |> unwrap in
  Alcotest.(check (float 1e-2)) "x[0]" 0.3 sol.x.(0);
  Alcotest.(check (float 1e-2)) "x[1]" 0.7 sol.x.(1)

let test_update_matrices () =
  let p, q, a, l, u = test_problem () in
  let t = Osqp.setup ~settings ~p ~q ~a ~l ~u () |> unwrap in
  let _ = Osqp.solve t |> unwrap in
  (* With P = I the optimum of the same constraints moves to (0.5, 0.5). *)
  let p' =
    Csc.of_triplets ~nrows:2 ~ncols:2 [ (0, 0, 1.0); (0, 1, 0.0); (1, 1, 1.0) ]
  in
  Osqp.update_matrices t ~p:p' () |> unwrap;
  let sol = Osqp.solve t |> unwrap in
  Alcotest.(check (float 1e-2)) "x[0]" 0.5 sol.x.(0);
  Alcotest.(check (float 1e-2)) "x[1]" 0.5 sol.x.(1)

let is_invalid_data = function
  | Error (Osqp.Invalid_data _) -> true
  | _ -> false

let rejected name r = Alcotest.(check bool) name true (is_invalid_data r)

(* The solver fixes the sparsity pattern at setup. New values on a different
   pattern would be written into the wrong slots. *)
let test_update_rejects_new_pattern () =
  let p, q, a, l, u = test_problem () in
  let t = Osqp.setup ~settings ~p ~q ~a ~l ~u () |> unwrap in
  rejected "p without its off-diagonal entry"
    (Osqp.update_matrices t ~p:(upper [| [| 4.0; 0.0 |]; [| 0.0; 2.0 |] |]) ());
  rejected "a with a moved entry"
    (Osqp.update_matrices t
       ~a:(Csc.of_dense [| [| 1.0; 1.0 |]; [| 0.0; 1.0 |]; [| 1.0; 0.0 |] |])
       ());
  let sol = Osqp.solve t |> unwrap in
  Alcotest.(check (float 1e-2)) "x[0] unchanged" 0.3 sol.x.(0)

let test_setup_rejects_bad_data () =
  let p, q, a, l, u = test_problem () in
  let setup ?(p = p) ?(q = q) ?(a = a) ?(l = l) ?(u = u) () =
    Osqp.setup ~settings ~p ~q ~a ~l ~u () |> Result.map ignore
  in
  rejected "p with an entry below the diagonal"
    (setup ~p:(Csc.of_dense [| [| 4.0; 1.0 |]; [| 1.0; 2.0 |] |]) ());
  rejected "p of the wrong size" (setup ~p:(upper [| [| 1.0 |] |]) ());
  rejected "q too short" (setup ~q:[| 1.0 |] ());
  rejected "a with the wrong number of columns"
    (setup ~a:(Csc.of_dense [| [| 1.0 |]; [| 1.0 |]; [| 1.0 |] |]) ());
  rejected "l too short" (setup ~l:[| 1.0 |] ());
  rejected "u too long" (setup ~u:[| 1.0; 1.0; 1.0; 1.0 |] ())

(* OSQP refuses a P that is not positive semidefinite. Run under the heap
   checker, so freeing the wrong thing on this path aborts the test. *)
let test_setup_failure () =
  let _, q, a, l, u = test_problem () in
  let p = upper [| [| -4.0; 1.0 |]; [| 1.0; -2.0 |] |] in
  for _ = 1 to 20 do
    (match Osqp.setup ~settings ~p ~q ~a ~l ~u () with
    | Error (Osqp.Setup_failed _) -> ()
    | _ -> Alcotest.fail "expected Setup_failed");
    Gc.full_major ()
  done

let test_rejects_wrong_lengths () =
  let p, q, a, l, u = test_problem () in
  let t = Osqp.setup ~settings ~p ~q ~a ~l ~u () |> unwrap in
  rejected "warm start x" (Osqp.warm_start t ~x:[| 1.0 |] ());
  rejected "warm start y" (Osqp.warm_start t ~y:[| 1.0 |] ());
  rejected "update q" (Osqp.update_vectors t ~q:[| 1.0 |] ());
  rejected "update l" (Osqp.update_vectors t ~l:[| 1.0 |] ());
  rejected "update u" (Osqp.update_vectors t ~u:[| 1.0 |] ())

(* Many more constraints than variables. The solution buffers have different
   lengths (n for x, m for y), so a buffer sized with the wrong one overflows
   here. Minimize x^2 subject to x >= k/20 for k = 1..20: optimum x = 1. *)
let test_more_constraints_than_variables () =
  let m = 20 in
  let p = Csc.of_triplets ~nrows:1 ~ncols:1 [ (0, 0, 2.0) ] in
  let a =
    Csc.of_triplets ~nrows:m ~ncols:1 (List.init m (fun i -> (i, 0, 1.0)))
  in
  let l = Array.init m (fun i -> float_of_int (i + 1) /. float_of_int m) in
  let u = Array.make m 1e30 in
  for _ = 1 to 20 do
    let t = Osqp.setup ~settings ~p ~q:[| 0.0 |] ~a ~l ~u () |> unwrap in
    let sol = Osqp.solve t |> unwrap in
    Alcotest.(check (float 1e-2)) "x" 1.0 sol.x.(0);
    Alcotest.(check int) "one multiplier per constraint" m (Array.length sol.y);
    (* Frees the buffers, which is when the heap checker sees an overflow. *)
    Gc.full_major ()
  done

(* Setup, solve, warm start and data updates with a collection forced at every
   allocation. *)
let test_lifetimes () =
  let p, q, a, l, u = test_problem () in
  for _ = 1 to 5 do
    Gc_stress.with_gc_at_every_allocation (fun () ->
        let t = Osqp.setup ~settings ~p ~q ~a ~l ~u () |> unwrap in
        let sol = Osqp.solve t |> unwrap in
        Osqp.warm_start t ~x:sol.x ~y:sol.y () |> unwrap;
        Osqp.update_vectors t ~q () |> unwrap;
        Osqp.update_matrices t ~p ~a () |> unwrap;
        let again = Osqp.solve t |> unwrap in
        Alcotest.(check (float 1e-2)) "x[0]" 0.3 sol.x.(0);
        Alcotest.(check (float 1e-2)) "x[1]" 0.7 sol.x.(1);
        Alcotest.(check (float 1e-2)) "again x[0]" 0.3 again.x.(0);
        Alcotest.(check (float 1e-2)) "again x[1]" 0.7 again.x.(1))
  done

let () =
  Alcotest.run "OSQP"
    [
      ( "solve",
        [
          Alcotest.test_case "basic" `Quick test_solve;
          Alcotest.test_case "accuracy" `Quick test_accuracy;
          Alcotest.test_case "more constraints than variables" `Quick
            test_more_constraints_than_variables;
        ] );
      ( "warm_start",
        [ Alcotest.test_case "matches initial solve" `Quick test_warm_start ] );
      ( "update_vectors",
        [ Alcotest.test_case "change q" `Quick test_update_vectors ] );
      ( "update_matrices",
        [
          Alcotest.test_case "change p" `Quick test_update_matrices;
          Alcotest.test_case "rejects a new pattern" `Quick
            test_update_rejects_new_pattern;
        ] );
      ( "validation",
        [
          Alcotest.test_case "setup rejects bad data" `Quick
            test_setup_rejects_bad_data;
          Alcotest.test_case "wrong vector lengths" `Quick
            test_rejects_wrong_lengths;
          Alcotest.test_case "setup failure" `Quick test_setup_failure;
        ] );
      ("lifetimes", [ Alcotest.test_case "under GC" `Quick test_lifetimes ]);
    ]
