open Cvx.Sparse

let settings = Scs.default_settings
let upper m = Csc.upper_triangle (Csc.of_dense m)

let empty_cone : Scs.cone =
  {
    z = 0;
    l = 0;
    bu = [||];
    bl = [||];
    q = [||];
    s = [||];
    cs = [||];
    ep = 0;
    ed = 0;
    p = [||];
  }

(* Small QP from https://www.cvxgrp.org/scs/examples/c.html
   minimize    0.5 x' P x + c' x
   subject to  Ax + s = b, s in K
   where P = [[3, -1], [-1, 2]]
         A = [[-1, 1], [1, 0], [0, 1]]
         b = [-1, 0.3, -0.5]
         c = [-1, -1]
         K = {0}^1 x R+^2 *)
let test_problem () =
  let p = upper [| [| 3.0; -1.0 |]; [| -1.0; 2.0 |] |] in
  let a = Csc.of_dense [| [| -1.0; 1.0 |]; [| 1.0; 0.0 |]; [| 0.0; 1.0 |] |] in
  let b = [| -1.0; 0.3; -0.5 |] in
  let c = [| -1.0; -1.0 |] in
  let cone = { empty_cone with z = 1; l = 2 } in
  (p, a, b, c, cone)

let unwrap = function Ok x -> x | Error _ -> Alcotest.fail "unexpected error"

let is_solved (info : Scs.info) =
  match info.status with
  | Scs.Solved | Scs.Solved_inaccurate -> true
  | _ -> false

let test_setup () =
  let p, a, b, c, cone = test_problem () in
  let _t = Scs.setup ~settings ~c ~a ~b ~p ~cone () |> unwrap in
  ()

let test_solve () =
  let p, a, b, c, cone = test_problem () in
  let t = Scs.setup ~settings ~c ~a ~b ~p ~cone () |> unwrap in
  let sol, info = Scs.solve t () |> unwrap in
  Alcotest.(check (float 1e-2)) "x[0]" 0.3 sol.x.(0);
  Alcotest.(check (float 1e-2)) "x[1]" (-0.7) sol.x.(1);
  Alcotest.(check bool) "solved" true (is_solved info)

let test_solve_lp () =
  (* minimize  -x0 - x1
     subject to x0 + x1 <= 1, x0 >= 0, x1 >= 0
     conic form: Ax + s = b, s in R+^3 *)
  let a = Csc.of_dense [| [| 1.0; 1.0 |]; [| -1.0; 0.0 |]; [| 0.0; -1.0 |] |] in
  let b = [| 1.0; 0.0; 0.0 |] in
  let c = [| -1.0; -1.0 |] in
  let cone = { empty_cone with l = 3 } in
  let t = Scs.setup ~settings ~c ~a ~b ~cone () |> unwrap in
  let sol, info = Scs.solve t () |> unwrap in
  Alcotest.(check (float 1e-2)) "x[0]" 0.5 sol.x.(0);
  Alcotest.(check (float 1e-2)) "x[1]" 0.5 sol.x.(1);
  Alcotest.(check bool) "solved" true (is_solved info)

let test_solve_dual () =
  let p, a, b, c, cone = test_problem () in
  let t = Scs.setup ~settings ~c ~a ~b ~p ~cone () |> unwrap in
  let sol, _ = Scs.solve t () |> unwrap in
  Alcotest.(check (float 1e-1)) "y[0]" 2.7 sol.y.(0);
  Alcotest.(check (float 1e-1)) "y[1]" 2.1 sol.y.(1);
  Alcotest.(check (float 1e-1)) "y[2]" 0.0 sol.y.(2)

let test_solution_dimensions () =
  let p, a, b, c, cone = test_problem () in
  let t = Scs.setup ~settings ~c ~a ~b ~p ~cone () |> unwrap in
  let sol, _ = Scs.solve t () |> unwrap in
  Alcotest.(check int) "x length = n" 2 (Array.length sol.x);
  Alcotest.(check int) "y length = m" 3 (Array.length sol.y);
  Alcotest.(check int) "s length = m" 3 (Array.length sol.s)

let test_info_fields () =
  let p, a, b, c, cone = test_problem () in
  let t = Scs.setup ~settings ~c ~a ~b ~p ~cone () |> unwrap in
  let _, info = Scs.solve t () |> unwrap in
  Alcotest.(check bool) "iter > 0" true (info.iter > 0);
  Alcotest.(check bool) "setup_time > 0" true (info.setup_time > 0.0);
  Alcotest.(check bool) "solve_time > 0" true (info.solve_time > 0.0);
  Alcotest.(check (float 1e-1)) "pobj" 1.235 info.pobj

let test_update_b () =
  let p, a, b, c, cone = test_problem () in
  let t = Scs.setup ~settings ~c ~a ~b ~p ~cone () |> unwrap in
  let _ = Scs.solve t () |> unwrap in
  let b' = [| -1.0; 0.5; -0.5 |] in
  Scs.update t ~b:b' () |> unwrap;
  let sol, info = Scs.solve t () |> unwrap in
  Alcotest.(check bool) "solved after update b" true (is_solved info);
  Alcotest.(check (float 1e-2)) "x[0]" 0.5 sol.x.(0);
  Alcotest.(check (float 1e-2)) "x[1]" (-0.5) sol.x.(1)

let test_update_c () =
  let p, a, b, c, cone = test_problem () in
  let t = Scs.setup ~settings ~c ~a ~b ~p ~cone () |> unwrap in
  let sol1, _ = Scs.solve t () |> unwrap in
  Scs.update t ~c:[| -10.0; 100.0 |] () |> unwrap;
  let sol2, info = Scs.solve ~warm_start:true ~prev_sol:sol1 t () |> unwrap in
  Printf.printf "sol1: x=[%f, %f]\n%!" sol1.x.(0) sol1.x.(1);
  Printf.printf "sol2: x=[%f, %f]\n%!" sol2.x.(0) sol2.x.(1);
  Alcotest.(check bool) "solved after update c" true (is_solved info);
  Alcotest.(check bool)
    "solution changed" true
    (Float.abs (sol1.x.(0) -. sol2.x.(0)) > 1e-4
    || Float.abs (sol1.x.(1) -. sol2.x.(1)) > 1e-4)

let test_warm_start () =
  let p, a, b, c, cone = test_problem () in
  let t = Scs.setup ~settings ~c ~a ~b ~p ~cone () |> unwrap in
  let sol1, _ = Scs.solve t () |> unwrap in
  let sol2, info2 = Scs.solve ~warm_start:true ~prev_sol:sol1 t () |> unwrap in
  Alcotest.(check bool) "solved on warm start" true (is_solved info2);
  Alcotest.(check (float 1e-2)) "x[0] matches" sol1.x.(0) sol2.x.(0);
  Alcotest.(check (float 1e-2)) "x[1] matches" sol1.x.(1) sol2.x.(1)

let is_invalid_data = function Error (Scs.Invalid_data _) -> true | _ -> false
let rejected name r = Alcotest.(check bool) name true (is_invalid_data r)

let test_setup_rejects_bad_data () =
  let p, a, b, c, cone = test_problem () in
  let setup ?(p = p) ?(b = b) ?(c = c) () =
    Scs.setup ~settings ~c ~a ~b ~p ~cone () |> Result.map ignore
  in
  rejected "p with an entry below the diagonal"
    (setup ~p:(Csc.of_dense [| [| 3.0; -1.0 |]; [| -1.0; 2.0 |] |]) ());
  rejected "p of the wrong size" (setup ~p:(upper [| [| 1.0 |] |]) ());
  rejected "b too short" (setup ~b:[| 1.0 |] ());
  rejected "c too long" (setup ~c:[| 1.0; 1.0; 1.0 |] ())

let test_update_rejects_wrong_lengths () =
  let p, a, b, c, cone = test_problem () in
  let t = Scs.setup ~settings ~c ~a ~b ~p ~cone () |> unwrap in
  rejected "b" (Scs.update t ~b:[| 1.0 |] ());
  rejected "c" (Scs.update t ~c:[| 1.0 |] ())

(* Setup, solve and warm-started solve with a collection forced at every
   allocation. Every round must still reach the known solution. *)
let test_lifetimes () =
  let p, a, b, c, cone = test_problem () in
  for _ = 1 to 5 do
    Gc_stress.with_gc_at_every_allocation (fun () ->
        let t = Scs.setup ~settings ~c ~a ~b ~p ~cone () |> unwrap in
        let sol, _ = Scs.solve t () |> unwrap in
        let warm, info =
          Scs.solve ~warm_start:true ~prev_sol:sol t () |> unwrap
        in
        Alcotest.(check (float 1e-2)) "x[0]" 0.3 sol.x.(0);
        Alcotest.(check (float 1e-2)) "x[1]" (-0.7) sol.x.(1);
        Alcotest.(check (float 1e-2)) "warm x[0]" 0.3 warm.x.(0);
        Alcotest.(check (float 1e-2)) "warm x[1]" (-0.7) warm.x.(1);
        Alcotest.(check bool) "solved" true (is_solved info))
  done

(* A second-order cone exercises the optional cone arrays. *)
let test_lifetimes_soc () =
  (* minimize t subject to ||(x0, x1)|| <= t, x0 = 3, x1 = 4. Optimum t = 5. *)
  let a =
    Csc.of_dense
      [|
        [| 1.0; 0.0; 0.0 |];
        [| 0.0; 1.0; 0.0 |];
        [| 0.0; 0.0; -1.0 |];
        [| -1.0; 0.0; 0.0 |];
        [| 0.0; -1.0; 0.0 |];
      |]
  in
  let b = [| 3.0; 4.0; 0.0; 0.0; 0.0 |] in
  let c = [| 0.0; 0.0; 1.0 |] in
  let cone = { empty_cone with z = 2; q = [| 3 |] } in
  for _ = 1 to 5 do
    Gc_stress.with_gc_at_every_allocation (fun () ->
        let t = Scs.setup ~settings ~c ~a ~b ~cone () |> unwrap in
        let sol, _ = Scs.solve t () |> unwrap in
        Alcotest.(check (float 1e-2)) "t" 5.0 sol.x.(2))
  done

let () =
  Alcotest.run "SCS"
    [
      ("setup", [ Alcotest.test_case "basic" `Quick test_setup ]);
      ( "solve",
        [
          Alcotest.test_case "QP" `Quick test_solve;
          Alcotest.test_case "LP" `Quick test_solve_lp;
          Alcotest.test_case "dual variables" `Quick test_solve_dual;
          Alcotest.test_case "solution dimensions" `Quick
            test_solution_dimensions;
        ] );
      ("info", [ Alcotest.test_case "fields populated" `Quick test_info_fields ]);
      ( "update",
        [
          Alcotest.test_case "change b" `Quick test_update_b;
          Alcotest.test_case "change c" `Quick test_update_c;
        ] );
      ( "warm_start",
        [ Alcotest.test_case "reuse solution" `Quick test_warm_start ] );
      ( "validation",
        [
          Alcotest.test_case "setup rejects bad data" `Quick
            test_setup_rejects_bad_data;
          Alcotest.test_case "update rejects wrong lengths" `Quick
            test_update_rejects_wrong_lengths;
        ] );
      ( "lifetimes",
        [
          Alcotest.test_case "setup, solve, warm solve under GC" `Quick
            test_lifetimes;
          Alcotest.test_case "second-order cone under GC" `Quick
            test_lifetimes_soc;
        ] );
    ]
