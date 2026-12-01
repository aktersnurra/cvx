(* OSQP and SCS each bundle their own copy of QDLDL. Both solvers must work
   when loaded into the same process, in either order and interleaved. *)

open Cvx.Sparse

let unwrap = function Ok x -> x | Error _ -> Alcotest.fail "unexpected error"

(* minimize ½x'Px + q'x subject to x0 + x1 = 1, 0 <= x <= 0.7.
   Optimum (0.3, 0.7). *)
let p = Csc.upper_triangle (Csc.of_dense [| [| 4.0; 1.0 |]; [| 1.0; 2.0 |] |])
let q = [| 1.0; 1.0 |]

let solve_with_osqp () =
  let a = Csc.of_dense [| [| 1.0; 1.0 |]; [| 1.0; 0.0 |]; [| 0.0; 1.0 |] |] in
  let l = [| 1.0; 0.0; 0.0 |] and u = [| 1.0; 0.7; 0.7 |] in
  let t = Osqp.setup ~p ~q ~a ~l ~u () |> unwrap in
  (Osqp.solve t |> unwrap).x

let solve_with_scs () =
  (* Same problem as Ax + s = b: one equality row, then x >= 0 and x <= 0.7. *)
  let a =
    Csc.of_dense
      [|
        [| 1.0; 1.0 |];
        [| -1.0; 0.0 |];
        [| 0.0; -1.0 |];
        [| 1.0; 0.0 |];
        [| 0.0; 1.0 |];
      |]
  in
  let b = [| 1.0; 0.0; 0.0; 0.7; 0.7 |] in
  let cone : Scs.cone =
    {
      z = 1;
      l = 4;
      bu = [||];
      bl = [||];
      q = [||];
      s = [||];
      cs = [||];
      ep = 0;
      ed = 0;
      p = [||];
    }
  in
  let t = Scs.setup ~c:q ~a ~b ~p ~cone () |> unwrap in
  (Scs.solve t () |> unwrap |> fst).x

let check name x =
  Alcotest.(check (float 1e-2)) (name ^ " x[0]") 0.3 x.(0);
  Alcotest.(check (float 1e-2)) (name ^ " x[1]") 0.7 x.(1)

let test_interleaved () =
  for _ = 1 to 3 do
    check "osqp" (solve_with_osqp ());
    check "scs" (solve_with_scs ())
  done

let test_agree () =
  let o = solve_with_osqp () and s = solve_with_scs () in
  Alcotest.(check (float 1e-2)) "x[0]" o.(0) s.(0);
  Alcotest.(check (float 1e-2)) "x[1]" o.(1) s.(1)

let () =
  Alcotest.run "Solvers together"
    [
      ( "one process",
        [
          Alcotest.test_case "interleaved solves" `Quick test_interleaved;
          Alcotest.test_case "same problem, same answer" `Quick test_agree;
        ] );
    ]
