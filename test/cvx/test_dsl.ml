(* The DSL and the canonicalizer, without a real solver: a fake one records
   the cone program it is given. *)

open Cvx
open Hegel
open Hegel.Generators
open Cvx_test_support
open Gen

let last_program : Cone_program.t option ref = ref None
let last_update : (float array option * float array option) ref = ref (None, None)

(* Returns x_j = j, so the value of a variable shows which columns it has. *)
let fake : Solver.t =
  (module struct
    type t = Cone_program.t

    let name = "fake"
    let supports _ = true
    let used _ = name

    let setup p =
      last_program := Some p;
      last_update := (None, None);
      Ok p

    let update _ ?q ?b () =
      last_update := (q, b);
      Ok ()

    let solve ?warm_start:_ p : (Solver.raw, Solver.failure) result =
      Ok
        {
          x = Array.init (Cone_program.num_vars p) float_of_int;
          y = Array.init (Cone_program.num_rows p) float_of_int;
          status = Optimal;
        }
  end)

let ok = function
  | Ok x -> x
  | Error e -> Alcotest.failf "unexpected error: %s" (error_to_string e)

let program problem = Compiled.program (compile ~solver:fake problem |> ok)

let raises_invalid_argument f =
  match f () with _ -> false | exception Invalid_argument _ -> true

let message f = match f () with _ -> "" | exception Invalid_argument m -> m
let coeff = floats ~min_value:(-5.) ~max_value:5. ()
let vector tc label n = draw tc ~label (lists coeff ~min_size:n ~max_size:n ()) |> Array.of_list

(* A problem with every kind of cone, built from the given numbers. *)
let template ~n ~a ~b ~c ~bound =
  let open Syntax in
  let x = var ~name:"x" n and t = var ~name:"t" 1 in
  minimize
    (sum_squares ((mat a *@ x) - vec b) + dot c x + norm1 x + exp t + power t 2.0)
    ~subject_to:[ sum x ==. bound; norm2 x <= t; x >=. -1. ]

let draw_template tc ~n =
  let m = draw tc ~label:"rows" (integers ~min_value:1 ~max_value:4 ()) in
  let a = matrix ~label:"a" tc ~elements:coeff ~nrows:m ~ncols:n in
  template ~n ~a ~b:(vector tc "b" m) ~c:(vector tc "c" n)
    ~bound:(draw tc ~label:"bound" coeff)

(* A solver fixes the sparsity pattern at setup, so it must depend only on
   the shape of the problem and never on its numbers, zeros included. *)
let pattern_ignores_values tc =
  let n = draw tc ~label:"n" (integers ~min_value:1 ~max_value:4 ()) in
  let m = draw tc ~label:"rows" (integers ~min_value:1 ~max_value:4 ()) in
  let zeros = Array.make_matrix m n 0.0 in
  let first = program (template ~n ~a:zeros ~b:(Array.make m 0.0) ~c:(Array.make n 0.0) ~bound:0.0) in
  let a = matrix ~label:"a" tc ~elements:coeff ~nrows:m ~ncols:n in
  let second =
    program (template ~n ~a ~b:(vector tc "b" m) ~c:(vector tc "c" n) ~bound:(draw tc ~label:"bound" coeff))
  in
  require tc ~msg:"A pattern depends on the values" (Sparse.Csc.same_pattern first.a second.a);
  require tc ~msg:"P pattern depends on the values" (Sparse.Csc.same_pattern first.p second.p);
  require tc ~msg:"cones depend on the values" (first.cones = second.cones)

let program_is_well_formed tc =
  let n = draw tc ~label:"n" (integers ~min_value:1 ~max_value:4 ()) in
  let p = program (draw_template tc ~n) in
  require tc ~msg:"cones do not cover the rows"
    (Cone_program.rows p.cones = Cone_program.num_rows p);
  require tc ~msg:"P is not upper triangular" (Sparse.Csc.is_upper_triangular p.p);
  require tc ~msg:"expected one exponential cone" (p.cones.exp = 1);
  require tc ~msg:"expected one power cone" (p.cones.power = [ 0.5 ]);
  require tc ~msg:"expected one second-order cone of dimension n + 1"
    (p.cones.soc = [ n + 1 ])

(* Solving a compiled problem with parameter values gives the solver the same
   q and b as compiling the problem with those values written in. *)
let resolve_equals_recompile tc =
  let n = draw tc ~label:"n" (integers ~min_value:1 ~max_value:4 ()) in
  let c = vector tc "c" n and target = vector tc "target" n and mu = vector tc "mu" n in
  let level = draw tc ~label:"level" coeff in
  let build ~target ~mu ~level =
    let open Syntax in
    let x = var n in
    minimize
      (sum_squares (x - target) + dot c x - mu x + norm1 (x - target))
      ~subject_to:[ sum x == level; x <= target + const 1. ]
  in
  let p_target = param "target" n and p_mu = param "mu" n and p_level = param "level" 1 in
  let compiled =
    compile ~solver:fake
      (build ~target:p_target ~mu:(dot_param p_mu) ~level:p_level)
    |> ok
  in
  let _ =
    solve compiled
      ~params:[ bind p_target target; bind p_mu mu; bind p_level [| level |] ]
    |> ok
  in
  let q, b = !last_update in
  let fresh = program (build ~target:(vec target) ~mu:(dot mu) ~level:(const level)) in
  let near u v = Array.for_all2 (fun a b -> Float.abs (a -. b) <= 1e-9) u v in
  let template = Compiled.program compiled in
  require tc ~msg:"A differs" (template.a = fresh.a);
  require tc ~msg:"P differs" (template.p = fresh.p);
  require tc ~msg:"q differs" (near (Option.get q) fresh.q);
  require tc ~msg:"b differs" (near (Option.get b) fresh.b)

(* Every variable gets its own block of columns, in first-use order, before
   any column the canonicalizer adds. *)
let variables_get_disjoint_blocks tc =
  let dims = draw tc ~label:"dims" (lists (integers ~min_value:1 ~max_value:4 ()) ~min_size:1 ~max_size:5 ()) in
  let vars = List.map (fun d -> var d) dims in
  let open Syntax in
  let objective = sum_for (List.length vars) (fun i -> norm1 (List.nth vars i)) in
  let sol = compile ~solver:fake (minimize objective) |> ok |> solve |> ok in
  let next = ref 0 in
  List.iter
    (fun v ->
      let values = Solution.value sol v in
      Array.iter
        (fun col ->
          require tc ~msg:"columns are not contiguous in first-use order"
            (int_of_float col = !next);
          incr next)
        values)
    vars

let test_quadratics () =
  let open Syntax in
  let x = var 3 in
  let in_objective = program (minimize (sum_squares x + (nonneg 2. * quad_form x (psd [| [| 1.; 0.; 0. |]; [| 0.; 1.; 0. |]; [| 0.; 0.; 0. |] |])))) in
  Alcotest.(check bool) "squares in the objective stay a QP" true
    (Cone_program.is_qp in_objective);
  Alcotest.(check int) "one P entry per squared term" 5 (Sparse.Csc.nnz in_objective.p);
  let in_constraint = program (minimize (sum x) ~subject_to:[ sum_squares x <=. 1. ]) in
  Alcotest.(check (list int)) "a square in a constraint is a second-order cone"
    [ 5 ] in_constraint.cones.soc;
  let maximized = program (maximize (sum x - sum_squares x)) in
  Alcotest.(check bool) "a subtracted square, maximized, stays a QP" true
    (Cone_program.is_qp maximized)

let test_pp () =
  let open Syntax in
  let x = var ~name:"x" 3 and x0 = param "x0" 3 in
  let problem =
    minimize
      (sum_squares (x - x0) + (nonneg 2. * norm1 x))
      ~subject_to:[ Constraint.named "budget" (sum x ==. 1.); x >=. 0. ]
  in
  Alcotest.(check string) "printed"
    "minimize  sum_squares(x - x0) + 2 norm1(x)\n\
     subject to\n\
    \  budget: sum(x) == 1\n\
    \  [0; 0; 0] <= x"
    (Format.asprintf "%a" pp problem)

let test_dimension_errors () =
  let x = var ~name:"x" 3 and y = var ~name:"y" 4 in
  Alcotest.(check string) "names both operands"
    "Cvx.+: dimensions differ: x (dimension 3) and y (dimension 4)"
    (message (fun () -> add x y));
  Alcotest.(check bool) "scalar broadcasts" true (dim (add x (const 1.)) = 3);
  Alcotest.(check bool) "constraint sides" true (raises_invalid_argument (fun () -> eq x y));
  Alcotest.(check bool) "matrix columns" true
    (raises_invalid_argument (fun () -> mul (mat [| [| 1.; 2. |] |]) x));
  Alcotest.(check bool) "dot length" true (raises_invalid_argument (fun () -> dot [| 1. |] x));
  Alcotest.(check bool) "quad_form dimension" true
    (raises_invalid_argument (fun () -> quad_form x (psd [| [| 1. |] |])));
  Alcotest.(check bool) "vector objective" true
    (raises_invalid_argument (fun () -> minimize (abs x)));
  Alcotest.(check bool) "index out of range" true (raises_invalid_argument (fun () -> index x 3));
  Alcotest.(check bool) "family index out of range" true
    (raises_invalid_argument (fun () -> get (var_seq 2 1) 2));
  Alcotest.(check bool) "negative nonneg" true (raises_invalid_argument (fun () -> nonneg (-1.)));
  Alcotest.(check bool) "nan nonneg" true (raises_invalid_argument (fun () -> nonneg Float.nan));
  Alcotest.(check bool) "power below 1" true (raises_invalid_argument (fun () -> power x 0.5));
  Alcotest.(check bool) "nan in vec" true (raises_invalid_argument (fun () -> vec [| Float.nan |]));
  Alcotest.(check bool) "variable in dot_param" true
    (raises_invalid_argument (fun () -> dot_param x x))

let test_parameters () =
  let p = param "p" 2 and x = var 2 in
  Alcotest.(check (array (float 1e-12))) "evaluate" [| 3.; 5. |]
    (evaluate ~params:[ bind p [| 1.; 2. |] ] (add (scale 2. p) (const 1.)));
  Alcotest.(check bool) "evaluate with a variable" true
    (raises_invalid_argument (fun () -> evaluate x));
  Alcotest.(check bool) "evaluate without a value" true
    (raises_invalid_argument (fun () -> evaluate p));
  Alcotest.(check bool) "bind a non-parameter" true
    (raises_invalid_argument (fun () -> bind x [| 1.; 2. |]));
  Alcotest.(check bool) "bind the wrong length" true
    (raises_invalid_argument (fun () -> bind p [| 1. |]))

let test_duals_and_values () =
  let open Syntax in
  let x = var 2 and stranger = var 1 in
  let first = x >=. 0. and second = sum x ==. 1. in
  let other = x <=. 5. in
  let sol = compile ~solver:fake (minimize (sum x) ~subject_to:[ first; second ]) |> ok |> solve |> ok in
  (* Zero rows come first, then nonnegative rows; the fake returns y_i = i. *)
  Alcotest.(check (array (float 0.))) "equality rows" [| 0. |] (Solution.dual sol second);
  Alcotest.(check (array (float 0.))) "inequality rows" [| 1.; 2. |] (Solution.dual sol first);
  Alcotest.(check bool) "foreign constraint" true
    (raises_invalid_argument (fun () -> Solution.dual sol other));
  Alcotest.(check bool) "foreign variable" true
    (raises_invalid_argument (fun () -> Solution.value sol stranger))

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run "DSL"
    [
      ( "canonical form",
        [
          case "pattern ignores values" (property pattern_ignores_values);
          case "program is well formed" (property program_is_well_formed);
          case "re-solve equals recompile" (property resolve_equals_recompile);
          case "variables get disjoint blocks" (property variables_get_disjoint_blocks);
          case "where squares go" test_quadratics;
        ] );
      ( "surface",
        [
          case "printing" test_pp;
          case "dimension errors" test_dimension_errors;
          case "parameters" test_parameters;
          case "duals and values" test_duals_and_values;
        ] );
    ]
