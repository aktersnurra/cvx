(* The DSL and the canonicalizer, without a real solver: a fake one records
   the cone program it is given. *)

open Cvx
open Hegel
open Hegel.Generators
open Cvx_test_support
open Gen

let last_program : Cone_program.t option ref = ref None

type update =
  { p : Sparse.Csc.t option
  ; q : float array option
  ; a : Sparse.Csc.t option
  ; b : float array option
  }

let no_update = { p = None; q = None; a = None; b = None }
let last_update = ref no_update

(* When set, the fake solver reports infeasibility with this certificate. *)
let certificate : (Cone_program.t -> float array) option ref = ref None

(* When set, the fake solver stops early, with or without a point. *)
let early : (Cone_program.t -> Solver.raw option) option ref = ref None

(* Returns x_j = j, so the value of a variable shows which columns it has. *)
let fake : Solver.t =
  (module struct
    type t = Cone_program.t

    let name = "fake"
    let supports _ = true
    let used _ = name

    let setup p =
      last_program := Some p;
      last_update := no_update;
      Ok p
    ;;

    let update _ ?p ?q ?a ?b () =
      last_update := { p; q; a; b };
      Ok ()
    ;;

    let solve ?warm_start:_ p : (Solver.raw, Solver.failure) result =
      match !certificate, !early with
      | Some f, _ -> Error (Infeasible (Some (f p)))
      | None, Some f -> Error (Iteration_limit (f p))
      | None, None ->
        Ok
          { x = Array.init (Cone_program.num_vars p) float_of_int
          ; y = Array.init (Cone_program.num_rows p) float_of_int
          }
    ;;
  end)
;;

let ok = function
  | Ok x -> x
  | Error e -> Alcotest.failf "unexpected error: %s" (error_to_string e)
;;

let program problem = Compiled.program (compile ~solver:fake problem)

let raises_invalid_argument f =
  match f () with
  | _ -> false
  | exception Invalid_argument _ -> true
;;

let message f =
  match f () with
  | _ -> ""
  | exception Invalid_argument m -> m
;;

let coeff = floats ~min_value:(-5.) ~max_value:5. ()

let vector tc label n =
  draw tc ~label (lists coeff ~min_size:n ~max_size:n ()) |> Array.of_list
;;

(* A problem with every kind of cone, built from the given numbers. *)
let template ~n ~a ~b ~c ~bound =
  let open Syntax in
  let x = var ~name:"x" n
  and t = var ~name:"t" 1 in
  minimize
    (sum_squares ((mat a *@ x) - vec b) + dot c x + norm1 x + exp t + power t 2.0)
    ~subject_to:[ sum x ==. bound; norm2 x <= t; x >=. -1. ]
;;

let draw_template tc ~n =
  let m = draw tc ~label:"rows" (integers ~min_value:1 ~max_value:4 ()) in
  let a = matrix ~label:"a" tc ~elements:coeff ~nrows:m ~ncols:n in
  template
    ~n
    ~a
    ~b:(vector tc "b" m)
    ~c:(vector tc "c" n)
    ~bound:(draw tc ~label:"bound" coeff)
;;

(* A solver fixes the sparsity pattern at setup, so it must depend only on
   the shape of the problem and never on its numbers, zeros included. *)
let pattern_ignores_values tc =
  let n = draw tc ~label:"n" (integers ~min_value:1 ~max_value:4 ()) in
  let m = draw tc ~label:"rows" (integers ~min_value:1 ~max_value:4 ()) in
  let zeros = Array.make_matrix m n 0.0 in
  let first =
    program (template ~n ~a:zeros ~b:(Array.make m 0.0) ~c:(Array.make n 0.0) ~bound:0.0)
  in
  let a = matrix ~label:"a" tc ~elements:coeff ~nrows:m ~ncols:n in
  let second =
    program
      (template
         ~n
         ~a
         ~b:(vector tc "b" m)
         ~c:(vector tc "c" n)
         ~bound:(draw tc ~label:"bound" coeff))
  in
  require
    tc
    ~msg:"A pattern depends on the values"
    (Sparse.Csc.same_pattern first.a second.a);
  require
    tc
    ~msg:"P pattern depends on the values"
    (Sparse.Csc.same_pattern first.p second.p);
  require tc ~msg:"cones depend on the values" (first.cones = second.cones)
;;

let program_is_well_formed tc =
  let n = draw tc ~label:"n" (integers ~min_value:1 ~max_value:4 ()) in
  let p = program (draw_template tc ~n) in
  require
    tc
    ~msg:"cones do not cover the rows"
    (Cone_program.rows p.cones = Cone_program.num_rows p);
  require tc ~msg:"P is not upper triangular" (Sparse.Csc.is_upper_triangular p.p);
  require tc ~msg:"expected one exponential cone" (p.cones.exp = 1);
  require tc ~msg:"expected one power cone" (p.cones.power = [ 0.5 ]);
  require
    tc
    ~msg:"expected one second-order cone of dimension n + 1"
    (p.cones.soc = [ n + 1 ])
;;

(* Solving a compiled problem with parameter values gives the solver the same
   P, q, A and b as compiling the problem with those values written in. *)
let resolve_equals_recompile tc =
  let n = draw tc ~label:"n" (integers ~min_value:1 ~max_value:4 ()) in
  let c = vector tc "c" n
  and target = vector tc "target" n
  and mu = vector tc "mu" n in
  let level = draw tc ~label:"level" coeff in
  let gamma = draw tc ~label:"gamma" (floats ~min_value:0. ~max_value:5. ()) in
  let build ~target ~mu ~level ~gamma =
    let open Syntax in
    let x = var n in
    minimize
      (sum_squares (x - target)
       + dot c x
       - affine (mu x)
       + norm1 (x - target)
       + (gamma * sum_squares x)
       + (gamma * norm1 x))
      ~subject_to:
        [ sum x == level
        ; x <= target + const 1.
        ; affine (mu x) <=. 1.
        ; norm2 (concat [ affine (mu x); x ]) <=. 10.
        ; gamma * norm_inf x <=. 5.
        ]
  in
  let p_target = param "target" n
  and p_mu = param "mu" n
  and p_level = param "level" 1 in
  let p_gamma = Nonneg.param "gamma" in
  let compiled =
    compile
      ~solver:fake
      (build ~target:p_target ~mu:(dot_param p_mu) ~level:p_level ~gamma:p_gamma)
  in
  let _ =
    solve
      compiled
      ~params:
        [ bind p_target target
        ; bind p_mu mu
        ; bind p_level [| level |]
        ; Nonneg.bind p_gamma gamma
        ]
    |> ok
  in
  let got = !last_update in
  let fresh =
    program
      (build ~target:(vec target) ~mu:(dot mu) ~level:(const level) ~gamma:(nonneg gamma))
  in
  let near u v = Array.for_all2 (fun a b -> Float.abs (a -. b) <= 1e-9) u v in
  let same_matrix (u : Sparse.Csc.t) (v : Sparse.Csc.t) =
    Sparse.Csc.same_pattern u v && near u.values v.values
  in
  let template = Compiled.program compiled in
  require tc ~msg:"the pattern of A changed" (Sparse.Csc.same_pattern template.a fresh.a);
  require tc ~msg:"the pattern of P changed" (Sparse.Csc.same_pattern template.p fresh.p);
  require tc ~msg:"A differs" (same_matrix (Option.get got.a) fresh.a);
  require tc ~msg:"P differs" (same_matrix (Option.get got.p) fresh.p);
  require tc ~msg:"q differs" (near (Option.get got.q) fresh.q);
  require tc ~msg:"b differs" (near (Option.get got.b) fresh.b)
;;

(* Matrices are sent to the solver only when a parameter sits in them. *)
let test_updates_only_what_changes () =
  let open Syntax in
  let x = var 2
  and p = param "p" 2 in
  let compiled = compile ~solver:fake (minimize (sum_squares (x - p))) in
  let _ = solve compiled ~params:[ bind p [| 1.; 2. |] ] |> ok in
  Alcotest.(check bool) "no P" true (!last_update.p = None);
  Alcotest.(check bool) "no A" true (!last_update.a = None);
  Alcotest.(check bool) "b" true (!last_update.b <> None)
;;

(* A certificate that uses only rows an atom added names the constraint the
   atom is in. Rows from the objective count only for an atom with a domain.
   The expressions are constant so that a single row is a certificate. *)
let test_certificate_owners () =
  let open Syntax in
  let k = vec [| 1.; 2. |] in
  let problem =
    minimize
      (norm2 k - log (const 4.))
      ~subject_to:
        [ Constraint.named "linear" (const 0. <=. 1.)
        ; Constraint.named "ball" (norm2 k <=. 1.)
        ]
  in
  let names rows =
    certificate.contents
    <- Some
         (fun p ->
           Array.init (Cone_program.num_rows p) (fun i ->
             if List.mem i rows then 1. else 0.));
    Fun.protect
      ~finally:(fun () -> certificate.contents <- None)
      (fun () ->
         match compile ~solver:fake problem |> solve with
         | Error (Infeasible names) -> names
         | _ -> Alcotest.fail "expected Infeasible")
  in
  (* Rows: 0 and 1 are the two inequalities; 2-4 are the cone of the
     objective's norm; 5-7 the cone of the constraint's; 8-10 the cone of the
     objective's log. *)
  let cones = (program problem).cones in
  Alcotest.(check (list int)) "second-order cones" [ 3; 3 ] cones.soc;
  Alcotest.(check int) "exponential cones" 1 cones.exp;
  Alcotest.(check (list string)) "direct row" [ "linear" ] (names [ 0 ]);
  Alcotest.(check (list string)) "objective atom without a domain" [] (names [ 3 ]);
  Alcotest.(check (list string))
    "objective atom with a domain"
    [ "the domain of the objective" ]
    (names [ 9 ]);
  Alcotest.(check (list string)) "constraint cone" [ "ball" ] (names [ 6 ]);
  Alcotest.(check (list string))
    "problem order"
    [ "the domain of the objective"; "linear"; "ball" ]
    (names [ 7; 0; 10 ])
;;

(* A solver that stops short of its tolerances can hand over where it
   stood. That point comes back as a solution inside the error, to read like
   any other, and never as a result. *)
let test_stopped_early () =
  let open Syntax in
  let x = var 2 in
  let stopped point =
    early.contents <- Some point;
    Fun.protect
      ~finally:(fun () -> early.contents <- None)
      (fun () ->
         compile ~solver:fake (minimize (sum x) ~subject_to:[ x >=. 0. ]) |> solve)
  in
  (match
     stopped (fun p ->
       Some
         { x = Array.init (Cone_program.num_vars p) (fun j -> 10. +. float_of_int j)
         ; y = Array.make (Cone_program.num_rows p) 0.
         })
   with
   | Error (Iteration_limit (Some close)) ->
     Alcotest.(check (array (float 0.)))
       "the point"
       [| 10.; 11. |]
       (Solution.value close x);
     Alcotest.(check (float 0.)) "its objective" 21. (Solution.objective close)
   | _ -> Alcotest.fail "expected Iteration_limit with a point");
  match stopped (fun _ -> None) with
  | Error (Iteration_limit None as e) ->
    Alcotest.(check string)
      "in words"
      "the solver stopped before it met its tolerances"
      (error_to_string e)
  | _ -> Alcotest.fail "expected Iteration_limit without a point"
;;

(* A certificate that leaves a variable's column uncancelled is missing a
   row, which can be any row on that column. *)
let test_incomplete_certificate () =
  let open Syntax in
  let x = var 1
  and y = var 1 in
  let problem =
    minimize
      (x + y)
      ~subject_to:
        [ Constraint.named "first" (x >=. 1.)
        ; Constraint.named "second" (x <=. 0.)
        ; Constraint.named "elsewhere" (y <=. 0.)
        ]
  in
  let names y =
    certificate.contents <- Some (fun _ -> y);
    Fun.protect
      ~finally:(fun () -> certificate.contents <- None)
      (fun () ->
         match compile ~solver:fake problem |> solve with
         | Error (Infeasible names) -> names
         | _ -> Alcotest.fail "expected Infeasible")
  in
  Alcotest.(check (list string)) "complete" [ "first"; "second" ] (names [| 1.; 1.; 0. |]);
  Alcotest.(check (list string))
    "missing a row"
    [ "first"; "second" ]
    (names [| 1.; 0.; 0. |])
;;

(* A solver whose setup fails: nothing the caller can act on, so it is an
   exception and not a result. *)
let test_setup_failure () =
  let refusing : Solver.t =
    let (module F) = fake in
    (module struct
      include F

      let setup _ = Error "out of memory"
    end)
  in
  match compile ~solver:refusing (minimize (sum (var 1))) with
  | exception Failure msg ->
    Alcotest.(check string) "message" "Cvx.compile: out of memory" msg
  | _ -> Alcotest.fail "expected Failure"
;;

let test_parameter_products () =
  let open Syntax in
  let x = var 2
  and p = param "p" 2
  and g = Nonneg.param "g" in
  (match compile ~solver:fake (minimize (g * dot_param p x)) with
   | exception Invalid_argument _ -> ()
   | _ -> Alcotest.fail "expected a product of two parameters to be refused");
  Alcotest.(check bool)
    "negative value"
    true
    (raises_invalid_argument (fun () -> Nonneg.bind g (-1.)));
  Alcotest.(check bool)
    "bind a number"
    true
    (raises_invalid_argument (fun () -> Nonneg.bind (nonneg 2.) 1.));
  Alcotest.(check (array (float 1e-12)))
    "evaluate"
    [| 6. |]
    (evaluate ~params:[ Nonneg.bind g 3. ] (g * const 2.))
;;

(* Every variable gets its own block of columns, in first-use order, before
   any column the canonicalizer adds. *)
let variables_get_disjoint_blocks tc =
  let dims =
    draw
      tc
      ~label:"dims"
      (lists (integers ~min_value:1 ~max_value:4 ()) ~min_size:1 ~max_size:5 ())
  in
  let vars = List.map (fun d -> var d) dims in
  let open Syntax in
  let objective = sum_for (List.length vars) (fun i -> norm1 (List.nth vars i)) in
  let sol = compile ~solver:fake (minimize objective) |> solve |> ok in
  let next = ref 0 in
  List.iter
    (fun v ->
       let values = Solution.value sol v in
       Array.iter
         (fun col ->
            require
              tc
              ~msg:"columns are not contiguous in first-use order"
              (int_of_float col = !next);
            incr next)
         values)
    vars
;;

let test_quadratics () =
  let open Syntax in
  let x = var 3 in
  let in_objective =
    program
      (minimize
         (sum_squares x
          + (nonneg 2.
             * quad_form
                 x
                 (psd [| [| 1.; 0.; 0. |]; [| 0.; 1.; 0. |]; [| 0.; 0.; 0. |] |]))))
  in
  Alcotest.(check bool)
    "squares in the objective stay a QP"
    true
    (Cone_program.is_qp in_objective);
  Alcotest.(check int) "one P entry per squared term" 5 (Sparse.Csc.nnz in_objective.p);
  let in_constraint = program (minimize (sum x) ~subject_to:[ sum_squares x <=. 1. ]) in
  Alcotest.(check (list int))
    "a square in a constraint is a second-order cone"
    [ 5 ]
    in_constraint.cones.soc;
  let maximized = program (maximize (sum x - sum_squares x)) in
  Alcotest.(check bool)
    "a subtracted square, maximized, stays a QP"
    true
    (Cone_program.is_qp maximized)
;;

let test_pp () =
  let open Syntax in
  let x = var ~name:"x" 3
  and x0 = param "x0" 3 in
  let problem =
    minimize
      (sum_squares (x - x0) + (nonneg 2. * norm1 x))
      ~subject_to:[ Constraint.named "budget" (sum x ==. 1.); x >=. 0. ]
  in
  Alcotest.(check string)
    "printed"
    "minimize  sum_squares(x - x0) + 2 norm1(x)\n\
     subject to\n\
    \  budget: sum(x) == 1\n\
    \  [0; 0; 0] <= x"
    (Format.asprintf "%a" pp problem)
;;

let test_dimension_errors () =
  let x = var ~name:"x" 3
  and y = var ~name:"y" 4 in
  Alcotest.(check string)
    "names both operands"
    "Cvx.+: dimensions differ: x (dimension 3) and y (dimension 4)"
    (message (fun () -> add x y));
  Alcotest.(check bool) "scalar broadcasts" true (dim (add x (const 1.)) = 3);
  Alcotest.(check bool)
    "constraint sides"
    true
    (raises_invalid_argument (fun () -> eq x y));
  Alcotest.(check bool)
    "matrix columns"
    true
    (raises_invalid_argument (fun () -> mul (mat [| [| 1.; 2. |] |]) x));
  Alcotest.(check bool)
    "dot length"
    true
    (raises_invalid_argument (fun () -> dot [| 1. |] x));
  Alcotest.(check bool)
    "quad_form dimension"
    true
    (raises_invalid_argument (fun () -> quad_form x (psd [| [| 1. |] |])));
  Alcotest.(check bool)
    "vector objective"
    true
    (raises_invalid_argument (fun () -> minimize (abs x)));
  Alcotest.(check bool)
    "index out of range"
    true
    (raises_invalid_argument (fun () -> index x 3));
  Alcotest.(check bool)
    "family index out of range"
    true
    (raises_invalid_argument (fun () -> get (var_seq 2 1) 2));
  Alcotest.(check bool)
    "negative nonneg"
    true
    (raises_invalid_argument (fun () -> nonneg (-1.)));
  Alcotest.(check bool)
    "nan nonneg"
    true
    (raises_invalid_argument (fun () -> nonneg Float.nan));
  Alcotest.(check bool)
    "power below 1"
    true
    (raises_invalid_argument (fun () -> power x 0.5));
  Alcotest.(check bool)
    "inverse power of zero"
    true
    (raises_invalid_argument (fun () -> inv_power x 0.));
  Alcotest.(check bool)
    "nan in vec"
    true
    (raises_invalid_argument (fun () -> vec [| Float.nan |]));
  Alcotest.(check bool)
    "variable in dot_param"
    true
    (raises_invalid_argument (fun () -> dot_param x x))
;;

let test_parameters () =
  let p = param "p" 2
  and x = var 2 in
  Alcotest.(check (array (float 1e-12)))
    "evaluate"
    [| 3.; 5. |]
    (evaluate ~params:[ bind p [| 1.; 2. |] ] (add (scale 2. p) (const 1.)));
  Alcotest.(check bool)
    "evaluate with a variable"
    true
    (raises_invalid_argument (fun () -> evaluate x));
  Alcotest.(check bool)
    "evaluate without a value"
    true
    (raises_invalid_argument (fun () -> evaluate p));
  Alcotest.(check bool)
    "bind a non-parameter"
    true
    (raises_invalid_argument (fun () -> bind x [| 1.; 2. |]));
  Alcotest.(check bool)
    "bind the wrong length"
    true
    (raises_invalid_argument (fun () -> bind p [| 1. |]));
  Alcotest.(check bool)
    "bind a value that is not a number"
    true
    (raises_invalid_argument (fun () -> bind p [| 1.; Float.nan |]));
  Alcotest.(check bool)
    "bind an infinite value"
    true
    (raises_invalid_argument (fun () -> bind p [| Float.infinity; 1. |]))
;;

(* Solving and evaluating must not disagree about a parameter's value. *)
let test_parameter_bound_twice () =
  let open Syntax in
  let x = var 1
  and p = param "p" 1 in
  let compiled = compile ~solver:fake (minimize (sum_squares (x - p))) in
  match solve compiled ~params:[ bind p [| 1. |]; bind p [| 2. |] ] with
  | exception Invalid_argument msg ->
    Alcotest.(check string) "message" "Cvx.solve: parameter p is bound more than once" msg
  | _ -> Alcotest.fail "expected a second binding to be refused"
;;

let test_warm_start_from_another_problem () =
  let x = var 1 in
  let compiled () = compile ~solver:fake (minimize (sum_squares x)) in
  let first = compiled ()
  and second = compiled () in
  let sol = solve first |> ok in
  Alcotest.(check bool) "same problem" true (Result.is_ok (solve ~warm_start:sol first));
  match solve ~warm_start:sol second with
  | exception Invalid_argument msg ->
    Alcotest.(check string)
      "message"
      "Cvx.solve: the warm start is from a different problem"
      msg
  | _ -> Alcotest.fail "expected the warm start to be refused"
;;

(* The cone forms accept these points with value zero. *)
let test_values_at_the_edge () =
  let zero = const 0. in
  Alcotest.(check (array (float 0.)))
    "0 / 0"
    [| 0. |]
    (evaluate (quad_over_lin zero zero));
  Alcotest.(check (array (float 0.)))
    "0 log (0 / 0)"
    [| 0. |]
    (evaluate (rel_entr zero zero));
  Alcotest.(check (array (float 0.)))
    "1 / 0"
    [| Float.infinity |]
    (evaluate (quad_over_lin (const 1.) zero));
  Alcotest.(check (array (float 0.)))
    "1 log (1 / 0)"
    [| Float.infinity |]
    (evaluate (rel_entr (const 1.) zero))
;;

(* A solution with some variables given other values is still a solution of
   the same compiled problem, for use as a warm start. *)
let test_with_values () =
  let open Syntax in
  let x = var 2
  and y = var 1
  and stranger = var 1 in
  let compiled = compile ~solver:fake (minimize (sum x + y) ~subject_to:[ x >=. 0. ]) in
  let sol = solve compiled |> ok in
  let moved = Solution.with_values sol [ x, [| 7.; 8. |] ] in
  Alcotest.(check (array (float 0.)))
    "the new values"
    [| 7.; 8. |]
    (Solution.value moved x);
  Alcotest.(check (array (float 0.)))
    "the rest is kept"
    (Solution.value sol y)
    (Solution.value moved y);
  Alcotest.(check (array (float 0.)))
    "the original is untouched"
    (Solution.value sol x)
    (Solution.value (solve compiled |> ok) x);
  Alcotest.(check bool)
    "accepted as a warm start"
    true
    (Result.is_ok (solve ~warm_start:moved compiled));
  Alcotest.(check bool)
    "wrong length"
    true
    (raises_invalid_argument (fun () -> Solution.with_values sol [ x, [| 1. |] ]));
  Alcotest.(check bool)
    "not a variable"
    true
    (raises_invalid_argument (fun () -> Solution.with_values sol [ sum x, [| 1. |] ]));
  Alcotest.(check bool)
    "a variable of another problem"
    true
    (raises_invalid_argument (fun () -> Solution.with_values sol [ stranger, [| 1. |] ]))
;;

let test_duals_and_values () =
  let open Syntax in
  let x = var 2
  and stranger = var 1 in
  let first = x >=. 0.
  and second = sum x ==. 1. in
  let other = x <=. 5. in
  let sol =
    compile ~solver:fake (minimize (sum x) ~subject_to:[ first; second ]) |> solve |> ok
  in
  (* Zero rows come first, then nonnegative rows; the fake returns y_i = i. *)
  Alcotest.(check (array (float 0.))) "equality rows" [| 0. |] (Solution.dual sol second);
  Alcotest.(check (array (float 0.)))
    "inequality rows"
    [| 1.; 2. |]
    (Solution.dual sol first);
  Alcotest.(check bool)
    "foreign constraint"
    true
    (raises_invalid_argument (fun () -> Solution.dual sol other));
  Alcotest.(check bool)
    "foreign variable"
    true
    (raises_invalid_argument (fun () -> Solution.value sol stranger))
;;

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run
    "DSL"
    [ ( "canonical form"
      , [ case "pattern ignores values" (property pattern_ignores_values)
        ; case "program is well formed" (property program_is_well_formed)
        ; case "re-solve equals recompile" (property resolve_equals_recompile)
        ; case "variables get disjoint blocks" (property variables_get_disjoint_blocks)
        ; case "where squares go" test_quadratics
        ] )
    ; ( "surface"
      , [ case "printing" test_pp
        ; case "dimension errors" test_dimension_errors
        ; case "parameters" test_parameters
        ; case "updates only what changes" test_updates_only_what_changes
        ; case "parameter products" test_parameter_products
        ; case "setup failure" test_setup_failure
        ; case "certificate owners" test_certificate_owners
        ; case "incomplete certificate" test_incomplete_certificate
        ; case "stopped early" test_stopped_early
        ; case "parameter bound twice" test_parameter_bound_twice
        ; case "warm start from another problem" test_warm_start_from_another_problem
        ; case "values at the edge of a domain" test_values_at_the_edge
        ; case "duals and values" test_duals_and_values
        ; case "a solution with other values" test_with_values
        ] )
    ]
;;
