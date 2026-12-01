(* What the type checker accepts and rejects, against the real interface.
   Usage: test_typing.exe DIRECTORY_OF_CVX_CMI *)

open Cvx_test_support

let prelude =
  {|
let x = var 3 and w = var 3 and y = var 1
let p = psd [| [| 1. |] |]
|}

let type_error body = Typecheck.type_error (prelude ^ "let _ = " ^ body)

let accepted =
  [
    ("convex objective", "minimize (norm1 x)");
    ("concave objective", "maximize (log y)");
    ("affine in both", "minimize (sum x), maximize (sum x)");
    ("convex plus affine", "minimize (add (norm1 x) (sum x))");
    ("affine minus concave", "minimize (sub (sum x) (log y))");
    ("concave minus convex", "maximize (sub (sum w) (quad_form w p))");
    ("negated concave", "minimize (neg (log y))");
    ("convex below concave", "le (norm2 x) (sqrt y)");
    ("convex of convex increasing", "minimize (exp (norm1 x))");
    ("concave of concave increasing", "maximize (log (sqrt y))");
    ( "nonneg scaling of a curved term",
      "minimize (scale_nonneg (nonneg 2.) (norm1 x))" );
    ("minimize the largest eigenvalue", "minimize (lambda_max (Sym.var 2))");
    ("maximize log det", "maximize (log_det (Sym.var 2))");
    ( "log det minus a trace",
      "maximize (sub (log_det (Sym.var 2)) (Sym.trace (Sym.var 2)))" );
    ( "semidefinite constraint",
      "minimize (Sym.trace (Sym.var 2)) ~subject_to:[ Sym.psd (Sym.var 2) ]" );
    ( "nonneg parameter on a convex term",
      "minimize (scale_nonneg (Nonneg.param \"g\") (norm1 x))" );
    ( "nonneg parameter on a concave term",
      "maximize (scale_nonneg (Nonneg.param \"g\") (sqrt x))" );
    ( "family elements stay polymorphic",
      "let u = var_seq 3 2 in minimize (add (norm1 (get u 0)) (sum (get u 0)))"
    );
    ( "let-bound variable stays polymorphic",
      "let v = var 2 in minimize (add (norm1 v) (sum v))" );
    ( "coerced function parameter",
      "fun (v : (yes, yes) t) -> minimize (add (norm1 v) (affine v))" );
    ( "README: solve",
      {|fun problem state ->
          let solver = Solver.first_supported [] in
          let x0 = param "x0" 4 in
          let compiled = compile ~solver problem |> Result.get_ok in
          solve compiled ~params:[ bind x0 state ] |> Result.get_ok|}
    );
    ( "lasso",
      {|fun a b lam ->
          let open Syntax in
          let x = var ~name:"x" 10 in
          minimize
            (sum_squares ((mat a *@ x) - vec b) + (nonneg lam * norm1 x))
            ~subject_to:[ sum x ==. 1.; x >=. 0. ]|}
    );
    ( "mpc",
      {|fun ~a ~b ~q ~r ~horizon:h ->
          let open Syntax in
          let x = var_seq ~name:"x" Stdlib.(h + 1) 4 in
          let u = var_seq ~name:"u" h 2 in
          let x0 = param "x0" 4 in
          let a = mat a and b = mat b and q = psd q and r = psd r in
          minimize
            (sum_for h (fun t -> quad_form x.%(succ t) q + quad_form u.%(t) r))
            ~subject_to:
              [ x.%(0) == x0;
                for_all h (fun t ->
                    [ x.%(succ t) == (a *@ x.%(t)) + (b *@ u.%(t));
                      norm2 u.%(t) <=. 1. ]) ]|}
    );
    ( "utility",
      {|fun mu sigma ->
          let open Syntax in
          let w = var 5 in
          maximize
            (dot mu w - (nonneg 2. * quad_form w (psd sigma)) + log (sum w))
            ~subject_to:[ sum w ==. 1. ]|}
    );
  ]

let rejected =
  [
    ("concave plus convex", "minimize (add (log y) (norm1 y))");
    ("maximize a convex function", "maximize (norm1 x)");
    ("minimize a concave function", "minimize (log y)");
    ("convex minus convex", "minimize (sub (norm1 x) (norm2 x))");
    ("affine minus convex, minimized", "minimize (sub (sum x) (norm1 x))");
    ("convex above a constant", "le (const 1.) (norm2 w)");
    ("concave below a constant", "ge (const 1.) (log y)");
    ("equality with a convex side", "eq (norm1 x) (const 1.)");
    ("norm of a convex expression", "norm2 (norm1 x)");
    ("log of a convex expression", "log (exp y)");
    ("exp of a concave expression", "exp (log y)");
    ("float scaling of a curved term", "scale 2. (norm1 x)");
    ("matrix times a curved term", "mul (mat [| [| 1. |] |]) (norm1 x)");
    ("maximize the largest eigenvalue", "maximize (lambda_max (Sym.var 2))");
    ("minimize log det", "minimize (log_det (Sym.var 2))");
    ( "log det plus a largest eigenvalue",
      "add (log_det (Sym.var 2)) (lambda_max (Sym.var 2))" );
    ("matrix where a vector is expected", "norm2 (Sym.var 2)");
    ("float where nonneg is required", "scale_nonneg 2. (norm1 x)");
    ( "nonneg parameter does not flip curvature",
      "maximize (scale_nonneg (Nonneg.param \"g\") (norm1 x))" );
    ( "plain parameter where nonneg is required",
      "scale_nonneg (param \"g\" 1) (norm1 x)" );
    ("quad_form with a plain matrix", "quad_form x [| [| 1. |] |]");
    ( "README: convex minus convex",
      "let open Syntax in minimize (norm1 x - norm2 x)" );
    ("README: convex bounded below", "let open Syntax in [ norm2 w >=. 1. ]");
    ( "integer arithmetic under Syntax",
      "let open Syntax in let u = var_seq 3 2 in u.%(1 + 1)" );
    ( "function parameter used at two curvatures",
      "fun v -> minimize (add (norm1 v) v), maximize (add (log v) v)" );
  ]

let () =
  Typecheck.init ~cmi_dirs:[ Sys.argv.(1) ];
  let accepts (name, body) =
    Alcotest.test_case name `Quick (fun () ->
        Alcotest.(check (option string)) body None (type_error body))
  in
  (* A clash between two types, not an unbound name or a syntax error. *)
  let rejects (name, body) =
    Alcotest.test_case name `Quick (fun () ->
        let clash = "but an expression was expected of type" in
        match type_error body with
        | None -> Alcotest.failf "%s type-checks" body
        | Some msg ->
            let found =
              List.exists
                (fun i -> String.sub msg i (String.length clash) = clash)
                (List.init
                   (max 0 (String.length msg - String.length clash + 1))
                   Fun.id)
            in
            if not found then
              Alcotest.failf "%s fails for another reason: %s" body msg)
  in
  Alcotest.run
    ~argv:[| Sys.argv.(0) |]
    "Typing"
    [
      ("accepted", List.map accepts accepted);
      ("rejected", List.map rejects rejected);
    ]
