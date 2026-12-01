(* Differential test: the OCaml type checker against the Lean model.

   Hegel generates an expression tree. The Lean oracle (formal/Oracle.lean)
   says whether it types, and whether [minimize] and [maximize] accept it. The
   same three questions are put to the OCaml type checker, using the real
   interface of the library (cvx.cmi). Any disagreement fails the test.

   An application node carries one of the library's atoms, drawn from those
   that claim the node's curvature class (see atoms.ml). So every atom's type
   in cvx.mli is checked against the type the model gives its class.

   Usage: curvature_bridge.exe PATH_TO_ORACLE DIRECTORY_OF_CVX_CMI *)

open Cvx_test_support
open Hegel
open Hegel.Generators

type shape = Atoms.shape =
  | Affine
  | Convex
  | Concave

type mono = Atoms.mono =
  | Incr
  | Decr
  | Nonmono

type expr =
  | Leaf
  | Add of expr * expr
  | Sub of expr * expr
  | Neg of expr
  | Scale of expr
  | App of Atoms.t * expr

let shape_name = function
  | Affine -> "affine"
  | Convex -> "convex"
  | Concave -> "concave"
;;

let mono_name = function
  | Incr -> "incr"
  | Decr -> "decr"
  | Nonmono -> "nonmono"
;;

(* Prefix form read by the oracle. *)
let rec to_oracle = function
  | Leaf -> "leaf"
  | Add (a, b) -> Printf.sprintf "add %s %s" (to_oracle a) (to_oracle b)
  | Sub (a, b) -> Printf.sprintf "sub %s %s" (to_oracle a) (to_oracle b)
  | Neg a -> Printf.sprintf "neg %s" (to_oracle a)
  | Scale a -> Printf.sprintf "scale %s" (to_oracle a)
  | App (atom, a) ->
    Printf.sprintf
      "app %s %s %s"
      (shape_name atom.shape)
      (mono_name atom.mono)
      (to_oracle a)
;;

let rec to_ocaml = function
  | Leaf -> "(var 3)"
  | Add (a, b) -> Printf.sprintf "(add %s %s)" (to_ocaml a) (to_ocaml b)
  | Sub (a, b) -> Printf.sprintf "(sub %s %s)" (to_ocaml a) (to_ocaml b)
  | Neg a -> Printf.sprintf "(neg %s)" (to_ocaml a)
  | Scale a -> Printf.sprintf "(scale_nonneg (nonneg 2.) %s)" (to_ocaml a)
  | App (atom, a) -> atom.source (to_ocaml a)
;;

let type_checks = Typecheck.type_checks

type verdict =
  { types : bool
  ; minimize : bool
  ; maximize : bool
  }

let ocaml_verdict e =
  let src = to_ocaml e in
  { types = type_checks (Printf.sprintf "let _ = %s" src)
  ; minimize = type_checks (Printf.sprintf "let _ = minimize %s" src)
  ; maximize = type_checks (Printf.sprintf "let _ = maximize %s" src)
  }
;;

(* The Lean side: one line in, one line out. *)

let oracle =
  lazy
    (let path =
       if Array.length Sys.argv = 3
       then Sys.argv.(1)
       else (
         prerr_endline "usage: curvature_bridge.exe PATH_TO_ORACLE DIRECTORY_OF_CVX_CMI";
         exit 2)
     in
     Unix.open_process_args path [| path |])
;;

let oracle_verdict e =
  let ic, oc = Lazy.force oracle in
  output_string oc (to_oracle e);
  output_char oc '\n';
  flush oc;
  let line = input_line ic in
  match String.split_on_char ' ' line with
  | [ ty; _dcp; min; max ] ->
    { types = ty <> "error"; minimize = min = "1"; maximize = max = "1" }
  | _ -> failwith ("oracle: unexpected reply: " ^ line)
;;

(* Generators *)

let choice tc n = draw_silent tc (integers ~min_value:0 ~max_value:(n - 1) ())
let depth tc = draw_silent tc (integers ~min_value:0 ~max_value:6 ())
let pick tc options = List.nth options (choice tc (List.length options))

(* Any tree. Most deep ones break a rule somewhere. *)
let rec any_expr tc depth =
  if depth = 0
  then Leaf
  else (
    let sub () = any_expr tc (depth - 1) in
    match choice tc 6 with
    | 0 -> Leaf
    | 1 ->
      let a = sub () in
      Add (a, sub ())
    | 2 ->
      let a = sub () in
      Sub (a, sub ())
    | 3 -> Neg (sub ())
    | 4 -> Scale (sub ())
    | _ ->
      (* Uniform over classes, so that affine atoms, which are the most
           numerous, do not crowd out the ones that can break a rule. *)
      let shape = pick tc [ Affine; Convex; Concave ] in
      let mono = pick tc [ Incr; Decr; Nonmono ] in
      App (pick tc (Atoms.of_class shape mono), sub ()))
;;

let flip = function
  | Convex -> Concave
  | Concave -> Convex
  | Affine -> Affine
;;

(* A tree built to have the requested curvature, so that deep accepted
   expressions are exercised and not only shallow ones. *)
let rec expr_of_curvature tc depth want =
  if depth = 0
  then Leaf
  else (
    let sub c = expr_of_curvature tc (depth - 1) c in
    let app shape mono arg = App (pick tc (Atoms.of_class shape mono), arg) in
    let structural =
      [ (fun () ->
          let a = sub want in
          Add (a, sub want))
      ; (fun () ->
          let a = sub want in
          Sub (a, sub (flip want)))
      ; (fun () -> Neg (sub (flip want)))
      ; (fun () -> Scale (sub want))
      ; (fun () -> app Affine Incr (sub want))
      ; (fun () -> app Affine Decr (sub (flip want)))
      ; (fun () -> app Affine Nonmono (sub Affine))
      ; (fun () -> sub Affine)
      ]
    in
    let curved =
      match want with
      | Affine -> []
      | Convex | Concave ->
        [ (fun () -> app want Incr (sub want))
        ; (fun () -> app want Decr (sub (flip want)))
        ; (fun () -> app want Nonmono (sub Affine))
        ]
    in
    (pick tc (structural @ curved)) ())
;;

(* Properties *)

let accepted = ref 0
let rejected = ref 0

let agree tc e =
  note tc ("oracle input: " ^ to_oracle e);
  note tc ("ocaml source: " ^ to_ocaml e);
  let lean = oracle_verdict e
  and ocaml = ocaml_verdict e in
  if lean.minimize || lean.maximize then incr accepted else incr rejected;
  require tc ~msg:"type checks: Lean and OCaml disagree" (lean.types = ocaml.types);
  require tc ~msg:"minimize: Lean and OCaml disagree" (lean.minimize = ocaml.minimize);
  require tc ~msg:"maximize: Lean and OCaml disagree" (lean.maximize = ocaml.maximize)
;;

let any_tree_agrees tc = agree tc (any_expr tc (depth tc))

let valid_tree_agrees tc =
  let want = pick tc [ Affine; Convex; Concave ] in
  agree tc (expr_of_curvature tc (depth tc) want)
;;

let report name =
  Printf.printf
    "%s: %d accepted by an objective, %d rejected\n%!"
    name
    !accepted
    !rejected;
  accepted := 0;
  rejected := 0
;;

let () =
  let settings = Hegel.Settings.create ~test_cases:500 () in
  Typecheck.init ~cmi_dirs:[ Sys.argv.(2) ];
  (* Every class the generator asks for has an atom. *)
  List.iter
    (fun shape ->
       List.iter
         (fun mono -> assert (Atoms.of_class shape mono <> []))
         [ Incr; Decr; Nonmono ])
    [ Affine; Convex; Concave ];
  (* Guards against a checker that rejects or accepts everything. *)
  assert (type_checks "let _ = var 3");
  assert (not (type_checks "let _ = var 3 + 1"));
  run_hegel_test ~settings any_tree_agrees;
  report "any tree";
  run_hegel_test ~settings valid_tree_agrees;
  report "valid tree";
  print_endline "bridge: ok"
;;
