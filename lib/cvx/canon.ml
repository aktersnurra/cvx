(* Problem to cone program. Pure: the only state is local to [compile]. *)

open Sparse
open Lin_expr

type t = {
  program : Cone_program.t;  (* with every parameter at zero *)
  q_params : (int * pref * float) list;  (* q.(i) += c * p *)
  b_params : (int * pref * float) list;  (* b.(i) += c * p *)
  vars : (Expr.var * int) list;  (* user variable, first column *)
  params : Expr.param list;
  duals : (int * (int * int)) list;  (* constraint id, first row, rows *)
}

exception Unsupported of string

type kind = Zero | Nonneg

type state = {
  offsets : (int, int) Hashtbl.t;
  mutable nvars : int;
  mutable zero : row list;  (* reversed *)
  mutable nzero : int;
  mutable nonneg : row list;  (* reversed *)
  mutable nnonneg : int;
  mutable soc : row list list;  (* reversed *)
  mutable exps : row list list;  (* reversed, three rows each *)
  mutable powers : (float * row list) list;  (* reversed *)
  mutable p_diag : (int * float) list;
  mutable duals : (int * kind * int * int) list;
}

let fresh st dim =
  let offset = st.nvars in
  st.nvars <- offset + dim;
  Lin_expr.of_var ~offset ~dim

let add_zero st row =
  st.zero <- row :: st.zero;
  st.nzero <- st.nzero + 1

let add_nonneg st row =
  st.nonneg <- row :: st.nonneg;
  st.nnonneg <- st.nnonneg + 1

let builder st : Atom.builder =
  {
    fresh = fresh st;
    nonneg = add_nonneg st;
    soc = (fun rows -> st.soc <- rows :: st.soc);
    exp = (fun x y z -> st.exps <- [ x; y; z ] :: st.exps);
    power = (fun alpha x y z -> st.powers <- (alpha, [ x; y; z ]) :: st.powers);
  }

let rec lin st (e : Expr.t) : Lin_expr.t =
  match e.node with
  | Var v -> Lin_expr.of_var ~offset:(Hashtbl.find st.offsets v.id) ~dim:v.dim
  | Param p -> Lin_expr.of_param ~id:p.id ~dim:p.dim
  | Const c -> Lin_expr.of_const c
  | Add (a, b) -> Lin_expr.add (lin st a) (lin st b)
  | Neg a -> Lin_expr.neg (lin st a)
  | Scale (k, a) -> Lin_expr.scale k (lin st a)
  | Linear (l, a) -> Lin_expr.apply l.rows (lin st a)
  | Concat es -> Array.concat (List.map (lin st) es)
  | Dot_param (p, x) -> (
      try [| Lin_expr.dot_param (lin st p) (lin st x) |]
      with Lin_expr.Not_affine msg -> raise (Unsupported msg))
  | Atom (atom, args) -> Atom.graph (builder st) atom (List.map (lin st) args)

(* weight * |z|^2 in the objective: new columns y with y = z, and 2 * weight
   on the diagonal of P at y. This keeps P diagonal and the problem a QP. *)
let quadratic st ~weight (z : Lin_expr.t) =
  let y = fresh st (Array.length z) in
  Array.iteri
    (fun i zi ->
      add_zero st (sub_row y.(i) zi);
      match y.(i).vars with
      | [ (col, _) ] -> st.p_diag <- (col, 2.0 *. weight) :: st.p_diag
      | _ -> assert false)
    z

(* The objective, scaled by [weight], as one affine row. Squared terms
   reachable through sums and positive scalings go to P; everything else goes
   through its graph form. *)
let rec objective st ~weight (e : Expr.t) : row =
  match e.node with
  | Add (a, b) -> add_row (objective st ~weight a) (objective st ~weight b)
  | Neg a -> objective st ~weight:(-.weight) a
  | Scale (k, a) -> objective st ~weight:(weight *. k) a
  | Atom (Sum_squares, [ x ]) when weight > 0.0 ->
      quadratic st ~weight (lin st x);
      zero_row
  | Atom (Quad_form f, [ x ]) when weight > 0.0 ->
      quadratic st ~weight (Lin_expr.apply f (lin st x));
      zero_row
  | Atom (Sum_squares_pos, [ x ]) when weight > 0.0 ->
      quadratic st ~weight (Atom.positive_part (builder st) (lin st x));
      zero_row
  | _ -> scale_row weight (lin st e).(0)

let constrain st (c : Problem.constr) =
  match c with
  | Le { id; lhs; rhs; _ } ->
      let rows = Lin_expr.add (lin st rhs) (Lin_expr.neg (lin st lhs)) in
      st.duals <- (id, Nonneg, st.nnonneg, Array.length rows) :: st.duals;
      Array.iter (add_nonneg st) rows
  | Eq { id; lhs; rhs; _ } ->
      let rows = Lin_expr.add (lin st rhs) (Lin_expr.neg (lin st lhs)) in
      st.duals <- (id, Zero, st.nzero, Array.length rows) :: st.duals;
      Array.iter (add_zero st) rows
  | All _ -> assert false

let compile (problem : Problem.t) : (t, string) result =
  if problem.objective.dim <> 1 then
    Error
      (Printf.sprintf "the objective %s is not a scalar"
         (Expr.describe problem.objective))
  else
    let vars, params = Expr.collect (Problem.exprs problem) in
    let st =
      {
        offsets = Hashtbl.create 16;
        nvars = 0;
        zero = [];
        nzero = 0;
        nonneg = [];
        nnonneg = 0;
        soc = [];
        exps = [];
        powers = [];
        p_diag = [];
        duals = [];
      }
    in
    let vars =
      List.map
        (fun (v : Expr.var) ->
          let offset = st.nvars in
          Hashtbl.add st.offsets v.id offset;
          st.nvars <- offset + v.dim;
          (v, offset))
        vars
    in
    match
      let weight =
        match problem.sense with Minimize -> 1.0 | Maximize -> -1.0
      in
      let obj = objective st ~weight problem.objective in
      List.iter (constrain st) (List.concat_map Problem.flatten problem.constraints);
      obj
    with
    | exception Unsupported msg -> Error msg
    | obj -> (
        let n = st.nvars in
        let soc = List.rev st.soc and exps = List.rev st.exps in
        let powers = List.rev st.powers in
        let rows =
          List.rev st.zero @ List.rev st.nonneg @ List.concat soc
          @ List.concat exps
          @ List.concat_map snd powers
        in
        let m = List.length rows in
        let b = Array.make m 0.0 in
        let a_entries = ref [] and b_params = ref [] in
        let in_constraint = ref false in
        List.iteri
          (fun i (r : row) ->
            if r.pvars <> [] then in_constraint := true;
            (* The row says s = r(x); in Ax + s = b form, A = -coefficients. *)
            List.iter (fun (j, c) -> a_entries := (i, j, -.c) :: !a_entries) r.vars;
            b.(i) <- r.const;
            List.iter (fun (p, c) -> b_params := (i, p, c) :: !b_params) r.pconst)
          rows;
        if !in_constraint then
          Error
            "a parameter multiplies a variable inside a constraint or an \
             atom; parameters may multiply variables only in linear terms of \
             the objective"
        else
          let q = Array.make n 0.0 in
          List.iter (fun (j, c) -> q.(j) <- q.(j) +. c) obj.vars;
          let cones : Cone_program.cones =
            {
              zero = st.nzero;
              nonneg = st.nnonneg;
              soc = List.map List.length soc;
              exp = List.length exps;
              power = List.map fst powers;
            }
          in
          match
            Cone_program.create
              ~p:(Csc.of_triplets ~nrows:n ~ncols:n
                    (List.map (fun (j, w) -> (j, j, w)) st.p_diag))
              ~q
              ~a:(Csc.of_triplets ~nrows:m ~ncols:n !a_entries)
              ~b ~cones
          with
          | exception Invalid_argument msg -> Error msg
          | program ->
              let first_row = function
                | Zero -> 0
                | Nonneg -> st.nzero
              in
              Ok
                {
                  program;
                  q_params = obj.pvars;
                  b_params = !b_params;
                  vars;
                  params;
                  duals =
                    List.map
                      (fun (id, kind, start, len) ->
                        (id, (first_row kind + start, len)))
                      st.duals;
                })

(* q and b for given parameter values. *)
let vectors t ~(param : pref -> float) =
  let q = Array.copy t.program.q and b = Array.copy t.program.b in
  List.iter (fun (i, p, c) -> q.(i) <- q.(i) +. (c *. param p)) t.q_params;
  List.iter (fun (i, p, c) -> b.(i) <- b.(i) +. (c *. param p)) t.b_params;
  (q, b)
