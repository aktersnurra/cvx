(* Problem to cone program. Pure: the only state is local to [compile]. *)

open Sparse
open Lin_expr

type t = {
  program : Cone_program.t; (* with every parameter at zero *)
  (* (i, p, c): entry i of the vector, or stored value i of the matrix, gets
     c * p added. *)
  p_params : (int * pref * float) list;
  q_params : (int * pref * float) list;
  a_params : (int * pref * float) list;
  b_params : (int * pref * float) list;
  vars : (Expr.var * int) list; (* user variable, first column *)
  params : Expr.param list;
  duals : (int * (int * int)) list; (* constraint id, first row, rows *)
  owners : int array;
      (* per row, the id of the constraint it came from, atoms included.
         From the objective, [objective_owner] for a row of an atom with a
         domain, which can make a problem infeasible, and [no_owner] for the
         rest, which cannot. *)
}

let objective_owner = 0
let no_owner = -1

exception Unsupported of string

type kind = Zero | Nonneg

type state = {
  offsets : (int, int) Hashtbl.t;
  mutable nvars : int;
  mutable owner : int; (* of the rows being added *)
  (* Blocks of rows with their owner, reversed. *)
  mutable zero : (int * row list) list;
  mutable nzero : int;
  mutable nonneg : (int * row list) list;
  mutable nnonneg : int;
  mutable soc : (int * row list) list;
  mutable psds : (int * (int * row list)) list; (* dimension first *)
  mutable exps : (int * row list) list; (* three rows each *)
  mutable powers : (float * (int * row list)) list;
  mutable p_diag : (int * float * pref option) list; (* column, weight, times *)
  mutable duals : (int * kind * int * int) list;
}

let fresh st dim =
  let offset = st.nvars in
  st.nvars <- offset + dim;
  Lin_expr.of_var ~offset ~dim

let add_zero st row =
  st.zero <- (st.owner, [ row ]) :: st.zero;
  st.nzero <- st.nzero + 1

let add_nonneg st row =
  st.nonneg <- (st.owner, [ row ]) :: st.nonneg;
  st.nnonneg <- st.nnonneg + 1

let builder st : Atom.builder =
  {
    fresh = fresh st;
    nonneg = add_nonneg st;
    soc = (fun rows -> st.soc <- (st.owner, rows) :: st.soc);
    exp = (fun x y z -> st.exps <- (st.owner, [ x; y; z ]) :: st.exps);
    psd =
      (fun n lower ->
        (* The cone is over the lower triangle with the entries off the
           diagonal multiplied by sqrt 2. *)
        let rows = ref [] in
        for j = n - 1 downto 0 do
          for i = n - 1 downto j do
            let r = lower.(Atom.triangle_index n i j) in
            rows := (if i = j then r else scale_row (Float.sqrt 2.0) r) :: !rows
          done
        done;
        st.psds <- (n, (st.owner, !rows)) :: st.psds);
    power =
      (fun alpha x y z ->
        st.powers <- (alpha, (st.owner, [ x; y; z ])) :: st.powers);
  }

let rec lin st (e : Expr.t) : Lin_expr.t =
  match e.node with
  | Var v -> Lin_expr.of_var ~offset:(Hashtbl.find st.offsets v.id) ~dim:v.dim
  | Param p -> Lin_expr.of_param ~id:p.id ~dim:p.dim
  | Const c -> Lin_expr.of_const c
  | Add (a, b) -> Lin_expr.add (lin st a) (lin st b)
  | Neg a -> Lin_expr.neg (lin st a)
  | Scale (k, a) -> Lin_expr.scale k (lin st a)
  | Scale_param (p, a) -> (
      try Array.map (scale_param_row { param = p.id; index = 0 }) (lin st a)
      with Lin_expr.Not_affine msg -> raise (Unsupported msg))
  | Linear (l, a) -> Lin_expr.apply l.rows (lin st a)
  | Concat es -> Array.concat (List.map (lin st) es)
  | Dot_param (p, x) -> (
      try [| Lin_expr.dot_param (lin st p) (lin st x) |]
      with Lin_expr.Not_affine msg -> raise (Unsupported msg))
  | Atom (atom, args) ->
      let args = List.map (lin st) args in
      if st.owner = no_owner && Atom.has_domain atom then begin
        st.owner <- objective_owner;
        let value = Atom.graph (builder st) atom args in
        st.owner <- no_owner;
        value
      end
      else Atom.graph (builder st) atom args

(* weight * |z|^2 in the objective, times the parameter [by] if given: new
   columns y with y = z, and 2 * weight on the diagonal of P at y. This keeps
   P diagonal and the problem a QP. *)
let quadratic st ~weight ~by (z : Lin_expr.t) =
  let y = fresh st (Array.length z) in
  Array.iteri
    (fun i zi ->
      add_zero st (sub_row y.(i) zi);
      match y.(i).vars with
      | [ (col, _) ] -> st.p_diag <- (col, 2.0 *. weight, by) :: st.p_diag
      | _ -> assert false)
    z

(* The objective, scaled by [weight] and by the nonnegative parameter [by] if
   given, as one affine row. Squared terms reachable through sums and
   nonnegative scalings go to P; everything else goes through its graph
   form. *)
let rec objective st ~weight ~by (e : Expr.t) : row =
  match e.node with
  | Add (a, b) ->
      add_row (objective st ~weight ~by a) (objective st ~weight ~by b)
  | Neg a -> objective st ~weight:(-.weight) ~by a
  | Scale (k, a) -> objective st ~weight:(weight *. k) ~by a
  | Scale_param (p, a) when by = None ->
      objective st ~weight ~by:(Some { param = p.id; index = 0 }) a
  | Atom (Sum_squares, [ x ]) when weight >= 0.0 ->
      quadratic st ~weight ~by (lin st x);
      zero_row
  | Atom (Quad_form f, [ x ]) when weight >= 0.0 ->
      quadratic st ~weight ~by (Lin_expr.apply f (lin st x));
      zero_row
  | Atom (Sum_squares_pos, [ x ]) when weight >= 0.0 ->
      quadratic st ~weight ~by (Atom.positive_part (builder st) (lin st x));
      zero_row
  | _ -> (
      let row = scale_row weight (lin st e).(0) in
      match by with
      | None -> row
      | Some p -> (
          try scale_param_row p row
          with Lin_expr.Not_affine msg -> raise (Unsupported msg)))

let constrain st (c : Problem.constr) =
  (match c with Le { id; _ } | Eq { id; _ } -> st.owner <- id | All _ -> ());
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

(* Index into [m.values] of the entry stored at (row, col). *)
let position (m : Csc.t) ~row ~col =
  let rec find k = if m.row_indices.(k) = row then k else find (k + 1) in
  find m.col_pointers.(col)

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
        owner = no_owner;
        zero = [];
        nzero = 0;
        nonneg = [];
        nnonneg = 0;
        soc = [];
        psds = [];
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
      let obj = objective st ~weight ~by:None problem.objective in
      List.iter (constrain st)
        (List.concat_map Problem.flatten problem.constraints);
      obj
    with
    | exception Unsupported msg -> Error msg
    | obj -> (
        let n = st.nvars in
        let soc = List.rev st.soc and exps = List.rev st.exps in
        let powers = List.rev st.powers and psds = List.rev st.psds in
        let blocks =
          List.rev st.zero @ List.rev st.nonneg @ soc @ List.map snd psds @ exps
          @ List.map snd powers
        in
        let rows = List.concat_map snd blocks in
        let owners =
          Array.of_list
            (List.concat_map
               (fun (owner, rows) -> List.map (fun _ -> owner) rows)
               blocks)
        in
        let m = List.length rows in
        let b = Array.make m 0.0 in
        let a_entries = ref [] and a_at = ref [] and b_params = ref [] in
        List.iteri
          (fun i (r : row) ->
            (* The row says s = r(x); in Ax + s = b form, A = -coefficients. *)
            List.iter
              (fun (j, c) -> a_entries := (i, j, -.c) :: !a_entries)
              r.vars;
            List.iter
              (fun (j, p, c) ->
                a_entries := (i, j, 0.0) :: !a_entries;
                a_at := ((i, j), p, -.c) :: !a_at)
              r.pvars;
            b.(i) <- r.const;
            List.iter
              (fun (p, c) -> b_params := (i, p, c) :: !b_params)
              r.pconst)
          rows;
        let q = Array.make n 0.0 in
        List.iter (fun (j, c) -> q.(j) <- q.(j) +. c) obj.vars;
        let p_entries =
          List.map
            (fun (j, w, by) -> (j, j, if by = None then w else 0.0))
            st.p_diag
        in
        let p_at =
          List.filter_map
            (fun (j, w, by) -> Option.map (fun p -> ((j, j), p, w)) by)
            st.p_diag
        in
        let cones : Cone_program.cones =
          {
            zero = st.nzero;
            nonneg = st.nnonneg;
            soc = List.map (fun (_, rows) -> List.length rows) soc;
            psd = List.map fst psds;
            exp = List.length exps;
            power = List.map fst powers;
          }
        in
        match
          Cone_program.create
            ~p:(Csc.of_triplets ~nrows:n ~ncols:n p_entries)
            ~q
            ~a:(Csc.of_triplets ~nrows:m ~ncols:n !a_entries)
            ~b ~cones
        with
        | exception Invalid_argument msg -> Error msg
        | program ->
            let first_row = function Zero -> 0 | Nonneg -> st.nzero in
            let stored matrix =
              List.map (fun ((i, j), p, c) ->
                  (position matrix ~row:i ~col:j, p, c))
            in
            Ok
              {
                program;
                p_params = stored program.p p_at;
                q_params = obj.pvars;
                a_params = stored program.a !a_at;
                b_params = !b_params;
                vars;
                params;
                duals =
                  List.map
                    (fun (id, kind, start, len) ->
                      (id, (first_row kind + start, len)))
                    st.duals;
                owners;
              })

type data = {
  p : Csc.t option; (* None when no parameter sits in the matrix *)
  q : float array;
  a : Csc.t option;
  b : float array;
}

(* The program's data for given parameter values. *)
let data t ~(param : pref -> float) : data =
  let vector base at =
    let v = Array.copy base in
    List.iter (fun (i, p, c) -> v.(i) <- v.(i) +. (c *. param p)) at;
    v
  in
  let matrix (base : Csc.t) at =
    if at = [] then None else Some { base with values = vector base.values at }
  in
  {
    p = matrix t.program.p t.p_params;
    q = vector t.program.q t.q_params;
    a = matrix t.program.a t.a_params;
    b = vector t.program.b t.b_params;
  }
