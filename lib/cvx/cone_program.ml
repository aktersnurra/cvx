open Sparse

type cones = {
  zero : int;
  nonneg : int;
  soc : int list;
  exp : int;
  power : float list;
}

type t = { p : Csc.t; q : float array; a : Csc.t; b : float array; cones : cones }

let no_cones = { zero = 0; nonneg = 0; soc = []; exp = 0; power = [] }

let rows c =
  c.zero + c.nonneg
  + List.fold_left ( + ) 0 c.soc
  + (3 * c.exp)
  + (3 * List.length c.power)

let create ~p ~q ~a ~b ~cones =
  let n = Array.length q and m = Array.length b in
  let fail fmt = Printf.ksprintf invalid_arg ("Cone_program.create: " ^^ fmt) in
  if p.Csc.nrows <> n || p.ncols <> n then
    fail "p is %d x %d, expected %d x %d" p.nrows p.ncols n n;
  if not (Csc.is_upper_triangular p) then fail "p has an entry below the diagonal";
  if a.Csc.nrows <> m || a.ncols <> n then
    fail "a is %d x %d, expected %d x %d" a.nrows a.ncols m n;
  if cones.zero < 0 || cones.nonneg < 0 || cones.exp < 0 then
    fail "negative cone size";
  if List.exists (fun d -> d < 1) cones.soc then
    fail "second-order cone of dimension below 1";
  if List.exists (fun alpha -> not (alpha > 0.0 && alpha < 1.0 || alpha = 1.0)) cones.power
  then fail "power cone exponent outside (0, 1]";
  if rows cones <> m then
    fail "cones cover %d rows, a has %d" (rows cones) m;
  { p; q; a; b; cones }

let num_vars t = Array.length t.q
let num_rows t = Array.length t.b
let is_qp t = t.cones.soc = [] && t.cones.exp = 0 && t.cones.power = []
