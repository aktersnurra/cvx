module Sparse = Sparse
module Psd = Psd
module Cone_program = Cone_program
module Solver = Solver

type yes
type no
type ('cvx, 'ccv) t = Expr.t
type ('cvx, 'ccv) expr = ('cvx, 'ccv) t
type ('cvx, 'ccv) seq = Expr.t array

let fail fmt = Printf.ksprintf invalid_arg ("Cvx." ^^ fmt)
let dim (e : Expr.t) = e.dim
let var = Expr.var
let vec = Expr.const
let const c = Expr.const [| c |]
let param = Expr.param
let affine e = e

let var_seq ?name n dim =
  if n < 1 then fail "var_seq: length %d" n;
  Array.init n (fun i ->
      Expr.var ?name:(Option.map (fun s -> Printf.sprintf "%s[%d]" s i) name) dim)

let get seq i =
  if i < 0 || i >= Array.length seq then
    fail "index %d is outside a family of %d variables" i (Array.length seq);
  seq.(i)

let length = Array.length

module Param = struct
  type binding = Expr.param * float array
end

module Nonneg = struct
  type t = Value of float | Param of Expr.param

  let check v =
    if not (Float.is_finite v && v >= 0.0) then
      fail "nonneg: %g is not a finite nonnegative number" v

  let of_float v =
    check v;
    Value v

  let param name =
    match (Expr.param name 1).node with Param p -> Param p | _ -> assert false

  let bind t v : Param.binding =
    match t with
    | Value _ -> fail "Nonneg.bind: a number is not a parameter"
    | Param p ->
        check v;
        (p, [| v |])
end

let nonneg = Nonneg.of_float
let psd = Psd.of_matrix

type mat = { name : string; ncols : int; rows : (int * float) list array }

let sparse (m : Sparse.Csc.t) =
  let rows = Array.make m.nrows [] in
  for j = m.ncols - 1 downto 0 do
    for k = m.col_pointers.(j + 1) - 1 downto m.col_pointers.(j) do
      let i = m.row_indices.(k) in
      rows.(i) <- (j, m.values.(k)) :: rows.(i)
    done
  done;
  { name = "A"; ncols = m.ncols; rows }

(* Every entry is kept, zeros included, so the pattern of the compiled
   program depends on the shape of the matrix and not on its values. *)
let mat m =
  match Sparse.Csc.of_dense m with
  | exception Invalid_argument msg -> fail "mat: %s" msg
  | csc ->
      {
        name = "A";
        ncols = csc.ncols;
        rows = Array.map (fun row -> List.mapi (fun j v -> (j, v)) (Array.to_list row)) m;
      }

let add = Expr.add
let sub = Expr.sub
let neg = Expr.neg
let scale = Expr.scale
let scale_nonneg (k : Nonneg.t) e =
  match k with Value v -> Expr.scale v e | Param p -> Expr.scale_param p e
let mul m e = Expr.mul_rows ~name:m.name ~ncols:m.ncols m.rows e
let dot = Expr.dot
let dot_param = Expr.dot_param
let sum = Expr.sum
let index = Expr.index
let slice = Expr.slice
let cumsum = Expr.cumsum
let concat = Expr.concat

let sum_for n f =
  if n < 1 then fail "sum_for: %d terms" n;
  let acc = ref (f 0) in
  for i = 1 to n - 1 do
    acc := Expr.add !acc (f i)
  done;
  !acc

let atom a e = Expr.atom a [ e ]
let abs e = atom Abs e
let pos e = atom Pos e
let neg_part e = atom Neg_part e
let norm1 e = atom Norm1 e
let norm2 e = atom Norm2 e
let norm_inf e = atom Norm_inf e
let max e = atom Max e
let min e = atom Min e
let sum_squares e = atom Sum_squares e
let sqrt e = atom Sqrt e
let geo_mean e = atom Geo_mean e
let exp e = atom Exp e
let log e = atom Log e
let entr e = atom Entr e

let quad_form (e : Expr.t) p =
  if Psd.dim p <> e.dim then
    fail "quad_form: a matrix of dimension %d and %s" (Psd.dim p)
      (Expr.describe e);
  atom (Quad_form (Psd.factor p)) e

let quad_over_lin x (y : Expr.t) =
  if y.dim <> 1 then
    fail "quad_over_lin: the denominator %s is not a scalar" (Expr.describe y);
  Expr.atom Quad_over_lin [ x; y ]

let power e p =
  if not (Float.is_finite p && p >= 1.0) then
    fail "power: exponent %g, expected a finite number >= 1" p;
  atom (Power p) e

let power_abs e p =
  if not (Float.is_finite p && p >= 1.0) then
    fail "power_abs: exponent %g, expected a finite number >= 1" p;
  atom (Power_abs p) e

let sum_squares_pos e = atom Sum_squares_pos e
let log_sum_exp e = atom Log_sum_exp e

let sum_largest (e : Expr.t) k =
  if k < 1 || k > e.dim then
    fail "sum_largest: %d entries of %s" k (Expr.describe e);
  atom (Sum_largest k) e

module Constraint = struct
  type t = Problem.constr

  let named name : t -> t = function
    | Le c -> Le { c with name = Some name }
    | Eq c -> Eq { c with name = Some name }
    | All _ -> fail "Constraint.named: a group of constraints has no name"

  let all cs : t = All cs
end

let le lhs rhs : Constraint.t =
  let lhs, rhs = Expr.conform "<=" lhs rhs in
  Le { id = Expr.fresh_id (); name = None; lhs; rhs }

let ge lhs rhs = le rhs lhs

let eq lhs rhs : Constraint.t =
  let lhs, rhs = Expr.conform "==" lhs rhs in
  Eq { id = Expr.fresh_id (); name = None; lhs; rhs }

let for_all n f : Constraint.t = All (List.concat (List.init n f))

let problem sense subject_to (objective : Expr.t) : Problem.t =
  if objective.dim <> 1 then
    fail "the objective %s is not a scalar" (Expr.describe objective);
  { sense; objective; constraints = subject_to }

let minimize ?(subject_to = []) objective = problem Minimize subject_to objective
let maximize ?(subject_to = []) objective = problem Maximize subject_to objective
let pp = Problem.pp

type error =
  | Unsupported of string
  | Missing_parameter of string
  | Invalid_parameter of string
  | Invalid_warm_start of string
  | Infeasible of string list
  | Unbounded
  | Iteration_limit
  | Solver_failed of string

let error_to_string = function
  | Unsupported msg -> "unsupported: " ^ msg
  | Missing_parameter name -> Printf.sprintf "parameter %s has no value" name
  | Invalid_parameter msg -> "invalid parameter: " ^ msg
  | Invalid_warm_start msg -> "invalid warm start: " ^ msg
  | Infeasible [] -> "the problem is infeasible"
  | Infeasible names ->
      "the problem is infeasible; the contradiction is among: "
      ^ String.concat ", " names
  | Unbounded -> "the problem is unbounded"
  | Iteration_limit -> "the solver reached its iteration limit"
  | Solver_failed msg -> "the solver failed: " ^ msg

let bind (e : Expr.t) values : Param.binding =
  match e.node with
  | Param p ->
      if Array.length values <> p.dim then
        fail "bind: parameter %s has dimension %d, got %d values" p.name p.dim
          (Array.length values);
      (p, Array.copy values)
  | _ -> fail "bind: %s is not a parameter" (Expr.describe e)

module Syntax = struct
  let ( + ) = add
  let ( - ) = sub
  let ( ~- ) = neg
  let ( * ) = scale_nonneg
  let ( *. ) = scale
  let ( *@ ) = mul
  let ( <= ) = le
  let ( >= ) = ge
  let ( == ) = eq
  let ( <=. ) e c = le e (const c)
  let ( >=. ) e c = ge e (const c)
  let ( ==. ) e c = eq e (const c)
  let ( .%() ) = get
  let ( := ) = bind
end

let lookup_param (bindings : Param.binding list) (p : Expr.param) =
  List.find_map
    (fun ((q : Expr.param), values) -> if q.id = p.id then Some values else None)
    bindings

let evaluate ?(params = []) e =
  Expr.eval e
    ~var:(fun v ->
      fail "evaluate: the expression contains the variable %s" (Expr.var_name v))
    ~param:(fun p ->
      match lookup_param params p with
      | Some values -> values
      | None -> fail "evaluate: parameter %s has no value" p.name)

module Compiled = struct
  type t =
    | Compiled : {
        problem : Problem.t;
        canon : Canon.t;
        solver : (module Solver.S with type t = 'w);
        work : 'w;
      }
        -> t

  let program (Compiled c) = c.canon.program
  let solver (Compiled { solver = (module S); work; _ }) = S.used work
end

let compile ~solver:((module S) : Solver.t) problem =
  match Canon.compile problem with
  | Error msg -> Error (Unsupported msg)
  | Ok canon -> (
      if not (S.supports canon.program) then
        let c = canon.program.cones in
        let present =
          List.filter_map
            (fun (name, n) -> if n > 0 then Some name else None)
            [
              ("second-order", List.length c.soc);
              ("exponential", c.exp);
              ("power", List.length c.power);
            ]
        in
        Error
          (Unsupported
             (Printf.sprintf
                "%s does not support the %s cone%s this problem needs" S.name
                (String.concat " and " present)
                (if List.length present > 1 then "s" else "")))
      else
        match S.setup canon.program with
        | Error msg -> Error (Solver_failed msg)
        | Ok work ->
            Ok (Compiled.Compiled { problem; canon; solver = (module S); work }))

module Solution = struct
  type t = {
    canon : Canon.t;
    problem : Problem.t;
    raw : Solver.raw;
    params : Param.binding list;
    solver : string;
  }

  let value t e =
    Expr.eval e
      ~var:(fun v ->
        match
          List.find_opt (fun ((u : Expr.var), _) -> u.id = v.id) t.canon.vars
        with
        | Some (_, offset) -> Array.sub t.raw.x offset v.dim
        | None ->
            fail "Solution.value: variable %s is not part of the problem"
              (Expr.var_name v))
      ~param:(fun p ->
        match lookup_param t.params p with
        | Some values -> values
        | None -> fail "Solution.value: parameter %s has no value" p.name)

  let objective t = (value t t.problem.objective).(0)

  let dual t (c : Constraint.t) =
    match c with
    | All _ ->
        fail "Solution.dual: a group of constraints has no single multiplier"
    | Le { id; _ } | Eq { id; _ } -> (
        match List.assoc_opt id t.canon.duals with
        | Some (first, len) -> Array.sub t.raw.y first len
        | None -> fail "Solution.dual: the constraint is not part of the problem")

  let status t = t.raw.status
  let solver t = t.solver
end

(* A multiplier this far below the largest one is taken to be zero. *)
let certificate_tolerance = 1e-6

(* The constraints with a row the certificate uses, in problem order. *)
let conflicting (problem : Problem.t) (canon : Canon.t) certificate =
  let largest = Array.fold_left (fun m v -> Float.max m (Float.abs v)) 0.0 certificate in
  let used = Hashtbl.create 8 in
  Array.iteri
    (fun i v ->
      if Float.abs v > certificate_tolerance *. largest then
        Hashtbl.replace used canon.owners.(i) ())
    certificate;
  List.concat_map Problem.flatten problem.constraints
  |> List.filter_map (fun (c : Problem.constr) ->
         match c with
         | Le { id; name; _ } | Eq { id; name; _ } when Hashtbl.mem used id ->
             Some (Option.value name ~default:(Problem.show_constr c))
         | _ -> None)

module Problem = struct
  type t = Problem.t
end

let ( let* ) = Result.bind

let solve ?warm_start ?(params = []) (Compiled.Compiled c) =
  let (module S) = c.solver in
  let canon = c.canon in
  let* () =
    match List.find_opt (fun p -> lookup_param params p = None) canon.params with
    | Some p -> Error (Missing_parameter p.name)
    | None -> Ok ()
  in
  let* () =
    match
      List.find_opt
        (fun (_, values) -> not (Array.for_all Float.is_finite values))
        params
    with
    | Some ((p : Expr.param), _) ->
        Error (Invalid_parameter (p.name ^ " has a value that is not finite"))
    | None -> Ok ()
  in
  let* () =
    if canon.params = [] then Ok ()
    else
      let by_id = Hashtbl.create 8 in
      List.iter
        (fun ((p : Expr.param), v) -> Hashtbl.replace by_id p.id v)
        params;
      let d =
        Canon.data canon ~param:(fun pref ->
            (Hashtbl.find by_id pref.param).(pref.index))
      in
      S.update c.work ?p:d.p ~q:d.q ?a:d.a ~b:d.b ()
      |> Result.map_error (fun msg -> Solver_failed msg)
  in
  let* warm_start =
    match warm_start with
    | None -> Ok None
    | Some (w : Solution.t) ->
        if
          Array.length w.raw.x = Cone_program.num_vars canon.program
          && Array.length w.raw.y = Cone_program.num_rows canon.program
        then Ok (Some w.raw)
        else
          Error (Invalid_warm_start "the solution is from a different problem")
  in
  match S.solve ?warm_start c.work with
  | Ok raw ->
      Ok
        {
          Solution.canon;
          problem = c.problem;
          raw;
          params;
          solver = S.used c.work;
        }
  | Error (Infeasible certificate) ->
      Error
        (Infeasible
           (Option.fold ~none:[] ~some:(conflicting c.problem canon) certificate))
  | Error Unbounded -> Error Unbounded
  | Error Iteration_limit -> Error Iteration_limit
  | Error (Failed msg) -> Error (Solver_failed msg)
