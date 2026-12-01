(* The untyped expression tree. Every expression is a vector; a scalar has
   dimension 1. Curvature is not recorded here: the typed surface in cvx.mli
   only lets valid trees be built. *)

type var =
  { id : int
  ; dim : int
  ; name : string option
  }

type param =
  { id : int
  ; dim : int
  ; name : string
  }

type t =
  { dim : int
  ; node : node
  }

and node =
  | Var of var
  | Param of param
  | Const of float array
  | Add of t * t
  | Neg of t
  | Scale of float * t
  | Scale_param of param * t (* a scalar parameter, nonnegative *)
  | Linear of linear * t
  | Concat of t list
  | Dot_param of t * t
  | Atom of Atom.t * t list

(* Row i of the result is sum_k m_ik * arg_k. [show] renders the application
   given the rendered argument. *)
and linear =
  { rows : (int * float) list array
  ; show : string -> string
  ; running : bool
    (* [rows] are the running sums: row i is entries 0 to i. Said so that
          they can be formed one from the last, and not each from scratch. *)
  }

(* Ids only need to be distinct. *)
let counter = ref 0

let fresh_id () =
  incr counter;
  !counter
;;

let fail fmt = Printf.ksprintf invalid_arg ("Cvx." ^^ fmt)

let var ?name dim =
  if dim < 1 then fail "var: dimension %d" dim;
  { dim; node = Var { id = fresh_id (); dim; name } }
;;

let param name dim =
  if dim < 1 then fail "param %s: dimension %d" name dim;
  { dim; node = Param { id = fresh_id (); dim; name } }
;;

let check_finite what v =
  if not (Float.is_finite v) then fail "%s: %f is not finite" what v
;;

let const values =
  if Array.length values = 0 then fail "vec: empty";
  Array.iter (check_finite "vec") values;
  { dim = Array.length values; node = Const (Array.copy values) }
;;

(* Printing *)

let var_name (v : var) =
  match v.name with
  | Some n -> n
  | None -> Printf.sprintf "x%d" v.id
;;

let show_float f =
  if Float.is_integer f && Float.abs f < 1e15
  then Printf.sprintf "%.0f" f
  else Printf.sprintf "%g" f
;;

let rec show e =
  match e.node with
  | Var v -> var_name v
  | Param p -> p.name
  | Const [| c |] -> show_float c
  | Const c ->
    let shown = Array.to_list (Array.map show_float c) in
    if List.length shown <= 4
    then "[" ^ String.concat "; " shown ^ "]"
    else
      Printf.sprintf
        "[%s; ...; %s]"
        (List.hd shown)
        (List.nth shown (List.length shown - 1))
  | Add (a, { node = Neg b; _ }) -> Printf.sprintf "%s - %s" (show a) (show_atomic b)
  | Add (a, b) -> Printf.sprintf "%s + %s" (show a) (show b)
  | Neg a -> "-" ^ show_atomic a
  | Scale (k, a) -> Printf.sprintf "%s %s" (show_float k) (show_atomic a)
  | Scale_param (p, a) -> Printf.sprintf "%s %s" p.name (show_atomic a)
  | Linear (l, a) -> l.show (show a)
  | Concat es -> "[" ^ String.concat "; " (List.map show es) ^ "]"
  | Dot_param (p, x) -> Printf.sprintf "%s'%s" (show_atomic p) (show_atomic x)
  | Atom (atom, args) ->
    Printf.sprintf "%s(%s)" (Atom.name atom) (String.concat ", " (List.map show args))

and show_atomic e =
  match e.node with
  | Add _ | Neg _ | Scale _ | Scale_param _ -> "(" ^ show e ^ ")"
  | _ -> show e
;;

let describe e =
  match e.node with
  | Var _ | Param _ -> Printf.sprintf "%s (dimension %d)" (show e) e.dim
  | _ -> Printf.sprintf "`%s` (dimension %d)" (show e) e.dim
;;

(* Affine constructors *)

let linear ?(running = false) ~show rows e =
  { dim = Array.length rows; node = Linear ({ rows; show; running }, e) }
;;

let broadcast e dim =
  if e.dim = dim
  then e
  else if e.dim = 1
  then (
    match e.node with
    | Const [| c |] -> { dim; node = Const (Array.make dim c) }
    | _ -> linear ~show:Fun.id (Array.make dim [ 0, 1.0 ]) e)
  else assert false
;;

(* Two operands agree if their dimensions are equal or one is a scalar. *)
let conform op a b =
  if a.dim = b.dim
  then a, b
  else if a.dim = 1
  then broadcast a b.dim, b
  else if b.dim = 1
  then a, broadcast b a.dim
  else fail "%s: dimensions differ: %s and %s" op (describe a) (describe b)
;;

let neg e = { dim = e.dim; node = Neg e }

let add a b =
  let a, b = conform "+" a b in
  { dim = a.dim; node = Add (a, b) }
;;

let sub a b =
  let a, b = conform "-" a b in
  { dim = a.dim; node = Add (a, neg b) }
;;

let scale k e =
  check_finite "scale" k;
  { dim = e.dim; node = Scale (k, e) }
;;

let scale_param p e = { dim = e.dim; node = Scale_param (p, e) }

let sum e =
  if e.dim = 1
  then e
  else linear ~show:(Printf.sprintf "sum(%s)") [| List.init e.dim (fun k -> k, 1.0) |] e
;;

let index e i =
  if i < 0 || i >= e.dim then fail "index: %d is outside %s" i (describe e);
  linear ~show:(fun s -> Printf.sprintf "%s[%d]" s i) [| [ i, 1.0 ] |] e
;;

let slice e ~pos ~len =
  if pos < 0 || len < 1 || pos + len > e.dim
  then fail "slice: [%d, %d) is outside %s" pos (pos + len) (describe e);
  linear
    ~show:(fun s -> Printf.sprintf "%s[%d:%d]" s pos (pos + len))
    (Array.init len (fun i -> [ pos + i, 1.0 ]))
    e
;;

let cumsum e =
  linear
    ~running:true
    ~show:(Printf.sprintf "cumsum(%s)")
    (Array.init e.dim (fun i -> List.init (i + 1) (fun k -> k, 1.0)))
    e
;;

let dot coeffs e =
  if Array.length coeffs <> e.dim
  then fail "dot: a vector of dimension %d and %s" (Array.length coeffs) (describe e);
  Array.iter (check_finite "dot") coeffs;
  linear ~show:(Printf.sprintf "c'(%s)") [| List.init e.dim (fun k -> k, coeffs.(k)) |] e
;;

let mul_rows ~name ~ncols rows e =
  if ncols <> e.dim then fail "*@: a matrix with %d columns and %s" ncols (describe e);
  linear ~show:(fun s -> Printf.sprintf "%s (%s)" name s) rows e
;;

let concat es =
  if es = [] then fail "concat: empty list";
  { dim = List.fold_left (fun acc e -> acc + e.dim) 0 es; node = Concat es }
;;

let rec has_var e =
  match e.node with
  | Var _ -> true
  | Param _ | Const _ -> false
  | Neg a | Scale (_, a) | Scale_param (_, a) | Linear (_, a) -> has_var a
  | Add (a, b) | Dot_param (a, b) -> has_var a || has_var b
  | Concat es | Atom (_, es) -> List.exists has_var es
;;

let dot_param p x =
  if p.dim <> x.dim
  then fail "dot_param: dimensions differ: %s and %s" (describe p) (describe x);
  if has_var p
  then fail "dot_param: the first argument, %s, contains a variable" (describe p);
  { dim = 1; node = Dot_param (p, x) }
;;

let atom a args =
  let dim =
    match args with
    | x :: _ when Atom.elementwise a -> x.dim
    | _ -> 1
  in
  { dim; node = Atom (a, args) }
;;

(* Numerical value, given values for the variables and parameters. *)
let rec eval ~var ~param e : float array =
  let go = eval ~var ~param in
  match e.node with
  | Var v -> var v
  | Param p -> param p
  | Const c -> c
  | Add (a, b) -> Array.map2 ( +. ) (go a) (go b)
  | Neg a -> Array.map Float.neg (go a)
  | Scale (k, a) -> Array.map (fun x -> k *. x) (go a)
  | Scale_param (p, a) ->
    let k = (param p).(0) in
    Array.map (fun x -> k *. x) (go a)
  | Linear (l, a) -> Atom.apply_rows l.rows (go a)
  | Concat es -> Array.concat (List.map go es)
  | Dot_param (p, x) ->
    let p = go p
    and x = go x in
    let acc = ref 0.0 in
    Array.iteri (fun k pk -> acc := !acc +. (pk *. x.(k))) p;
    [| !acc |]
  | Atom (atom, args) -> Atom.eval atom (List.map go args)
;;

(* Every variable and parameter, each once, in first-occurrence order. *)
let collect es =
  let vars = ref []
  and params = ref [] in
  let seen = Hashtbl.create 16 in
  let once id f =
    if not (Hashtbl.mem seen id)
    then (
      Hashtbl.add seen id ();
      f ())
  in
  let rec go e =
    match e.node with
    | Var v -> once v.id (fun () -> vars := v :: !vars)
    | Param p -> once p.id (fun () -> params := p :: !params)
    | Const _ -> ()
    | Neg a | Scale (_, a) | Linear (_, a) -> go a
    | Scale_param (p, a) ->
      once p.id (fun () -> params := p :: !params);
      go a
    | Add (a, b) | Dot_param (a, b) ->
      go a;
      go b
    | Concat es | Atom (_, es) -> List.iter go es
  in
  List.iter go es;
  List.rev !vars, List.rev !params
;;
