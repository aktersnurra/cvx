(* Nonlinear atoms: numerical value, and graph form.

   The graph form of a convex atom f returns an affine expression t together
   with cone constraints that hold iff f(x) <= t. For a concave atom they hold
   iff f(x) >= t. Replacing the atom by t is exact wherever the DCP rules
   allow the atom to appear. *)

type t =
  | Abs
  | Pos
  | Neg_part
  | Norm1
  | Norm2
  | Norm_inf
  | Max
  | Min
  | Sum_squares
  | Quad_form of (int * float) list array  (* rows of F, for x'F'Fx *)
  | Quad_over_lin
  | Sqrt
  | Geo_mean
  | Exp
  | Log
  | Entr
  | Power of float
  | Power_abs of float
  | Sum_squares_pos
  | Log_sum_exp
  | Sum_largest of int

let name = function
  | Abs -> "abs"
  | Pos -> "pos"
  | Neg_part -> "neg_part"
  | Norm1 -> "norm1"
  | Norm2 -> "norm2"
  | Norm_inf -> "norm_inf"
  | Max -> "max"
  | Min -> "min"
  | Sum_squares -> "sum_squares"
  | Quad_form _ -> "quad_form"
  | Quad_over_lin -> "quad_over_lin"
  | Sqrt -> "sqrt"
  | Geo_mean -> "geo_mean"
  | Exp -> "exp"
  | Log -> "log"
  | Entr -> "entr"
  | Power p -> Printf.sprintf "power %g" p
  | Power_abs p -> Printf.sprintf "power_abs %g" p
  | Sum_squares_pos -> "sum_squares_pos"
  | Log_sum_exp -> "log_sum_exp"
  | Sum_largest k -> Printf.sprintf "sum_largest %d" k

let elementwise = function
  | Abs | Pos | Neg_part | Sqrt | Exp | Log | Entr | Power _ | Power_abs _ ->
      true
  | Norm1 | Norm2 | Norm_inf | Max | Min | Sum_squares | Quad_form _
  | Quad_over_lin | Geo_mean | Sum_squares_pos | Log_sum_exp | Sum_largest _ ->
      false

let sum = Array.fold_left ( +. ) 0.0
let sum_sq v = Array.fold_left (fun acc x -> acc +. (x *. x)) 0.0 v

let apply_rows rows v =
  Array.map
    (List.fold_left (fun acc (k, c) -> acc +. (c *. v.(k))) 0.0)
    rows

let eval atom (args : float array list) : float array =
  let one f = match args with [ x ] -> f x | _ -> invalid_arg "Atom.eval" in
  let each f = one (Array.map f) in
  let scalar f = one (fun x -> [| f x |]) in
  match atom with
  | Abs -> each Float.abs
  | Pos -> each (Float.max 0.0)
  | Neg_part -> each (fun x -> Float.max 0.0 (-.x))
  | Sqrt -> each (fun x -> if x < 0.0 then Float.neg_infinity else Float.sqrt x)
  | Exp -> each Float.exp
  | Log -> each (fun x -> if x <= 0.0 then Float.neg_infinity else Float.log x)
  | Entr ->
      each (fun x ->
          if x < 0.0 then Float.neg_infinity
          else if x = 0.0 then 0.0
          else -.x *. Float.log x)
  | Power p -> each (fun x -> if x < 0.0 then Float.infinity else Float.pow x p)
  | Power_abs p -> each (fun x -> Float.pow (Float.abs x) p)
  | Sum_squares_pos -> scalar (fun x -> sum_sq (Array.map (Float.max 0.0) x))
  | Log_sum_exp ->
      scalar (fun x ->
          let top = Array.fold_left Float.max Float.neg_infinity x in
          top +. Float.log (sum (Array.map (fun v -> Float.exp (v -. top)) x)))
  | Sum_largest k ->
      scalar (fun x ->
          let sorted = Array.copy x in
          Array.sort (fun a b -> Float.compare b a) sorted;
          sum (Array.sub sorted 0 k))
  | Norm1 -> scalar (fun x -> sum (Array.map Float.abs x))
  | Norm2 -> scalar (fun x -> Float.sqrt (sum_sq x))
  | Norm_inf -> scalar (Array.fold_left (fun m x -> Float.max m (Float.abs x)) 0.0)
  | Max -> scalar (Array.fold_left Float.max Float.neg_infinity)
  | Min -> scalar (Array.fold_left Float.min Float.infinity)
  | Sum_squares -> scalar sum_sq
  | Quad_form f -> scalar (fun x -> sum_sq (apply_rows f x))
  | Geo_mean ->
      scalar (fun x ->
          if Array.exists (fun v -> v < 0.0) x then Float.neg_infinity
          else
            Float.exp
              (sum (Array.map Float.log x) /. float_of_int (Array.length x)))
  | Quad_over_lin -> (
      match args with
      | [ x; [| y |] ] ->
          [| (if y <= 0.0 then Float.infinity else sum_sq x /. y) |]
      | _ -> invalid_arg "Atom.eval")

(* What a graph form may ask of the canonicalizer. A cone constraint is given
   as the rows that must lie in the cone. *)
type builder = {
  fresh : int -> Lin_expr.t;
  nonneg : Lin_expr.row -> unit;
  soc : Lin_expr.row list -> unit;
  exp : Lin_expr.row -> Lin_expr.row -> Lin_expr.row -> unit;
  power : float -> Lin_expr.row -> Lin_expr.row -> Lin_expr.row -> unit;
}

open Lin_expr

let one = const_row 1.0

(* |x|^2 <= t  iff  ||(2x, t - 1)|| <= t + 1 *)
let sum_squares_le b (x : Lin_expr.t) t =
  b.soc
    (add_row t one
    :: sub_row t one
    :: List.map (scale_row 2.0) (Array.to_list x))

(* c^2 <= a * b with a, b >= 0  iff  ||(2c, a - b)|| <= a + b *)
let square_le_product b c x y =
  b.soc [ add_row x y; scale_row 2.0 c; sub_row x y ]

(* u with u >= x and u >= 0 *)
let positive_part b (x : Lin_expr.t) =
  let u = b.fresh (Array.length x) in
  Array.iteri
    (fun i xi ->
      b.nonneg (sub_row u.(i) xi);
      b.nonneg u.(i))
    x;
  u

let graph b atom (args : Lin_expr.t list) : Lin_expr.t =
  let x = match args with x :: _ -> x | [] -> invalid_arg "Atom.graph" in
  let d = Array.length x in
  let elementwise f =
    let t = b.fresh d in
    Array.iteri (fun i xi -> f xi t.(i)) x;
    t
  in
  let scalar f =
    let t = b.fresh 1 in
    f t.(0);
    t
  in
  match atom with
  | Abs ->
      elementwise (fun x t ->
          b.nonneg (sub_row t x);
          b.nonneg (add_row t x))
  | Pos ->
      elementwise (fun x t ->
          b.nonneg (sub_row t x);
          b.nonneg t)
  | Neg_part ->
      elementwise (fun x t ->
          b.nonneg (add_row t x);
          b.nonneg t)
  | Norm1 ->
      let t = b.fresh d in
      Array.iteri
        (fun i xi ->
          b.nonneg (sub_row t.(i) xi);
          b.nonneg (add_row t.(i) xi))
        x;
      [| sum_rows (Array.to_list t) |]
  | Norm_inf ->
      scalar (fun t ->
          Array.iter
            (fun xi ->
              b.nonneg (sub_row t xi);
              b.nonneg (add_row t xi))
            x)
  | Max -> scalar (fun t -> Array.iter (fun xi -> b.nonneg (sub_row t xi)) x)
  | Min -> scalar (fun t -> Array.iter (fun xi -> b.nonneg (sub_row xi t)) x)
  | Norm2 -> scalar (fun t -> b.soc (t :: Array.to_list x))
  | Sum_squares -> scalar (fun t -> sum_squares_le b x t)
  | Quad_form f -> scalar (fun t -> sum_squares_le b (Lin_expr.apply f x) t)
  | Quad_over_lin -> (
      match args with
      | [ x; [| y |] ] ->
          (* |x|^2 <= t * y, y >= 0 *)
          scalar (fun t ->
              b.soc
                (add_row t y :: sub_row t y
                :: List.map (scale_row 2.0) (Array.to_list x)))
      | _ -> invalid_arg "Atom.graph")
  | Sqrt -> elementwise (fun x t -> square_le_product b t x one)
  | Geo_mean ->
      (* t <= (x_1 ... x_n)^(1/n). Pad with copies of t up to a power of two,
         then halve the list by pairwise geometric means. *)
      scalar (fun t ->
          if d = 1 then b.nonneg (sub_row x.(0) t)
          else
            let rec size m = if m >= d then m else size (2 * m) in
            let padded =
              Array.to_list x @ List.init (size 2 - d) (fun _ -> t)
            in
            let rec pairs = function
              | a :: c :: rest -> (a, c) :: pairs rest
              | _ -> []
            in
            let rec reduce = function
              | [ a; c ] -> square_le_product b t a c
              | rows ->
                  reduce
                    (List.map
                       (fun (a, c) ->
                         let m = (b.fresh 1).(0) in
                         square_le_product b m a c;
                         m)
                       (pairs rows))
            in
            reduce padded)
  | Exp -> elementwise (fun x t -> b.exp x one t)
  | Log -> elementwise (fun x t -> b.exp t one x)
  | Entr -> elementwise (fun x t -> b.exp t x one)
  | Power p ->
      (* x^p <= t, x >= 0  iff  t^(1/p) * 1^(1 - 1/p) >= |x|, x >= 0 *)
      elementwise (fun x t ->
          b.power (1.0 /. p) t one x;
          b.nonneg x)
  | Power_abs p -> elementwise (fun x t -> b.power (1.0 /. p) t one x)
  | Sum_squares_pos -> scalar (fun t -> sum_squares_le b (positive_part b x) t)
  | Log_sum_exp ->
      (* sum_i exp(x_i - t) <= 1 *)
      scalar (fun t ->
          let u = b.fresh d in
          Array.iteri (fun i xi -> b.exp (sub_row xi t) one u.(i)) x;
          b.nonneg (sub_row one (sum_rows (Array.to_list u))))
  | Sum_largest k ->
      (* The sum of the k largest entries is the least value over q of
         k q + sum_i max(x_i - q, 0). *)
      let q = (b.fresh 1).(0) in
      let u = positive_part b (Array.map (fun xi -> sub_row xi q) x) in
      [| add_row (scale_row (float_of_int k) q) (sum_rows (Array.to_list u)) |]
