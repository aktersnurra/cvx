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
  | Quad_form of (int * float) list array (* rows of F, for x'F'Fx *)
  | Quad_over_lin
  | Sqrt
  | Geo_mean
  | Exp
  | Log
  | Entr
  | Rel_entr
  | Power of float
  | Power_abs of float
  | Power_pos of float
  | Inv_power of float
  | Sum_squares_pos
  | Log_sum_exp
  | Sum_largest of int
  (* On the lower triangle of a symmetric n x n matrix, column by column. *)
  | Lambda_max of int
  | Log_det of int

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
  | Rel_entr -> "rel_entr"
  | Power p -> Printf.sprintf "power %g" p
  | Power_abs p -> Printf.sprintf "power_abs %g" p
  | Power_pos p -> Printf.sprintf "power_pos %g" p
  | Inv_power p -> Printf.sprintf "inv_power %g" p
  | Sum_squares_pos -> "sum_squares_pos"
  | Log_sum_exp -> "log_sum_exp"
  | Sum_largest k -> Printf.sprintf "sum_largest %d" k
  | Lambda_max _ -> "lambda_max"
  | Log_det _ -> "log_det"

let elementwise = function
  | Abs | Pos | Neg_part | Sqrt | Exp | Log | Entr | Rel_entr | Power _
  | Power_abs _ | Power_pos _ | Inv_power _ ->
      true
  | Norm1 | Norm2 | Norm_inf | Max | Min | Sum_squares | Quad_form _
  | Quad_over_lin | Geo_mean | Sum_squares_pos | Log_sum_exp | Sum_largest _
  | Lambda_max _ | Log_det _ ->
      false

(* Position of entry (i, j), i >= j, in the lower triangle of an n x n
   matrix stored column by column. *)
let triangle_index n i j = (j * n) - (j * (j - 1) / 2) + (i - j)

let symmetric_of_triangle n (v : float array) =
  Array.init n (fun i ->
      Array.init n (fun j -> v.(triangle_index n (Int.max i j) (Int.min i j))))

(* Largest eigenvalue of a symmetric matrix, by Jacobi rotations. *)
let largest_eigenvalue (m : float array array) =
  let n = Array.length m in
  let a = Array.map Array.copy m in
  let off () =
    let acc = ref 0.0 in
    for i = 0 to n - 1 do
      for j = 0 to i - 1 do
        acc := !acc +. (a.(i).(j) *. a.(i).(j))
      done
    done;
    !acc
  in
  let scale =
    Array.fold_left (Array.fold_left (fun s v -> s +. (v *. v))) 0.0 a
  in
  let sweeps = ref 0 in
  while off () > 1e-30 *. scale && !sweeps < 100 do
    incr sweeps;
    for p = 0 to n - 2 do
      for q = p + 1 to n - 1 do
        if a.(p).(q) <> 0.0 then begin
          let theta = (a.(q).(q) -. a.(p).(p)) /. (2.0 *. a.(p).(q)) in
          let t =
            (if theta >= 0.0 then 1.0 else -1.0)
            /. (Float.abs theta +. Float.sqrt ((theta *. theta) +. 1.0))
          in
          let c = 1.0 /. Float.sqrt ((t *. t) +. 1.0) in
          let s = t *. c in
          for k = 0 to n - 1 do
            let akp = a.(k).(p) and akq = a.(k).(q) in
            a.(k).(p) <- (c *. akp) -. (s *. akq);
            a.(k).(q) <- (s *. akp) +. (c *. akq)
          done;
          for k = 0 to n - 1 do
            let apk = a.(p).(k) and aqk = a.(q).(k) in
            a.(p).(k) <- (c *. apk) -. (s *. aqk);
            a.(q).(k) <- (s *. apk) +. (c *. aqk)
          done
        end
      done
    done
  done;
  let top = ref Float.neg_infinity in
  for i = 0 to n - 1 do
    top := Float.max !top a.(i).(i)
  done;
  !top

(* log det of a symmetric matrix by Cholesky; -infinity unless it is positive
   definite. *)
let log_determinant (m : float array array) =
  let n = Array.length m in
  let l = Array.make_matrix n n 0.0 in
  let rec column j acc =
    if j = n then acc
    else
      let d = ref m.(j).(j) in
      for k = 0 to j - 1 do
        d := !d -. (l.(j).(k) *. l.(j).(k))
      done;
      if not (!d > 0.0) then Float.neg_infinity
      else begin
        l.(j).(j) <- Float.sqrt !d;
        for i = j + 1 to n - 1 do
          let v = ref m.(i).(j) in
          for k = 0 to j - 1 do
            v := !v -. (l.(i).(k) *. l.(j).(k))
          done;
          l.(i).(j) <- !v /. l.(j).(j)
        done;
        column (j + 1) (acc +. Float.log !d)
      end
  in
  column 0 0.0

let sum = Array.fold_left ( +. ) 0.0
let sum_sq v = Array.fold_left (fun acc x -> acc +. (x *. x)) 0.0 v

let apply_rows rows v =
  Array.map (List.fold_left (fun acc (k, c) -> acc +. (c *. v.(k))) 0.0) rows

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
  | Power_pos p -> each (fun x -> Float.pow (Float.max 0.0 x) p)
  | Inv_power p ->
      each (fun x -> if x > 0.0 then Float.pow x (-.p) else Float.infinity)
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
  | Norm_inf ->
      scalar (Array.fold_left (fun m x -> Float.max m (Float.abs x)) 0.0)
  | Max -> scalar (Array.fold_left Float.max Float.neg_infinity)
  | Min -> scalar (Array.fold_left Float.min Float.infinity)
  | Sum_squares -> scalar sum_sq
  | Quad_form f -> scalar (fun x -> sum_sq (apply_rows f x))
  | Lambda_max n ->
      scalar (fun x -> largest_eigenvalue (symmetric_of_triangle n x))
  | Log_det n -> scalar (fun x -> log_determinant (symmetric_of_triangle n x))
  | Geo_mean ->
      scalar (fun x ->
          if Array.exists (fun v -> v < 0.0) x then Float.neg_infinity
          else
            Float.exp
              (sum (Array.map Float.log x) /. float_of_int (Array.length x)))
  | Quad_over_lin -> (
      match args with
      | [ x; [| y |] ] ->
          let top = sum_sq x in
          [|
            (if y > 0.0 then top /. y
             else if y = 0.0 && top = 0.0 then 0.0
             else Float.infinity);
          |]
      | _ -> invalid_arg "Atom.eval")
  | Rel_entr -> (
      match args with
      | [ x; y ] ->
          Array.map2
            (fun x y ->
              if x < 0.0 || y < 0.0 then Float.infinity
              else if x = 0.0 then 0.0
              else if y = 0.0 then Float.infinity
              else x *. Float.log (x /. y))
            x y
      | _ -> invalid_arg "Atom.eval")

(* What a graph form may ask of the canonicalizer. A cone constraint is given
   as the rows that must lie in the cone. *)
type builder = {
  fresh : int -> Lin_expr.t;
  nonneg : Lin_expr.row -> unit;
  soc : Lin_expr.row list -> unit;
  exp : Lin_expr.row -> Lin_expr.row -> Lin_expr.row -> unit;
  power : float -> Lin_expr.row -> Lin_expr.row -> Lin_expr.row -> unit;
  psd : int -> Lin_expr.row array -> unit;
      (* dimension, and the lower triangle column by column *)
}

open Lin_expr

let one = const_row 1.0

(* |x|^2 <= t  iff  ||(2x, t - 1)|| <= t + 1 *)
let sum_squares_le b (x : Lin_expr.t) t =
  b.soc
    (add_row t one :: sub_row t one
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

(* Whether the atom is only defined on part of the space, so that its graph
   form restricts its argument and not just its value. *)
let has_domain = function
  | Quad_over_lin | Sqrt | Geo_mean | Log | Entr | Rel_entr | Power _
  | Inv_power _ | Log_det _ ->
      true
  | Abs | Pos | Neg_part | Norm1 | Norm2 | Norm_inf | Max | Min | Sum_squares
  | Quad_form _ | Exp | Power_abs _ | Power_pos _ | Sum_squares_pos
  | Log_sum_exp | Sum_largest _ | Lambda_max _ ->
      false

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
  | Rel_entr -> (
      match args with
      | [ x; y ] ->
          (* x log (x / y) <= t  iff  x exp (-t / x) <= y *)
          let t = b.fresh d in
          Array.iteri (fun i xi -> b.exp (neg_row t.(i)) xi y.(i)) x;
          t
      | _ -> invalid_arg "Atom.graph")
  | Power p ->
      (* x^p <= t, x >= 0  iff  t^(1/p) * 1^(1 - 1/p) >= |x|, x >= 0 *)
      elementwise (fun x t ->
          b.power (1.0 /. p) t one x;
          b.nonneg x)
  | Power_abs p -> elementwise (fun x t -> b.power (1.0 /. p) t one x)
  | Inv_power p ->
      (* x^-p <= t, x > 0  iff  x^(p/(1+p)) * t^(1/(1+p)) >= 1 *)
      elementwise (fun x t -> b.power (p /. (1.0 +. p)) x t one)
  | Power_pos p ->
      (* u^p <= t for some u >= max(x, 0) *)
      let u = positive_part b x in
      let t = b.fresh d in
      Array.iteri (fun i ui -> b.power (1.0 /. p) t.(i) one ui) u;
      t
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
  | Lambda_max n ->
      (* t I - X is positive semidefinite *)
      scalar (fun t ->
          let m = Array.map neg_row x in
          for i = 0 to n - 1 do
            let k = triangle_index n i i in
            m.(k) <- add_row t m.(k)
          done;
          b.psd n m)
  | Log_det n ->
      (* With Z lower triangular and D its diagonal, [[X, Z], [Z', D]] is
         positive semidefinite iff X - Z D^-1 Z' is, and det (Z D^-1 Z') is
         the product of the diagonal of Z. So log det X >= sum_k log Z_kk,
         with equality at Z = L diag(L) for the Cholesky factor L of X. *)
      let z = b.fresh (Array.length x) in
      let m = Array.make (2 * n * ((2 * n) + 1) / 2) zero_row in
      for j = 0 to n - 1 do
        for i = j to n - 1 do
          m.(triangle_index (2 * n) i j) <- x.(triangle_index n i j)
        done
      done;
      for k = 0 to n - 1 do
        for j = k to n - 1 do
          (* Z'_(k, j) = Z_(j, k) sits at row n + k, column j. *)
          m.(triangle_index (2 * n) (n + k) j) <- z.(triangle_index n j k)
        done;
        m.(triangle_index (2 * n) (n + k) (n + k)) <- z.(triangle_index n k k)
      done;
      b.psd (2 * n) m;
      let u = b.fresh n in
      for k = 0 to n - 1 do
        b.exp u.(k) one z.(triangle_index n k k)
      done;
      [| sum_rows (Array.to_list u) |]
