(** The one form every problem is compiled to:

    {v minimize ½xᵀPx + qᵀx  subject to  Ax + s = b,  s ∈ K v} *)

(** [K] as a product of cones. Rows of [A] come in this order: zero,
    nonnegative, second-order, semidefinite, exponential, power. *)
type cones = {
  zero : int;  (** rows with [s = 0] *)
  nonneg : int;  (** rows with [s ≥ 0] *)
  soc : int list;
      (** dimension of each second-order cone [(t, x)] with [‖x‖₂ ≤ t] *)
  psd : int list;
      (** dimension [n] of each cone of symmetric positive semidefinite
          [n × n] matrices. A matrix takes [n(n+1)/2] rows: its lower
          triangle, column by column, with the entries off the diagonal
          multiplied by [√2]. *)
  exp : int;
      (** number of exponential cones [(x, y, z)] with [y·exp(x/y) ≤ z],
          [y > 0]; three rows each *)
  power : float list;
      (** exponent [α] of each power cone [(x, y, z)] with
          [x^α·y^(1-α) ≥ |z|], [x, y ≥ 0]; three rows each *)
}

type t = private {
  p : Sparse.Csc.t;  (** upper triangle of P *)
  q : float array;
  a : Sparse.Csc.t;
  b : float array;
  cones : cones;
}

val no_cones : cones

val create :
  p:Sparse.Csc.t ->
  q:float array ->
  a:Sparse.Csc.t ->
  b:float array ->
  cones:cones ->
  t
(** @raise Invalid_argument
      if the dimensions disagree, [p] has an entry below the diagonal, or the
      cones do not cover exactly the rows of [a]. *)

val triangle : int -> int
(** [n(n+1)/2], the number of rows a semidefinite cone of dimension [n] takes. *)

val rows : cones -> int
val num_vars : t -> int
val num_rows : t -> int

val is_qp : t -> bool
(** Only zero and nonnegative cones. *)
