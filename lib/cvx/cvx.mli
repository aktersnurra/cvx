(** Convex optimization in which the convexity of the objective and of every
    constraint is checked by the type checker.

    {[
    let lasso a b lam =
      let open Cvx in
      let open Syntax in
      let x = var ~name:"x" 10 in
      minimize
        (sum_squares ((mat a *@ x) - vec b) + (nonneg lam * norm1 x))
        ~subject_to:[ sum x ==. 1.; x >=. 0. ]
    ]} *)

module Sparse = Sparse
module Psd = Psd
module Cone_program = Cone_program
module Solver = Solver

(** {1 Expressions} *)

type yes
type no

(** An expression: a vector of some dimension, where a scalar has dimension 1.

    The two parameters record curvature. ['cvx] is [yes] when the expression may
    be used where a convex one is required, ['ccv] likewise for concave. An
    affine expression leaves both open. A curvature mistake is a type error:
    [no] where [yes] was expected. *)
type (+'cvx, +'ccv) t

(** The same type, for use where [t] names something else. *)
type (+'cvx, +'ccv) expr = ('cvx, 'ccv) t

val dim : (_, _) t -> int

(** A new variable of the given dimension. *)
val var : ?name:string -> int -> (_, _) t

val vec : float array -> (_, _) t
val const : float -> (_, _) t

(** A named placeholder of the given dimension. Its value is given at {!solve},
    so a compiled problem can be solved again with new data. *)
val param : string -> int -> (_, _) t

(** Restores the open type of an affine expression. A function parameter or
    array element has one fixed type, so an affine argument used both as the
    input of an atom and in a sum with a curved term needs this. *)
val affine : (yes, yes) t -> (_, _) t

(** {2 Families of variables} *)

(** An indexed family of variables, for horizons and scenarios. Its elements
    keep the open affine type, unlike the elements of an array. *)
type (+'cvx, +'ccv) seq

(** [var_seq n dim] is [n] variables of dimension [dim]. *)
val var_seq : ?name:string -> int -> int -> (_, _) seq

val get : ('x, 'v) seq -> int -> ('x, 'v) t
val length : (_, _) seq -> int

(** {2 Validated constants} *)

module Param : sig
  (** A parameter with its value for one solve. *)
  type binding
end

(** A nonnegative factor: a number, or a parameter whose value is supplied at
    solve time. Scaling by one keeps the curvature of what it scales. *)
module Nonneg : sig
  type t

  (** @raise Invalid_argument if the value is negative or not finite. *)
  val of_float : float -> t

  (** A scalar parameter that only takes nonnegative values. *)
  val param : string -> t

  (** @raise Invalid_argument
        if the factor is not a parameter, or the value is negative or not
        finite. *)
  val bind : t -> float -> Param.binding
end

(** {!Nonneg.of_float}. *)
val nonneg : float -> Nonneg.t

(** {!Psd.of_matrix}. *)
val psd : float array array -> Psd.t

type mat

(** A dense matrix. Every entry is kept, zeros included, so two matrices of the
    same shape give compiled programs with the same sparsity pattern.

    @raise Invalid_argument on an empty, ragged or non-finite matrix. *)
val mat : float array array -> mat

(** Keeps exactly the stored entries. *)
val sparse : Sparse.Csc.t -> mat

(** {2 Arithmetic}

    Operands of [add] and [sub] must have the same dimension, or one of them is
    a scalar and is broadcast. Any other mismatch raises [Invalid_argument]
    naming both operands. *)

val add : ('x, 'v) t -> ('x, 'v) t -> ('x, 'v) t
val sub : ('x, 'v) t -> ('v, 'x) t -> ('x, 'v) t
val neg : ('x, 'v) t -> ('v, 'x) t

(** Any finite factor, affine expressions only. *)
val scale : float -> (yes, yes) t -> (_, _) t

val scale_nonneg : Nonneg.t -> ('x, 'v) t -> ('x, 'v) t
val mul : mat -> (yes, yes) t -> (_, _) t
val dot : float array -> (yes, yes) t -> (_, _) t

(** [dot_param p x] is [pᵀx] where [p] is built from parameters and constants
    only.

    @raise Invalid_argument if [p] contains a variable. *)
val dot_param : (yes, yes) t -> (yes, yes) t -> (_, _) t

val sum : ('x, 'v) t -> ('x, 'v) t
val index : ('x, 'v) t -> int -> ('x, 'v) t
val slice : ('x, 'v) t -> pos:int -> len:int -> ('x, 'v) t
val cumsum : ('x, 'v) t -> ('x, 'v) t
val concat : ('x, 'v) t list -> ('x, 'v) t

(** [sum_for n f] is [f 0 + ... + f (n-1)]. *)
val sum_for : int -> (int -> ('x, 'v) t) -> ('x, 'v) t

(** {2 Convex atoms} *)

(** Elementwise. *)
val abs : (yes, yes) t -> (_, no) t

(** [max x 0], elementwise. *)
val pos : (yes, _) t -> (_, no) t

(** [max (-x) 0], elementwise. *)
val neg_part : (_, yes) t -> (_, no) t

val norm1 : (yes, yes) t -> (_, no) t
val norm2 : (yes, yes) t -> (_, no) t
val norm_inf : (yes, yes) t -> (_, no) t

(** Largest entry. *)
val max : (yes, _) t -> (_, no) t

val sum_squares : (yes, yes) t -> (_, no) t
val quad_form : (yes, yes) t -> Psd.t -> (_, no) t

(** [quad_over_lin x y] is [‖x‖² / y] for a scalar [y > 0]. With a constant
    numerator it is the reciprocal: [quad_over_lin (const 1.) y] is [1 / y]. *)
val quad_over_lin : (yes, yes) t -> (_, yes) t -> (_, no) t

(** [rel_entr x y] is [x log (x / y)] entry by entry, for [x ≥ 0] and [y > 0].
    Convex in the pair. A scalar argument is repeated to the length of the
    other. *)
val rel_entr : (yes, yes) t -> (yes, yes) t -> (_, no) t

(** Elementwise. *)
val exp : (yes, _) t -> (_, no) t

(** [power x p] is [x^p] elementwise for [p ≥ 1], on [x ≥ 0].

    @raise Invalid_argument if [p < 1] or [p] is not finite. *)
val power : (yes, yes) t -> float -> (_, no) t

(** [power_abs x p] is [|x|^p] elementwise for [p ≥ 1].

    @raise Invalid_argument if [p < 1] or [p] is not finite. *)
val power_abs : (yes, yes) t -> float -> (_, no) t

(** [inv_power x p] is [x^(-p)] elementwise for [p > 0], on [x > 0]. Decreasing,
    so it accepts a concave argument. [inv_power x 1.] is [1 / x].

    @raise Invalid_argument if [p] is not positive and finite. *)
val inv_power : (_, yes) t -> float -> (_, no) t

(** [power_pos x p] is [max(x, 0)^p] elementwise for [p ≥ 1]. Nondecreasing, so
    it accepts a convex argument: a power of a convex expression that is not
    negative is written with it.

    @raise Invalid_argument if [p < 1] or [p] is not finite. *)
val power_pos : (yes, _) t -> float -> (_, no) t

(** [Σ max(xᵢ, 0)²]. In the objective it stays a quadratic program. *)
val sum_squares_pos : (yes, _) t -> (_, no) t

(** [log Σ exp xᵢ]. *)
val log_sum_exp : (yes, _) t -> (_, no) t

(** [sum_largest x k] is the sum of the [k] largest entries.

    @raise Invalid_argument unless [1 ≤ k ≤ dim x]. *)
val sum_largest : (yes, _) t -> int -> (_, no) t

(** {2 Concave atoms} *)

(** Smallest entry. *)
val min : (_, yes) t -> (no, _) t

(** Elementwise. *)
val sqrt : (_, yes) t -> (no, _) t

(** [(x₁ ⋯ xₙ)^(1/n)] on [x ≥ 0]. *)
val geo_mean : (_, yes) t -> (no, _) t

(** Elementwise. *)
val log : (_, yes) t -> (no, _) t

(** [-x log x], elementwise. *)
val entr : (yes, yes) t -> (no, _) t

(** {1 Problems} *)

module Constraint : sig
  type t

  (** The name appears when the problem is printed. *)
  val named : string -> t -> t

  (** A group of constraints is a constraint. *)
  val all : t list -> t
end

val le : (yes, _) t -> (_, yes) t -> Constraint.t
val ge : (_, yes) t -> (yes, _) t -> Constraint.t
val eq : (yes, yes) t -> (yes, yes) t -> Constraint.t

(** [for_all n f] holds when every constraint in [f 0], ..., [f (n-1)] does. *)
val for_all : int -> (int -> Constraint.t list) -> Constraint.t

module Problem : sig
  type t
end

val minimize : ?subject_to:Constraint.t list -> (yes, _) t -> Problem.t
val maximize : ?subject_to:Constraint.t list -> (_, yes) t -> Problem.t

(** The problem in mathematical notation, using the names given. *)
val pp : Format.formatter -> Problem.t -> unit

(** {1 Symmetric matrices}

    Solved by the semidefinite cone, which OSQP does not have. *)

(** A symmetric matrix whose entries are affine expressions. *)
module Sym : sig
  type ('cvx, 'ccv) expr := ('cvx, 'ccv) t
  type t

  (** [var n] is an [n × n] symmetric matrix variable. *)
  val var : ?name:string -> int -> t

  (** @raise Invalid_argument if the matrix is not square and symmetric. *)
  val const : float array array -> t

  (** [init n f] has the scalar [f i j] at row [i], column [j], and at its
      mirror image. [f] is called only for [i ≥ j]. *)
  val init : int -> (int -> int -> (yes, yes) expr) -> t

  val dim : t -> int
  val add : t -> t -> t
  val sub : t -> t -> t
  val neg : t -> t
  val scale : float -> t -> t
  val get : t -> int -> int -> (_, _) expr
  val diag : t -> (_, _) expr
  val trace : t -> (_, _) expr

  (** All [n²] entries, row by row. [sum_squares (entries x)] is the squared
      Frobenius norm. *)
  val entries : t -> (_, _) expr

  (** [dot c x] is [tr(cᵀx)], the sum of [c.(i).(j) * x.(i).(j)]. *)
  val dot : float array array -> t -> (_, _) expr

  (** The matrix is positive semidefinite. *)
  val psd : t -> Constraint.t
end

(** The largest eigenvalue. Convex. *)
val lambda_max : Sym.t -> (yes, no) t

(** The logarithm of the determinant, on positive definite matrices. Concave. *)
val log_det : Sym.t -> (no, yes) t

(** {1 Solving} *)

(** [bind p values] gives the parameter [p] its value for one solve. Also
    written [p := values] with {!Syntax} open.

    @raise Invalid_argument
      if [p] was not made by {!param}, the number of values is not its
      dimension, or a value is not finite. *)
val bind : (_, _) t -> float array -> Param.binding

(** Operators. Opening this shadows integer arithmetic, comparison, and
    assignment to references. *)
module Syntax : sig
  val ( + ) : ('x, 'v) t -> ('x, 'v) t -> ('x, 'v) t
  val ( - ) : ('x, 'v) t -> ('v, 'x) t -> ('x, 'v) t
  val ( ~- ) : ('x, 'v) t -> ('v, 'x) t
  val ( * ) : Nonneg.t -> ('x, 'v) t -> ('x, 'v) t
  val ( *. ) : float -> (yes, yes) t -> (_, _) t
  val ( *@ ) : mat -> (yes, yes) t -> (_, _) t
  val ( <= ) : (yes, _) t -> (_, yes) t -> Constraint.t
  val ( >= ) : (_, yes) t -> (yes, _) t -> Constraint.t
  val ( == ) : (yes, yes) t -> (yes, yes) t -> Constraint.t
  val ( <=. ) : (yes, _) t -> float -> Constraint.t
  val ( >=. ) : (_, yes) t -> float -> Constraint.t
  val ( ==. ) : (yes, yes) t -> float -> Constraint.t
  val ( .%() ) : ('x, 'v) seq -> int -> ('x, 'v) t
  val ( := ) : (_, _) t -> float array -> Param.binding
end

(** The value of an expression that contains no variables.

    @raise Invalid_argument
      if it contains a variable, or a parameter with no binding. *)
val evaluate : ?params:Param.binding list -> (_, _) t -> float array

module Compiled : sig
  type t

  (** The cone program, with every parameter at zero. *)
  val program : t -> Cone_program.t

  (** Name of the solver in use. *)
  val solver : t -> string
end

(** Canonicalizes the problem and sets up the solver. Done once; {!solve} can
    then be called many times.

    A problem that cannot be compiled is a mistake in the program, not an
    outcome of the data, so it raises.

    @raise Invalid_argument
      if the problem has no cone form (a product of two parameters, say) or
      needs a cone the solver lacks.
    @raise Failure if the solver's own setup fails. *)
val compile : solver:Solver.t -> Problem.t -> Compiled.t

module Solution : sig
  type t

  (** The value of an expression at the solution.

      @raise Invalid_argument if it contains a variable the problem lacks. *)
  val value : t -> (_, _) expr -> float array

  (** The value of a symmetric matrix at the solution. *)
  val sym : t -> Sym.t -> float array array

  val objective : t -> float

  (** The multiplier of a single constraint, one entry per row, for the problem
      read as a minimization. Nonnegative for an inequality. Loosening [a <= b]
      or [a == b] to [a <= b + d] changes the optimal value at rate [-dual].

      @raise Invalid_argument for a group, or a constraint the problem lacks. *)
  val dual : t -> Constraint.t -> float array

  val solver : t -> string

  (** The solution with the given variables at the given values and everything
      else as it was: a starting point for {!solve}'s [?warm_start] that is
      better than the last solution when it is known how the next one will
      differ, such as a plan moved one period on.

      @raise Invalid_argument
        if an expression is not a variable of the problem, or the number of
        values is not its dimension. *)
  val with_values : t -> ((yes, yes) expr * float array) list -> t
end

type error =
  | Infeasible of string list
  (** The constraints the solver's certificate of infeasibility uses, by
          name, or as written for one without a name, preceded by
          ["the domain of the objective"] when the objective is part of the
          reason (as in maximizing [log x] subject to [x <= -1]). The list is as
          accurate as the certificate: a solver may include a constraint that
          plays no part, and where the certificate leaves a variable unaccounted
          for, every constraint on that variable is listed. Empty when the
          solver gives no certificate. *)
  | Unbounded
  | Iteration_limit of Solution.t option
  (** The solver stopped before meeting its tolerances, at its iteration
          limit or earlier. With the point where it stood, when the solver
          itself marks that point as close to a solution: what OSQP and SCS
          call inaccurate and Clarabel almost solved. Such a point meets
          looser tolerances that the solver chooses, not yours. Check it
          before you use it. *)
  | Solver_failed of string

val error_to_string : error -> string

(** Solves with the given parameter values, reusing the solver workspace.

    The result is for what depends on the numbers: a problem that is infeasible
    or unbounded, or a solver that gives up. A mistake in the call raises.

    @raise Invalid_argument
      if a parameter of the problem has no value or is bound more than once, or
      [warm_start] is not a solution of this compiled problem. *)
val solve
  :  ?warm_start:Solution.t
  -> ?params:Param.binding list
  -> Compiled.t
  -> (Solution.t, error) result
