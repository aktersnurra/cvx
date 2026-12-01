(** Symmetric positive semidefinite matrices, checked once at construction. *)

type t

val of_matrix : float array array -> t
(** Accepts singular matrices, including the zero matrix.

    @raise Invalid_argument
      if the matrix is empty, not square, has an entry that is not finite, is
      not symmetric, or is not positive semidefinite. Tolerances are relative to
      the largest entry. *)

val of_factor : ?diag:float array -> float array array -> t
(** [of_factor ~diag f] is [fᵀf + diag], for a factor [f] with one row per
    factor and one column per variable, and a nonnegative [diag]. Positive
    semidefinite by construction, so nothing is factorized.

    @raise Invalid_argument
      if the dimensions disagree, an entry is not finite, or a [diag] entry is
      negative. *)

val dim : t -> int

val factor : t -> (int * float) list array
(** Sparse rows of a matrix [F] with [FᵀF] equal to the matrix. *)

val to_matrix : t -> float array array
(** [FᵀF], dense. *)
