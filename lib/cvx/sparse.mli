(** Sparse matrices. *)

(** Compressed sparse column storage.

    Within a column, row indices strictly increase. A stored value may be zero:
    the set of stored positions is the matrix's {e pattern}, and it is what a
    solver fixes at setup. *)
module Csc : sig
  type t =
    { nrows : int
    ; ncols : int
    ; values : float array
    ; row_indices : int array
    ; col_pointers : int array
    }

  (** [of_triplets ~nrows ~ncols entries] builds a matrix from
      [(row, col, value)] entries in any order. Values at a repeated position
      are summed. Every position given is stored, including zeros, so the
      pattern depends only on the positions.

      @raise Invalid_argument
        if a dimension is negative, a position is outside the matrix, or a value
        is not finite. *)
  val of_triplets : nrows:int -> ncols:int -> (int * int * float) list -> t

  (** Stores the entries whose absolute value exceeds [eps] (default [0.]), so
      the pattern depends on the values.

      @raise Invalid_argument
        if the matrix has no rows or no columns, its rows differ in length, or
        an entry is not finite. *)
  val of_dense : ?eps:float -> float array array -> t

  (** Number of stored entries. *)
  val nnz : t -> int

  (** Same dimensions and the same stored positions. *)
  val same_pattern : t -> t -> bool

  (** The stored entries on or above the diagonal. *)
  val upper_triangle : t -> t

  (** No entry is stored below the diagonal. *)
  val is_upper_triangular : t -> bool
end
