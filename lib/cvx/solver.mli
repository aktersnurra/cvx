(** The interface a solver package implements. *)

type status =
  | Optimal
  | Optimal_inaccurate

type failure =
  | Infeasible of float array option
  (** With the solver's certificate when it gives one: a multiplier per row
          of [A], nonzero on the rows that contradict each other. *)
  | Unbounded
  | Iteration_limit
  | Failed of string

type raw =
  { x : float array (** primal, one entry per column of [A] *)
  ; y : float array (** dual, one entry per row of [A] *)
  ; status : status
  }

module type S = sig
  (** A solver workspace for one program. *)
  type t

  val name : string

  (** Whether the solver handles every cone in the program. *)
  val supports : Cone_program.t -> bool

  val setup : Cone_program.t -> (t, string) result

  (** Name of the solver doing the work. Differs from [name] only for
      {!first_supported}. *)
  val used : t -> string

  (** Replaces the data given. [p] and [a] have the sparsity pattern given at
      setup. *)
  val update
    :  t
    -> ?p:Sparse.Csc.t
    -> ?q:float array
    -> ?a:Sparse.Csc.t
    -> ?b:float array
    -> unit
    -> (unit, string) result

  val solve : ?warm_start:raw -> t -> (raw, failure) result
end

type t = (module S)

val name : t -> string

(** A solver that, at setup, uses the first entry that supports the program. *)
val first_supported : t list -> t
