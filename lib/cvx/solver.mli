(** The interface a solver package implements. *)

type status = Optimal | Optimal_inaccurate
type failure = Infeasible | Unbounded | Iteration_limit | Failed of string

type raw = {
  x : float array;  (** primal, one entry per column of [A] *)
  y : float array;  (** dual, one entry per row of [A] *)
  status : status;
}

module type S = sig
  type t
  (** A solver workspace for one program. *)

  val name : string

  val supports : Cone_program.t -> bool
  (** Whether the solver handles every cone in the program. *)

  val setup : Cone_program.t -> (t, string) result

  val used : t -> string
  (** Name of the solver doing the work. Differs from [name] only for
      {!first_supported}. *)

  val update :
    t -> ?q:float array -> ?b:float array -> unit -> (unit, string) result
  (** Replaces [q] and [b], keeping the workspace. *)

  val solve : ?warm_start:raw -> t -> (raw, failure) result
end

type t = (module S)

val name : t -> string

val first_supported : t list -> t
(** A solver that, at setup, uses the first entry that supports the program. *)
