(** OSQP as a solver for {!Cvx}. Handles programs with zero and nonnegative
    cones only, that is, linear and quadratic programs. *)

type settings = Osqp.settings

val default_settings : settings
val solver : ?settings:settings -> unit -> Cvx.Solver.t
