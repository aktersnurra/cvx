(** SCS as a solver for {!Cvx}. Handles every cone in
    {!Cvx.Cone_program.cones}. *)

type settings = Scs.settings

val default_settings : settings
val solver : ?settings:settings -> unit -> Cvx.Solver.t
