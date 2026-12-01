(** Clarabel as a solver for {!Cvx}: an interior-point method, for every cone
    in {!Cvx.Cone_program.cones}.

    Clarabel takes a few tens of iterations at any scaling and gives answers
    to many digits. OSQP and SCS can need thousands of iterations, or stop
    before they get there.

    Clarabel cannot start from an earlier answer. It ignores a [warm_start],
    and a change of data sets the problem up again. For a problem that you
    solve many times with new numbers, OSQP and SCS are faster.

    The package needs [libclarabel_c.so] from Clarabel.cpp 0.11 with
    semidefinite support. [scripts/install-solvers.sh] builds it. *)

type settings =
  { max_iter : int
  ; time_limit : float (** seconds; infinite for none *)
  ; verbose : bool
  ; tol_gap_abs : float
  ; tol_gap_rel : float
  ; tol_feas : float
  }

(** Clarabel's own, but quiet. *)
val default_settings : settings

val solver : ?settings:settings -> unit -> Cvx.Solver.t
