type status =
  | Solved
  | Solved_inaccurate
  | Primal_infeasible
  | Primal_infeasible_inaccurate
  | Dual_infeasible
  | Dual_infeasible_inaccurate
  | Max_iter_reached
  | Time_limit_reached
  | Non_convex
  | Sigint
  | Unsolved
  | Unknown of int

type settings =
  { device : int
  ; verbose : bool
  ; warm_starting : bool
  ; scaling : int
  ; polishing : bool
  ; rho : float
  ; rho_is_vec : bool
  ; sigma : float
  ; alpha : float
  ; cg_max_iter : int
  ; cg_tol_reduction : int
  ; cg_tol_fraction : float
  ; adaptive_rho : int
  ; adaptive_rho_interval : int
  ; adaptive_rho_fraction : float
  ; adaptive_rho_tolerance : float
  ; max_iter : int
  ; eps_abs : float
  ; eps_rel : float
  ; eps_prim_inf : float
  ; eps_dual_inf : float
  ; scaled_termination : bool
  ; check_termination : int
  ; check_dualgap : bool
  ; time_limit : float
  ; delta : float
  ; polish_refine_iter : int
  }

type solution =
  { x : float array
  ; y : float array
  ; accurate : bool
    (** False when OSQP stopped at a limit having met only its relaxed
          tolerances ("solved inaccurate"). *)
  }

val default_settings : settings

type error =
  | Setup_failed of int
  | Solve_failed of status
  | Setting_failed of int
  | Solution_failed of int
  | Warm_start_failed of int
  | Update_vectors_failed of int
  | Update_matrices_failed of int
  | Invalid_data of string

type t

(** Sets up [minimize ½xᵀPx + qᵀx subject to l ≤ Ax ≤ u].

    [p] holds the upper triangle of the symmetric matrix P. The sparsity
    patterns of [p] and [a] are fixed from here on. Returns [Invalid_data] if
    the dimensions disagree or [p] has an entry below the diagonal. *)
val setup
  :  ?settings:settings
  -> p:Cvx.Sparse.Csc.t
  -> q:float array
  -> a:Cvx.Sparse.Csc.t
  -> l:float array
  -> u:float array
  -> unit
  -> (t, error) result

val solve : t -> (solution, error) result

(** After a solve that ended [Primal_infeasible]: a multiplier per constraint,
    nonzero on the constraints that contradict each other. *)
val primal_infeasibility_certificate : t -> (float array, error) result

val warm_start : t -> ?x:float array -> ?y:float array -> unit -> (unit, error) result

val update_vectors
  :  t
  -> ?q:float array
  -> ?l:float array
  -> ?u:float array
  -> unit
  -> (unit, error) result

(** Replaces the values of [p] and [a]. Each must have the sparsity pattern
    given at setup, otherwise the result is [Invalid_data] and the solver is
    unchanged. *)
val update_matrices
  :  t
  -> ?p:Cvx.Sparse.Csc.t
  -> ?a:Cvx.Sparse.Csc.t
  -> unit
  -> (unit, error) result
