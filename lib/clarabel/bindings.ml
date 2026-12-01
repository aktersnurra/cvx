open Ctypes

(* Opened by name and with RTLD_LOCAL, as the other solvers are (see
   lib/scs/bindings.ml): Clarabel carries a QDLDL of its own too. *)
let lib = Dl.dlopen ~filename:"libclarabel_c.so" ~flags:[ Dl.RTLD_NOW; Dl.RTLD_LOCAL ]
let foreign name typ = Foreign.foreign ~from:lib name typ

(* The structs are those of Clarabel.cpp 0.11 built with semidefinite support
   (FEATURE_SDP) and without Pardiso. The library has no call that tells its
   version or its features. *)

type csc

let csc : csc structure typ = structure "ClarabelCscMatrix_f64"

module Csc = struct
  let m = field csc "m" size_t
  let n = field csc "n" size_t
  let colptr = field csc "colptr" (ptr size_t)
  let rowval = field csc "rowval" (ptr size_t)
  let nzval = field csc "nzval" (ptr double)
end

let () = seal csc

(* A tag and a union. The union's members are a count, a power, or the
   three words of a generalized power cone; the three words are declared,
   and the others are written through the first. *)
type cone

let cone : cone structure typ = structure "ClarabelSupportedConeT_f64"

module Cone = struct
  let tag = field cone "tag" int
  let first = field cone "genpow_cone_alpha_t" (ptr double)
  let _second = field cone "genpow_cone_dim1_t" size_t
  let _third = field cone "genpow_cone_dim2_t" size_t
  let zero = 0
  let nonnegative = 1
  let second_order = 2
  let exponential = 3
  let power = 4
  let psd_triangle = 6
end

let () = seal cone

type settings

let settings : settings structure typ = structure "ClarabelDefaultSettings_f64"

module Settings = struct
  let f name typ = field settings name typ
  let max_iter = f "max_iter" uint32_t
  let time_limit = f "time_limit" double
  let verbose = f "verbose" bool
  let _max_step_fraction = f "max_step_fraction" double
  let tol_gap_abs = f "tol_gap_abs" double
  let tol_gap_rel = f "tol_gap_rel" double
  let tol_feas = f "tol_feas" double
  let _tol_infeas_abs = f "tol_infeas_abs" double
  let _tol_infeas_rel = f "tol_infeas_rel" double
  let _tol_ktratio = f "tol_ktratio" double
  let _reduced_tol_gap_abs = f "reduced_tol_gap_abs" double
  let _reduced_tol_gap_rel = f "reduced_tol_gap_rel" double
  let _reduced_tol_feas = f "reduced_tol_feas" double
  let _reduced_tol_infeas_abs = f "reduced_tol_infeas_abs" double
  let _reduced_tol_infeas_rel = f "reduced_tol_infeas_rel" double
  let _reduced_tol_ktratio = f "reduced_tol_ktratio" double
  let _equilibrate_enable = f "equilibrate_enable" bool
  let _equilibrate_max_iter = f "equilibrate_max_iter" uint32_t
  let _equilibrate_min_scaling = f "equilibrate_min_scaling" double
  let _equilibrate_max_scaling = f "equilibrate_max_scaling" double
  let _linesearch_backtrack_step = f "linesearch_backtrack_step" double
  let _min_switch_step_length = f "min_switch_step_length" double
  let _min_terminate_step_length = f "min_terminate_step_length" double
  let _max_threads = f "max_threads" uint32_t
  let _direct_kkt_solver = f "direct_kkt_solver" bool
  let _direct_solve_method = f "direct_solve_method" int
  let _static_regularization_enable = f "static_regularization_enable" bool
  let _static_regularization_constant = f "static_regularization_constant" double
  let _static_regularization_proportional = f "static_regularization_proportional" double
  let _dynamic_regularization_enable = f "dynamic_regularization_enable" bool
  let _dynamic_regularization_eps = f "dynamic_regularization_eps" double
  let _dynamic_regularization_delta = f "dynamic_regularization_delta" double
  let _iterative_refinement_enable = f "iterative_refinement_enable" bool
  let _iterative_refinement_reltol = f "iterative_refinement_reltol" double
  let _iterative_refinement_abstol = f "iterative_refinement_abstol" double
  let _iterative_refinement_max_iter = f "iterative_refinement_max_iter" uint32_t
  let _iterative_refinement_stop_ratio = f "iterative_refinement_stop_ratio" double
  let _presolve_enable = f "presolve_enable" bool
  let _chordal_decomposition_enable = f "chordal_decomposition_enable" bool
  let _chordal_decomposition_merge_method = f "chordal_decomposition_merge_method" int
  let _chordal_decomposition_compact = f "chordal_decomposition_compact" bool
  let _chordal_decomposition_complete_dual = f "chordal_decomposition_complete_dual" bool
end

let () = seal settings

type solution

let solution : solution structure typ = structure "ClarabelDefaultSolution_f64"

module Solution = struct
  let f name typ = field solution name typ
  let x = f "x" (ptr double)
  let x_length = f "x_length" size_t
  let z = f "z" (ptr double)
  let z_length = f "z_length" size_t
  let _s = f "s" (ptr double)
  let _s_length = f "s_length" size_t
  let status = f "status" int
  let _obj_val = f "obj_val" double
  let _obj_val_dual = f "obj_val_dual" double
  let _solve_time = f "solve_time" double
  let _iterations = f "iterations" uint32_t
  let _r_prim = f "r_prim" double
  let _r_dual = f "r_dual" double
end

let () = seal solution

let default_settings =
  foreign "clarabel_DefaultSettings_f64_default" (void @-> returning settings)
;;

let solver_new =
  foreign
    "clarabel_DefaultSolver_f64_new"
    (ptr csc
     @-> ptr double
     @-> ptr csc
     @-> ptr double
     @-> size_t
     @-> ptr cone
     @-> ptr settings
     @-> returning (ptr void))
;;

let solver_solve = foreign "clarabel_DefaultSolver_f64_solve" (ptr void @-> returning void)
let solver_free = foreign "clarabel_DefaultSolver_f64_free" (ptr void @-> returning void)

let solver_solution =
  foreign "clarabel_DefaultSolver_f64_solution" (ptr void @-> returning solution)
;;
