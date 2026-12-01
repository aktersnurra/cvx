open Ctypes
open Result.Syntax
open Cvx.Sparse

type osqp_csc_matix =
  { ptr : Bindings.osqp_csc_matrix structure ptr
  ; pattern : Csc.t
  ; _x : float CArray.t
  ; _i : int64 CArray.t
  ; _p : int64 CArray.t
  }

type qp =
  { m : int
  ; n : int
  ; p : osqp_csc_matix
  ; a : osqp_csc_matix
  ; q : float CArray.t
  ; l : float CArray.t
  ; u : float CArray.t
  }

type t =
  { solver : Bindings.osqp_solver structure ptr
  ; settings : Bindings.osqp_settings structure ptr
  ; qp : qp
  }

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

let default_settings =
  { device = 0
  ; verbose = false
  ; warm_starting = true
  ; scaling = 10
  ; polishing = false
  ; rho = 0.1
  ; rho_is_vec = true
  ; sigma = 1e-6
  ; alpha = 1.6
  ; cg_max_iter = 20
  ; cg_tol_reduction = 10
  ; cg_tol_fraction = 0.15
  ; adaptive_rho = 1
  ; adaptive_rho_interval = 50
  ; adaptive_rho_fraction = 0.4
  ; adaptive_rho_tolerance = 5.0
  ; max_iter = 4000
  ; eps_abs = 1e-3
  ; eps_rel = 1e-3
  ; eps_prim_inf = 1e-4
  ; eps_dual_inf = 1e-4
  ; scaled_termination = false
  ; check_termination = 25
  ; check_dualgap = true
  ; time_limit = 1e10
  ; delta = 1e-6
  ; polish_refine_iter = 3
  }
;;

type solution =
  { x : float array
  ; y : float array
  ; accurate : bool
  }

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

type error =
  | Setup_failed of int
  | Solve_failed of status
  | Setting_failed of int
  | Solution_failed of int
  | Warm_start_failed of int
  | Update_vectors_failed of int
  | Update_matrices_failed of int
  | Invalid_data of string

let status_of_int = function
  | 1 -> Solved
  | 2 -> Solved_inaccurate
  | 3 -> Primal_infeasible
  | 4 -> Primal_infeasible_inaccurate
  | 5 -> Dual_infeasible
  | 6 -> Dual_infeasible_inaccurate
  | 7 -> Max_iter_reached
  | 8 -> Time_limit_reached
  | 9 -> Non_convex
  | 10 -> Sigint
  | 11 -> Unsolved
  | n -> Unknown n
;;

let floats arr = Bindings.to_carray ~t:Bindings.osqp_float ~f:Fun.id arr
let ints arr = Bindings.to_carray ~t:Bindings.osqp_int ~f:Int64.of_int arr

let osqp_of_csc (csc : Csc.t) =
  let x, x_ptr = floats csc.values in
  let i, i_ptr = ints csc.row_indices in
  let p, p_ptr = ints csc.col_pointers in
  let ptr =
    Bindings.osqp_csc_matrix_new
      (Int64.of_int csc.nrows)
      (Int64.of_int csc.ncols)
      (Int64.of_int (Csc.nnz csc))
      x_ptr
      i_ptr
      p_ptr
  in
  { ptr; pattern = csc; _x = x; _i = i; _p = p }
;;

let osqp_int_of_bool b = Int64.of_int (if b then 1 else 0)
let ospq_int_of_int = Int64.of_int

let configure_settings settings =
  let s_ptr = Bindings.osqp_settings_new () in
  Bindings.osqp_set_default_settings s_ptr;
  let s = !@s_ptr in
  setf s Bindings.Settings.device (ospq_int_of_int settings.device);
  setf s Bindings.Settings.verbose (osqp_int_of_bool settings.verbose);
  setf s Bindings.Settings.warm_starting (osqp_int_of_bool settings.warm_starting);
  setf s Bindings.Settings.scaling (ospq_int_of_int settings.scaling);
  setf s Bindings.Settings.polishing (osqp_int_of_bool settings.polishing);
  setf s Bindings.Settings.rho settings.rho;
  setf s Bindings.Settings.rho_is_vec (osqp_int_of_bool settings.rho_is_vec);
  setf s Bindings.Settings.sigma settings.sigma;
  setf s Bindings.Settings.alpha settings.alpha;
  setf s Bindings.Settings.cg_max_iter (ospq_int_of_int settings.cg_max_iter);
  setf s Bindings.Settings.cg_tol_reduction (ospq_int_of_int settings.cg_tol_reduction);
  setf s Bindings.Settings.cg_tol_fraction settings.cg_tol_fraction;
  setf s Bindings.Settings.adaptive_rho (ospq_int_of_int settings.adaptive_rho);
  setf
    s
    Bindings.Settings.adaptive_rho_interval
    (ospq_int_of_int settings.adaptive_rho_interval);
  setf s Bindings.Settings.adaptive_rho_fraction settings.adaptive_rho_fraction;
  setf s Bindings.Settings.adaptive_rho_tolerance settings.adaptive_rho_tolerance;
  setf s Bindings.Settings.max_iter (ospq_int_of_int settings.max_iter);
  setf s Bindings.Settings.eps_abs settings.eps_abs;
  setf s Bindings.Settings.eps_rel settings.eps_rel;
  setf s Bindings.Settings.eps_prim_inf settings.eps_prim_inf;
  setf s Bindings.Settings.eps_dual_inf settings.eps_dual_inf;
  setf
    s
    Bindings.Settings.scaled_termination
    (osqp_int_of_bool settings.scaled_termination);
  setf s Bindings.Settings.check_termination (ospq_int_of_int settings.check_termination);
  setf s Bindings.Settings.check_dualgap (osqp_int_of_bool settings.check_dualgap);
  setf s Bindings.Settings.time_limit settings.time_limit;
  setf s Bindings.Settings.delta settings.delta;
  setf
    s
    Bindings.Settings.polish_refine_iter
    (ospq_int_of_int settings.polish_refine_iter);
  s_ptr
;;

let cleanup t =
  Bindings.osqp_cleanup t.solver;
  Bindings.osqp_csc_matrix_free t.qp.p.ptr;
  Bindings.osqp_csc_matrix_free t.qp.a.ptr;
  Bindings.osqp_settings_free t.settings
;;

let invalid fmt = Printf.ksprintf (fun msg -> Error (Invalid_data msg)) fmt

let check_length name ~expected arr =
  if Array.length arr = expected
  then Ok ()
  else invalid "%s: expected length %d, got %d" name expected (Array.length arr)
;;

let check_length_opt name ~expected = function
  | None -> Ok ()
  | Some arr -> check_length name ~expected arr
;;

let define_qp ~(p : Csc.t) ~q ~(a : Csc.t) ~l ~u =
  let n = Array.length q in
  let m = a.nrows in
  let* () =
    if p.nrows = n && p.ncols = n
    then Ok ()
    else invalid "p: expected %d x %d, got %d x %d" n n p.nrows p.ncols
  in
  let* () =
    if Csc.is_upper_triangular p
    then Ok ()
    else invalid "p: has an entry below the diagonal"
  in
  let* () =
    if a.ncols = n then Ok () else invalid "a: expected %d columns, got %d" n a.ncols
  in
  let* () = check_length "l" ~expected:m l in
  let* () = check_length "u" ~expected:m u in
  let p = osqp_of_csc p in
  let a = osqp_of_csc a in
  let q = floats q |> fst in
  let l = floats l |> fst in
  let u = floats u |> fst in
  Ok { m; n; p; a; q; l; u }
;;

let setup ?(settings = default_settings) ~p ~q ~a ~l ~u () =
  let* qp = define_qp ~p ~q ~a ~l ~u in
  let settings = configure_settings settings in
  let solver_ptr =
    allocate (ptr Bindings.osqp_solver) (from_voidp Bindings.osqp_solver null)
  in
  let exitflag =
    Bindings.osqp_setup
      solver_ptr
      qp.p.ptr
      (CArray.start qp.q)
      qp.a.ptr
      (CArray.start qp.l)
      (CArray.start qp.u)
      (Int64.of_int qp.m)
      (Int64.of_int qp.n)
      settings
  in
  if exitflag = 0L
  then (
    let solver = !@solver_ptr in
    let t = { solver; settings; qp } in
    Gc.finalise (fun t -> cleanup t) t;
    Ok t)
  else (
    Bindings.osqp_csc_matrix_free qp.p.ptr;
    Bindings.osqp_csc_matrix_free qp.a.ptr;
    Bindings.osqp_settings_free settings;
    Error (Setup_failed (Int64.to_int exitflag)))
;;

(* The finaliser on [t] frees the C workspace. Reading a field of [t] does not
   keep [t] alive, so without this a collection during the last operation on a
   solver could free the workspace while C is still using it. *)
let keeping_alive t f =
  let result = f () in
  ignore (Sys.opaque_identity t);
  result
;;

(* x, y, and the primal and dual infeasibility certificates. *)
let read_solution solver m n =
  let solution = make Bindings.osqp_solution in
  let x_arr = CArray.make double n in
  let y_arr = CArray.make double m in
  (* The primal infeasibility certificate is a vector of multipliers, so it
     has one entry per constraint; the dual one has one per variable. *)
  let pic_arr = CArray.make double m in
  let dic_arr = CArray.make double n in
  setf solution Bindings.Solution.x (CArray.start x_arr);
  setf solution Bindings.Solution.y (CArray.start y_arr);
  setf solution Bindings.Solution.prim_inf_cert (CArray.start pic_arr);
  setf solution Bindings.Solution.dual_inf_cert (CArray.start dic_arr);
  let exitflag = Bindings.osqp_get_solution solver (addr solution) in
  if exitflag = 0L
  then (
    let floats arr = Array.init (CArray.length arr) (CArray.get arr) in
    Ok (floats x_arr, floats y_arr, floats pic_arr, floats dic_arr))
  else Error (Solution_failed (Int64.to_int exitflag))
;;

let solve t =
  keeping_alive t
  @@ fun () ->
  let exitflag = Bindings.osqp_solve t.solver in
  if exitflag = 0L
  then (
    let info = getf !@(t.solver) Bindings.Solver.info in
    let status = getf !@info Bindings.Info.status_val |> Int64.to_int |> status_of_int in
    match status with
    | Solved | Solved_inaccurate ->
      let* x, y, _, _ = read_solution t.solver t.qp.m t.qp.n in
      Ok { x; y; accurate = status = Solved }
    | s -> Error (Solve_failed s))
  else Error (Solve_failed (Unknown (Int64.to_int exitflag)))
;;

let primal_infeasibility_certificate t =
  keeping_alive t
  @@ fun () ->
  let* _, _, certificate, _ = read_solution t.solver t.qp.m t.qp.n in
  Ok certificate
;;

let warm_start t ?x ?y () =
  keeping_alive t
  @@ fun () ->
  let* () = check_length_opt "x" ~expected:t.qp.n x in
  let* () = check_length_opt "y" ~expected:t.qp.m y in
  let x = Option.map floats x in
  let y = Option.map floats y in
  let exitflag =
    Bindings.osqp_warm_start t.solver (Option.map snd x) (Option.map snd y)
    |> Int64.to_int
  in
  ignore (Sys.opaque_identity (x, y));
  if exitflag = 0 then Ok () else Error (Warm_start_failed exitflag)
;;

let update_vectors t ?q ?l ?u () =
  keeping_alive t
  @@ fun () ->
  let* () = check_length_opt "q" ~expected:t.qp.n q in
  let* () = check_length_opt "l" ~expected:t.qp.m l in
  let* () = check_length_opt "u" ~expected:t.qp.m u in
  let floats_opt = Option.map floats in
  let q = floats_opt q in
  let l = floats_opt l in
  let u = floats_opt u in
  let exitflag =
    Bindings.osqp_update_data_vec
      t.solver
      (Option.map snd q)
      (Option.map snd l)
      (Option.map snd u)
  in
  ignore (Sys.opaque_identity (q, l, u));
  if exitflag = 0L then Ok () else Error (Update_vectors_failed (Int64.to_int exitflag))
;;

let update_matrices t ?p ?a () =
  keeping_alive t
  @@ fun () ->
  let length_or_zero = function
    | Some (ca, _) -> Int64.of_int (CArray.length ca)
    | None -> 0L
  in
  let values name (current : osqp_csc_matix) = function
    | None -> Ok None
    | Some (m : Csc.t) when Csc.same_pattern m current.pattern ->
      Ok (Some (floats m.values))
    | Some _ -> invalid "%s: sparsity pattern differs from the one given at setup" name
  in
  let* px = values "p" t.qp.p p in
  let* ax = values "a" t.qp.a a in
  let exitflag =
    Bindings.osqp_update_data_mat
      t.solver
      (Option.map snd px)
      None
      (length_or_zero px)
      (Option.map snd ax)
      None
      (length_or_zero ax)
  in
  ignore (Sys.opaque_identity (px, ax));
  if exitflag = 0L then Ok () else Error (Update_matrices_failed (Int64.to_int exitflag))
;;
