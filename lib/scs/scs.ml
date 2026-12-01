open Ctypes
open Result.Syntax
open Cvx.Sparse

type status =
  | Failed
  | Indeterminate
  | Infeasible
  | Infeasible_inaccurate
  | Max_iter_reached
  | Sigint
  | Solved
  | Solved_inaccurate
  | Unbounded
  | Unbounded_inaccurate
  | Unfinished
  | Unknown of int

let status_of_int = function
  | -1 -> Unbounded
  | -2 -> Infeasible
  | -3 -> Indeterminate
  | -4 -> Failed
  | -5 -> Sigint
  | -6 -> Unbounded_inaccurate
  | -7 -> Infeasible_inaccurate
  | 0 -> Unfinished
  | 1 -> Solved
  | 2 -> Solved_inaccurate
  | n -> Unknown n
;;

type t =
  { work : Bindings.scs_work structure ptr
  ; m : int
  ; n : int
  }

type solution =
  { x : float array
  ; y : float array
  ; s : float array
  }

type info =
  { iter : int
  ; status : status
  ; pobj : float
  ; dobj : float
  ; setup_time : float
  ; solve_time : float
  }

type error =
  | Init_failed
  | Solve_failed of status * solution
  | Invalid_data of string
  | Update_failed of int

type cone =
  { z : int
  ; l : int
  ; bu : float array
  ; bl : float array
  ; q : int array
  ; s : int array
  ; cs : int array
  ; ep : int
  ; ed : int
  ; p : float array
  }

let empty_cone =
  { z = 0
  ; l = 0
  ; bu = [||]
  ; bl = [||]
  ; q = [||]
  ; s = [||]
  ; cs = [||]
  ; ep = 0
  ; ed = 0
  ; p = [||]
  }
;;

type settings =
  { normalize : bool
  ; scale : float
  ; adaptive_scale : bool
  ; rho_x : float
  ; max_iters : int
  ; eps_abs : float
  ; eps_rel : float
  ; eps_infeas : float
  ; alpha : float
  ; time_limit_secs : float
  ; verbose : bool
  ; warm_start : bool
  ; acceleration_lookback : int
  ; acceleration_interval : int
  }

let default_settings =
  { normalize = true
  ; scale = 0.1
  ; adaptive_scale = true
  ; rho_x = 1e-6
  ; max_iters = 100000
  ; eps_abs = 1e-4
  ; eps_rel = 1e-4
  ; eps_infeas = 1e-7
  ; alpha = 1.5
  ; time_limit_secs = 0.0
  ; verbose = false
  ; warm_start = false
  ; acceleration_lookback = 10
  ; acceleration_interval = 10
  }
;;

let floats arr = Bindings.to_carray ~t:Bindings.scs_float ~f:Fun.id arr
let ints arr = Bindings.to_carray ~t:Bindings.scs_int ~f:Fun.id arr

let carray_opt ~f arr =
  if Array.length arr = 0
  then None, None
  else (
    let ca, ptr = f arr in
    Some ca, Some ptr)
;;

let floats_opt = carray_opt ~f:floats
let ints_opt = carray_opt ~f:ints
let scs_int_of_bool b = if b then 1 else 0

let scs_of_csc (csc : Csc.t) =
  let x, x_ptr = floats csc.values in
  let i, i_ptr = ints csc.row_indices in
  let p, p_ptr = ints csc.col_pointers in
  let mat = make Bindings.scs_matrix in
  setf mat Bindings.Matrix.x x_ptr;
  setf mat Bindings.Matrix.i i_ptr;
  setf mat Bindings.Matrix.p p_ptr;
  setf mat Bindings.Matrix.m csc.nrows;
  setf mat Bindings.Matrix.n csc.ncols;
  mat, (x, i, p)
;;

(* The returned struct points into buffers owned by the second component.
   The caller must keep that component reachable for as long as SCS may read
   the struct. *)
let to_scs_data ~(a : Csc.t) ?p ~b ~c () =
  let m = a.nrows in
  let n = a.ncols in
  let a_mat, a_bufs = scs_of_csc a in
  let p = Option.map scs_of_csc p in
  let b_buf, b_ptr = floats b in
  let c_buf, c_ptr = floats c in
  let data = make Bindings.scs_data in
  setf data Bindings.Data.m m;
  setf data Bindings.Data.n n;
  setf data Bindings.Data.a (addr a_mat);
  setf data Bindings.Data.p (Option.map (fun (p_mat, _) -> addr p_mat) p);
  setf data Bindings.Data.b b_ptr;
  setf data Bindings.Data.c c_ptr;
  data, (a_mat, a_bufs, p, b_buf, c_buf), m, n
;;

let configure_settings settings =
  let s = make Bindings.scs_settings in
  Bindings.scs_set_default_settings (addr s);
  setf s Bindings.Settings.normalize (scs_int_of_bool settings.normalize);
  setf s Bindings.Settings.scale settings.scale;
  setf s Bindings.Settings.adaptive_scale (scs_int_of_bool settings.adaptive_scale);
  setf s Bindings.Settings.rho_x settings.rho_x;
  setf s Bindings.Settings.max_iters settings.max_iters;
  setf s Bindings.Settings.eps_abs settings.eps_abs;
  setf s Bindings.Settings.eps_rel settings.eps_rel;
  setf s Bindings.Settings.eps_infeas settings.eps_infeas;
  setf s Bindings.Settings.alpha settings.alpha;
  setf s Bindings.Settings.time_limit_secs settings.time_limit_secs;
  setf s Bindings.Settings.verbose (scs_int_of_bool settings.verbose);
  setf s Bindings.Settings.warm_start (scs_int_of_bool settings.warm_start);
  setf s Bindings.Settings.acceleration_lookback settings.acceleration_lookback;
  setf s Bindings.Settings.acceleration_interval settings.acceleration_interval;
  s
;;

(* Same ownership rule as [to_scs_data]. *)
let configure_cone cone =
  let k = make Bindings.scs_cone in
  setf k Bindings.Cone.z cone.z;
  setf k Bindings.Cone.l cone.l;
  setf k Bindings.Cone.ep cone.ep;
  setf k Bindings.Cone.ed cone.ed;
  let bu, bu_ptr = floats_opt cone.bu in
  let bl, bl_ptr = floats_opt cone.bl in
  setf k Bindings.Cone.bu bu_ptr;
  setf k Bindings.Cone.bl bl_ptr;
  setf
    k
    Bindings.Cone.bsize
    (let n = Array.length cone.bu in
     if n = 0 then 0 else n + 1);
  let q, q_ptr = ints_opt cone.q in
  setf k Bindings.Cone.q q_ptr;
  setf k Bindings.Cone.qsize (Array.length cone.q);
  let s, s_ptr = ints_opt cone.s in
  setf k Bindings.Cone.s s_ptr;
  setf k Bindings.Cone.ssize (Array.length cone.s);
  let cs, cs_ptr = ints_opt cone.cs in
  setf k Bindings.Cone.cs cs_ptr;
  setf k Bindings.Cone.cssize (Array.length cone.cs);
  let p, p_ptr = floats_opt cone.p in
  setf k Bindings.Cone.p p_ptr;
  setf k Bindings.Cone.psize (Array.length cone.p);
  k, (bu, bl, q, s, cs, p)
;;

let cleanup t = Bindings.scs_finish t.work

(* [scs_init] copies the data, the cone and the settings into the workspace,
   so the buffers built here must stay reachable until it returns and are not
   needed afterwards. *)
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

let check_p ~n = function
  | None -> Ok ()
  | Some (p : Csc.t) ->
    if p.nrows <> n || p.ncols <> n
    then invalid "p: expected %d x %d, got %d x %d" n n p.nrows p.ncols
    else if not (Csc.is_upper_triangular p)
    then invalid "p: has an entry below the diagonal"
    else Ok ()
;;

let setup ?(settings = default_settings) ~c ~(a : Csc.t) ~b ?p ~cone () =
  let* () = check_length "b" ~expected:a.nrows b in
  let* () = check_length "c" ~expected:a.ncols c in
  let* () = check_p ~n:a.ncols p in
  let d, d_bufs, m, n = to_scs_data ~a ?p ~b ~c () in
  let k, k_bufs = configure_cone cone in
  let stgs = configure_settings settings in
  let work = Bindings.scs_init (addr d) (addr k) (addr stgs) in
  ignore (Sys.opaque_identity (d, d_bufs, k, k_bufs, stgs));
  if is_null work
  then Error Init_failed
  else (
    let t = { work; n; m } in
    Gc.finalise (fun t -> cleanup t) t;
    Ok t)
;;

(* The finaliser on [t] frees the C workspace. Reading a field of [t] does not
   keep [t] alive, so without this a collection during the last operation on a
   solver could free the workspace while C is still using it. *)
let keeping_alive t f =
  let result = f () in
  ignore (Sys.opaque_identity t);
  result
;;

let extract_info info =
  { iter = getf info Bindings.Info.iter
  ; status = getf info Bindings.Info.status_val |> status_of_int
  ; pobj = getf info Bindings.Info.pobj
  ; dobj = getf info Bindings.Info.dobj
  ; setup_time = getf info Bindings.Info.setup_time
  ; solve_time = getf info Bindings.Info.solve_time
  }
;;

(* SCS writes the solution into the buffers it is given and only allocates
   when they are null. Passing OCaml-owned buffers on every call keeps all
   solution memory on the OCaml side: there is nothing for C to free. *)
let solve ?(warm_start = false) ?prev_sol t () =
  keeping_alive t
  @@ fun () ->
  let buffer len initial =
    match initial with
    | None -> Ok (CArray.make Bindings.scs_float ~initial:0.0 len)
    | Some v when Array.length v = len -> Ok (floats v |> fst)
    | Some v ->
      Error
        (Invalid_data
           (Printf.sprintf "prev_sol: expected length %d, got %d" len (Array.length v)))
  in
  let* x = buffer t.n (Option.map (fun (p : solution) -> p.x) prev_sol) in
  let* y = buffer t.m (Option.map (fun (p : solution) -> p.y) prev_sol) in
  let* s = buffer t.m (Option.map (fun (p : solution) -> p.s) prev_sol) in
  let solution = make Bindings.scs_solution in
  setf solution Bindings.Solution.x (CArray.start x);
  setf solution Bindings.Solution.y (CArray.start y);
  setf solution Bindings.Solution.s (CArray.start s);
  let info = make Bindings.scs_info in
  let status =
    Bindings.scs_solve t.work (addr solution) (addr info) (scs_int_of_bool warm_start)
    |> status_of_int
  in
  let solution =
    { x = CArray.to_list x |> Array.of_list
    ; y = CArray.to_list y |> Array.of_list
    ; s = CArray.to_list s |> Array.of_list
    }
  in
  match status with
  | Solved | Solved_inaccurate -> Ok (solution, extract_info info)
  | status -> Error (Solve_failed (status, solution))
;;

let update t ?b ?c () =
  keeping_alive t
  @@ fun () ->
  let* () = check_length_opt "b" ~expected:t.m b in
  let* () = check_length_opt "c" ~expected:t.n c in
  let b = Option.map floats b in
  let c = Option.map floats c in
  let exitflag = Bindings.scs_update t.work (Option.map snd b) (Option.map snd c) in
  ignore (Sys.opaque_identity (b, c));
  if exitflag = 0 then Ok () else exitflag |> fun s -> Error (Update_failed s)
;;
