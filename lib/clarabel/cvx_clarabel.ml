open Ctypes
open Cvx
module Csc = Cvx.Sparse.Csc

type settings =
  { max_iter : int
  ; time_limit : float
  ; verbose : bool
  ; tol_gap_abs : float
  ; tol_gap_rel : float
  ; tol_feas : float
  }

let default_settings =
  let s = Bindings.default_settings () in
  { max_iter = Unsigned.UInt32.to_int (getf s Bindings.Settings.max_iter)
  ; time_limit = getf s Bindings.Settings.time_limit
  ; verbose = false
  ; tol_gap_abs = getf s Bindings.Settings.tol_gap_abs
  ; tol_gap_rel = getf s Bindings.Settings.tol_gap_rel
  ; tol_feas = getf s Bindings.Settings.tol_feas
  }
;;

let c_settings settings =
  let s = Bindings.default_settings () in
  setf s Bindings.Settings.max_iter (Unsigned.UInt32.of_int settings.max_iter);
  setf s Bindings.Settings.time_limit settings.time_limit;
  setf s Bindings.Settings.verbose settings.verbose;
  setf s Bindings.Settings.tol_gap_abs settings.tol_gap_abs;
  setf s Bindings.Settings.tol_gap_rel settings.tol_gap_rel;
  setf s Bindings.Settings.tol_feas settings.tol_feas;
  s
;;

(* Where each row of the program goes. Only the rows of a semidefinite cone
   move: the program has a matrix's lower triangle column by column, and
   Clarabel wants the upper triangle column by column. Entry (i, j) of the
   lower triangle, i >= j, is entry (j, i) of the upper. *)
let row_places (cones : Cone_program.cones) =
  let place = Array.init (Cone_program.rows cones) Fun.id in
  let before_psd = List.fold_left ( + ) (cones.zero + cones.nonneg) cones.soc in
  ignore
    (List.fold_left
       (fun start n ->
          let k = ref start in
          for j = 0 to n - 1 do
            for i = j to n - 1 do
              place.(!k) <- start + (i * (i + 1) / 2) + j;
              incr k
            done
          done;
          !k)
       before_psd
       cones.psd);
  place
;;

let placed_matrix place (a : Csc.t) =
  let entries = ref [] in
  for j = 0 to a.ncols - 1 do
    for k = a.col_pointers.(j) to a.col_pointers.(j + 1) - 1 do
      entries := (place.(a.row_indices.(k)), j, a.values.(k)) :: !entries
    done
  done;
  Csc.of_triplets ~nrows:a.nrows ~ncols:a.ncols !entries
;;

let placed place v =
  let out = Array.make (Array.length v) 0.0 in
  Array.iteri (fun k x -> out.(place.(k)) <- x) v;
  out
;;

let carray typ of_value arr =
  let ca = CArray.make typ (Array.length arr) in
  Array.iteri (fun i v -> CArray.set ca i (of_value v)) arr;
  ca
;;

let sizes = carray size_t Unsigned.Size_t.of_int
let doubles = carray double Fun.id

(* The struct points into the buffers of the second component, which must
   stay reachable while Clarabel reads it. *)
let c_matrix (m : Csc.t) =
  let colptr = sizes m.col_pointers
  and rowval = sizes m.row_indices
  and nzval = doubles m.values in
  let c = make Bindings.csc in
  setf c Bindings.Csc.m (Unsigned.Size_t.of_int m.nrows);
  setf c Bindings.Csc.n (Unsigned.Size_t.of_int m.ncols);
  setf c Bindings.Csc.colptr (CArray.start colptr);
  setf c Bindings.Csc.rowval (CArray.start rowval);
  setf c Bindings.Csc.nzval (CArray.start nzval);
  c, (colptr, rowval, nzval)
;;

let c_cones (cones : Cone_program.cones) =
  let counted tag n = tag, `Count n in
  let all =
    List.concat
      [ (if cones.zero > 0 then [ counted Bindings.Cone.zero cones.zero ] else [])
      ; (if cones.nonneg > 0
         then [ counted Bindings.Cone.nonnegative cones.nonneg ]
         else [])
      ; List.map (counted Bindings.Cone.second_order) cones.soc
      ; List.map (counted Bindings.Cone.psd_triangle) cones.psd
      ; List.init cones.exp (fun _ -> counted Bindings.Cone.exponential 0)
      ; List.map (fun alpha -> Bindings.Cone.power, `Power alpha) cones.power
      ]
  in
  let out = CArray.make Bindings.cone (List.length all) in
  List.iteri
    (fun k (tag, payload) ->
       let c = CArray.get out k in
       setf c Bindings.Cone.tag tag;
       let first = to_voidp (c @. Bindings.Cone.first) in
       (match payload with
        | `Count n -> from_voidp size_t first <-@ Unsigned.Size_t.of_int n
        | `Power alpha -> from_voidp double first <-@ alpha);
       CArray.set out k c)
    all;
  out
;;

let solver ?(settings = default_settings) () : Solver.t =
  (module struct
    (* The program is kept, and set up again in Clarabel when its data
       change. *)
    type t =
      { mutable work : unit ptr
      ; mutable p : Csc.t
      ; mutable q : float array
      ; mutable a : Csc.t
      ; mutable b : float array
      ; cones : Cone_program.cones
      ; place : int array
      }

    let name = "Clarabel"
    let supports _ = true
    let used _ = name

    (* Clarabel copies everything it is given. *)
    let create ~place ~cones ~p ~q ~a ~b =
      let p_mat, p_bufs = c_matrix p
      and a_mat, a_bufs = c_matrix (placed_matrix place a) in
      let q_buf = doubles q
      and b_buf = doubles (placed place b) in
      let k = c_cones cones in
      let s = c_settings settings in
      let work =
        Bindings.solver_new
          (addr p_mat)
          (CArray.start q_buf)
          (addr a_mat)
          (CArray.start b_buf)
          (Unsigned.Size_t.of_int (CArray.length k))
          (CArray.start k)
          (addr s)
      in
      ignore (Sys.opaque_identity (p_mat, p_bufs, a_mat, a_bufs, q_buf, b_buf, k, s));
      if is_null work then Error "Clarabel: setup failed" else Ok work
    ;;

    let setup (program : Cone_program.t) =
      let { Cone_program.p; q; a; b; cones } = program in
      let place = row_places cones in
      create ~place ~cones ~p ~q ~a ~b
      |> Result.map (fun work ->
        let t = { work; p; q; a; b; cones; place } in
        Gc.finalise (fun t -> Bindings.solver_free t.work) t;
        t)
    ;;

    let update t ?p ?q ?a ?b () =
      let or_current current = Option.value ~default:current in
      let p = or_current t.p p
      and q = or_current t.q q
      and a = or_current t.a a
      and b = or_current t.b b in
      create ~place:t.place ~cones:t.cones ~p ~q ~a ~b
      |> Result.map (fun work ->
        Bindings.solver_free t.work;
        t.work <- work;
        t.p <- p;
        t.q <- q;
        t.a <- a;
        t.b <- b)
    ;;

    let solve ?warm_start:_ t : (Solver.raw, Solver.failure) result =
      Bindings.solver_solve t.work;
      let sol = Bindings.solver_solution t.work in
      let read pointer length =
        let n = Unsigned.Size_t.to_int (getf sol length) in
        CArray.to_list (CArray.from_ptr (getf sol pointer) n) |> Array.of_list
      in
      let x = read Bindings.Solution.x Bindings.Solution.x_length in
      let z = read Bindings.Solution.z Bindings.Solution.z_length in
      let y = Array.map (fun k -> z.(k)) t.place in
      (* The finaliser on [t] frees the workspace the solution was read
         from; see [keeping_alive] in lib/scs/scs.ml. *)
      ignore (Sys.opaque_identity t);
      match getf sol Bindings.Solution.status with
      | 1 -> Ok { x; y }
      | 2 -> Error (Infeasible (Some y))
      | 3 -> Error Unbounded
      (* Almost solved: the reduced tolerances are met. *)
      | 4 -> Error (Iteration_limit (Some { x; y }))
      (* Almost infeasible either way, out of iterations, out of time. *)
      | 5 | 6 | 7 | 8 -> Error (Iteration_limit None)
      | 9 -> Error (Failed "Clarabel: numerical error")
      | 10 -> Error (Failed "Clarabel: insufficient progress")
      | status -> Error (Failed (Printf.sprintf "Clarabel: status %d" status))
    ;;
  end)
;;
