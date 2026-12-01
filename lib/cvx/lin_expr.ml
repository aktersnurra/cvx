(* Affine vector expressions over solver columns, with parameters.

   A row is

     sum_j c_j x_j  +  sum_j (c * p) x_j  +  const  +  sum (c * p)

   where the x_j are solver columns and each p is one entry of a parameter.
   Repeated columns in a row are allowed and mean their sum. *)

type pref =
  { param : int
  ; index : int
  }

type row =
  { vars : (int * float) list
  ; pvars : (int * pref * float) list
  ; const : float
  ; pconst : (pref * float) list
  }

type t = row array

let zero_row = { vars = []; pvars = []; const = 0.0; pconst = [] }
let const_row c = { zero_row with const = c }
let var_row col = { zero_row with vars = [ col, 1.0 ] }

(* [b]'s terms are pushed onto [a]'s, so adding a short row to a long
   accumulator costs the length of the short one. *)
let add_row a b =
  { vars = List.rev_append b.vars a.vars
  ; pvars = List.rev_append b.pvars a.pvars
  ; const = a.const +. b.const
  ; pconst = List.rev_append b.pconst a.pconst
  }
;;

let scale_row k r =
  { vars = List.map (fun (j, c) -> j, k *. c) r.vars
  ; pvars = List.map (fun (j, p, c) -> j, p, k *. c) r.pvars
  ; const = k *. r.const
  ; pconst = List.map (fun (p, c) -> p, k *. c) r.pconst
  }
;;

let neg_row = scale_row (-1.0)
let sub_row a b = add_row a (neg_row b)
let sum_rows rows = List.fold_left add_row zero_row rows
let of_var ~offset ~dim : t = Array.init dim (fun i -> var_row (offset + i))
let of_const c : t = Array.map const_row c

let of_param ~id ~dim : t =
  Array.init dim (fun index -> { zero_row with pconst = [ { param = id; index }, 1.0 ] })
;;

let add (a : t) (b : t) : t = Array.map2 add_row a b
let neg (a : t) : t = Array.map neg_row a
let scale k (a : t) : t = Array.map (scale_row k) a

(* The same row with one term per column and per parameter entry. A row that
   is a combination of many rows over the same columns, such as the sum of a
   thousand scenario returns, otherwise carries a term for every one of them
   into everything built on it. *)
let merged (r : row) : row =
  let collect terms =
    let totals = Hashtbl.create 16 in
    let order = ref [] in
    List.iter
      (fun (key, c) ->
         match Hashtbl.find_opt totals key with
         | Some total -> total := !total +. c
         | None ->
           Hashtbl.add totals key (ref c);
           order := key :: !order)
      terms;
    List.rev_map (fun key -> key, !(Hashtbl.find totals key)) !order
  in
  { vars = collect r.vars
  ; pvars =
      List.map
        (fun ((j, p), c) -> j, p, c)
        (collect (List.map (fun (j, p, c) -> (j, p), c) r.pvars))
  ; const = r.const
  ; pconst = collect r.pconst
  }
;;

(* Row i of the result is sum_k m_ik * e_k. *)
let apply (m : (int * float) list array) (e : t) : t =
  Array.map
    (fun entries ->
       let row =
         List.fold_left
           (fun acc (k, c) -> add_row acc (scale_row c e.(k)))
           zero_row
           entries
       in
       match entries with
       | [] | [ _ ] -> row
       | _ -> merged row)
    m
;;

(* Row i of the result is e_0 + ... + e_i, each formed from the one before. *)
let running_sums (e : t) : t =
  let total = ref zero_row in
  Array.map
    (fun row ->
       total := merged (add_row !total row);
       !total)
    e
;;

exception Not_affine of string

(* p * r for one parameter entry p, where r has no parameter. *)
let scale_param_row (p : pref) (r : row) : row =
  if r.pvars <> [] || r.pconst <> [] then raise (Not_affine "a product of two parameters");
  { vars = []
  ; pvars = List.map (fun (j, c) -> j, p, c) r.vars
  ; const = 0.0
  ; pconst = [ p, r.const ]
  }
;;

(* sum_k p_k * x_k, where p has no solver columns. *)
let dot_param (p : t) (x : t) : row =
  let term acc p x =
    if p.vars <> [] || p.pvars <> []
    then raise (Not_affine "dot_param: the first argument contains a variable");
    if x.pvars <> [] || (x.pconst <> [] && p.pconst <> [])
    then raise (Not_affine "dot_param: a product of two parameters");
    let scaled = scale_row p.const x in
    let by_param =
      List.concat_map
        (fun (pr, pc) -> List.map (fun (j, c) -> j, pr, pc *. c) x.vars)
        p.pconst
    in
    let const_by_param = List.map (fun (pr, pc) -> pr, pc *. x.const) p.pconst in
    add_row
      acc
      { scaled with
        pvars = List.rev_append by_param scaled.pvars
      ; pconst = List.rev_append const_by_param scaled.pconst
      }
  in
  let acc = ref zero_row in
  Array.iteri (fun k pk -> acc := term !acc pk x.(k)) p;
  !acc
;;
