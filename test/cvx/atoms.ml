(* Every atom of the library with the curvature class it claims.

   Two tests read this table. The numerical test checks that each atom really
   has the claimed class. The curvature bridge checks that the atom's type in
   cvx.mli is the one the Lean model assigns to that class. *)

type shape =
  | Affine
  | Convex
  | Concave

type mono =
  | Incr
  | Decr
  | Nonmono

type domain =
  | Reals
  | Positive

type numeric =
  { domain : domain
  ; value : float array -> float (* the atom at a point, summed *)
  ; problem : float array -> Cvx.Problem.t * (Cvx.Solution.t -> float)
    (* A problem that can only be solved through the atom's graph form, and
         how to read its optimum, which must equal [value]. The optimum is a
         separate variable s bounded by the atom, because the objective of a
         solution is evaluated from the expression and would be exact even if
         the graph form were wrong. *)
  }

type t =
  { name : string
  ; shape : shape
  ; mono : mono
  ; source : string -> string (* OCaml source applying the atom *)
  ; numeric : numeric option
  }

let value e = (Cvx.evaluate (Cvx.sum e)).(0)
let app name e = Printf.sprintf "(%s %s)" name e

let convex ?(domain = Reals) ?source name mono f =
  { name
  ; shape = Convex
  ; mono
  ; source = Option.value source ~default:(app name)
  ; numeric =
      Some
        { domain
        ; value = (fun x -> value (f x))
        ; problem =
            (fun x ->
              let s = Cvx.var 1 in
              ( Cvx.minimize s ~subject_to:[ Cvx.le (Cvx.sum (f x)) s ]
              , fun sol -> (Cvx.Solution.value sol s).(0) ))
        }
  }
;;

let concave ?(domain = Reals) ?source name mono f =
  { name
  ; shape = Concave
  ; mono
  ; source = Option.value source ~default:(app name)
  ; numeric =
      Some
        { domain
        ; value = (fun x -> value (f x))
        ; problem =
            (fun x ->
              let s = Cvx.var 1 in
              ( Cvx.maximize s ~subject_to:[ Cvx.le s (Cvx.sum (f x)) ]
              , fun sol -> (Cvx.Solution.value sol s).(0) ))
        }
  }
;;

let linear name mono source = { name; shape = Affine; mono; source; numeric = None }

(* The last entry is the denominator, the rest the numerator. *)
let split x =
  let n = Array.length x - 1 in
  Array.sub x 0 (Stdlib.max n 1), x.(n)
;;

let all =
  let open Cvx in
  [ convex "abs" Nonmono (fun x -> abs (vec x))
  ; convex "norm1" Nonmono (fun x -> norm1 (vec x))
  ; convex "norm2" Nonmono (fun x -> norm2 (vec x))
  ; convex "norm_inf" Nonmono (fun x -> norm_inf (vec x))
  ; convex "sum_squares" Nonmono (fun x -> sum_squares (vec x))
  ; convex
      "quad_form"
      Nonmono
      ~source:(fun e -> Printf.sprintf "(quad_form %s (psd [| [| 1. |] |]))" e)
      (fun x ->
         let n = Array.length x in
         (* 2I + 11' *)
         quad_form (vec x) (Psd.of_factor ~diag:(Array.make n 2.0) [| Array.make n 1.0 |]))
  ; convex
      "power"
      Nonmono
      ~domain:Positive
      ~source:(fun e -> Printf.sprintf "(power %s 2.5)" e)
      (fun x -> power (vec x) 2.5)
  ; convex
      "quad_over_lin (numerator)"
      Nonmono
      ~domain:Positive
      ~source:(fun e -> Printf.sprintf "(quad_over_lin %s (const 1.))" e)
      (fun x ->
         let num, den = split x in
         quad_over_lin (vec num) (const den))
  ; convex
      "quad_over_lin (denominator)"
      Decr
      ~domain:Positive
      ~source:(fun e -> Printf.sprintf "(quad_over_lin (const 1.) (sum %s))" e)
      (fun x -> quad_over_lin (const 1.0) (sum (vec x)))
  ; convex
      "rel_entr"
      Nonmono
      ~domain:Positive
      ~source:(fun e -> Printf.sprintf "(rel_entr %s (const 1.))" e)
      (fun x ->
         let num, den = split x in
         rel_entr (vec num) (const den))
  ; convex
      "rel_entr (second argument)"
      Nonmono
      ~domain:Positive
      ~source:(fun e -> Printf.sprintf "(rel_entr (const 1.) %s)" e)
      (fun x -> rel_entr (const 2.0) (vec x))
  ; convex
      "power_abs"
      Nonmono
      ~source:(fun e -> Printf.sprintf "(power_abs %s 1.5)" e)
      (fun x -> power_abs (vec x) 1.5)
  ; convex
      "inv_power"
      Decr
      ~domain:Positive
      ~source:(fun e -> Printf.sprintf "(inv_power %s 0.5)" e)
      (fun x -> inv_power (vec x) 0.5)
  ; convex
      "power_pos"
      Incr
      ~source:(fun e -> Printf.sprintf "(power_pos %s 3.)" e)
      (fun x -> power_pos (vec x) 3.)
  ; convex "sum_squares_pos" Incr (fun x -> sum_squares_pos (vec x))
  ; convex "log_sum_exp" Incr (fun x -> log_sum_exp (vec x))
  ; convex
      "sum_largest"
      Incr
      ~source:(fun e -> Printf.sprintf "(sum_largest %s 2)" e)
      (fun x -> sum_largest (vec x) 2)
  ; convex "exp" Incr (fun x -> exp (vec x))
  ; convex "max" Incr (fun x -> max (vec x))
  ; convex "pos" Incr (fun x -> pos (vec x))
  ; convex "neg_part" Decr (fun x -> neg_part (vec x))
  ; concave "log" Incr ~domain:Positive (fun x -> log (vec x))
  ; concave "sqrt" Incr ~domain:Positive (fun x -> sqrt (vec x))
  ; concave "geo_mean" Incr ~domain:Positive (fun x -> geo_mean (vec x))
  ; concave "min" Incr (fun x -> min (vec x))
  ; concave "entr" Nonmono ~domain:Positive (fun x -> entr (vec x))
  ; concave
      "neg of exp"
      Decr
      ~source:(fun e -> Printf.sprintf "(neg (exp %s))" e)
      (fun x -> neg (exp (vec x)))
  ; linear "sum" Incr (app "sum")
  ; linear "cumsum" Incr (app "cumsum")
  ; linear "index" Incr (fun e -> Printf.sprintf "(index %s 0)" e)
  ; linear "slice" Incr (fun e -> Printf.sprintf "(slice %s ~pos:0 ~len:1)" e)
  ; linear "concat" Incr (fun e -> Printf.sprintf "(concat [ %s ])" e)
  ; linear "scale_nonneg" Incr (fun e -> Printf.sprintf "(scale_nonneg (nonneg 2.) %s)" e)
  ; linear "neg of sum" Decr (fun e -> Printf.sprintf "(neg (sum %s))" e)
  ; linear "scale" Nonmono (fun e -> Printf.sprintf "(scale 2. %s)" e)
  ; linear "mul" Nonmono (fun e -> Printf.sprintf "(mul (mat [| [| 1. |] |]) %s)" e)
  ; linear "dot" Nonmono (fun e -> Printf.sprintf "(dot [| 1. |] %s)" e)
  ; linear "dot_param" Nonmono (fun e ->
      Printf.sprintf "(dot_param (param \"p\" 1) %s)" e)
  ; linear "affine" Nonmono (app "affine")
  ]
;;

let of_class shape mono = List.filter (fun a -> a.shape = shape && a.mono = mono) all
