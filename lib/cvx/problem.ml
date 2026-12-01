type sense =
  | Minimize
  | Maximize

type constr =
  | Le of
      { id : int
      ; name : string option
      ; lhs : Expr.t
      ; rhs : Expr.t
      }
  | Eq of
      { id : int
      ; name : string option
      ; lhs : Expr.t
      ; rhs : Expr.t
      }
  | All of constr list

type t =
  { sense : sense
  ; objective : Expr.t
  ; constraints : constr list
  }

let rec flatten = function
  | All cs -> List.concat_map flatten cs
  | c -> [ c ]
;;

let exprs t =
  t.objective
  :: List.concat_map
       (fun c ->
          match c with
          | Le { lhs; rhs; _ } | Eq { lhs; rhs; _ } -> [ lhs; rhs ]
          | All _ -> [])
       (List.concat_map flatten t.constraints)
;;

let show_constr = function
  | (Le { name; lhs; rhs; _ } | Eq { name; lhs; rhs; _ }) as c ->
    let op =
      match c with
      | Le _ -> "<="
      | _ -> "=="
    in
    let label =
      match name with
      | Some n -> n ^ ": "
      | None -> ""
    in
    Printf.sprintf "%s%s %s %s" label (Expr.show lhs) op (Expr.show rhs)
  | All _ -> ""
;;

let pp ppf t =
  let sense =
    match t.sense with
    | Minimize -> "minimize"
    | Maximize -> "maximize"
  in
  Format.fprintf ppf "@[<v>%s  %s" sense (Expr.show t.objective);
  (match List.concat_map flatten t.constraints with
   | [] -> ()
   | cs ->
     Format.fprintf ppf "@,subject to";
     List.iter (fun c -> Format.fprintf ppf "@,  %s" (show_constr c)) cs);
  Format.fprintf ppf "@]"
;;
