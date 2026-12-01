type status = Optimal | Optimal_inaccurate

type failure =
  | Infeasible of float array option
  | Unbounded
  | Iteration_limit
  | Failed of string

type raw = { x : float array; y : float array; status : status }

module type S = sig
  type t

  val name : string
  val supports : Cone_program.t -> bool
  val setup : Cone_program.t -> (t, string) result
  val used : t -> string

  val update :
    t ->
    ?p:Sparse.Csc.t ->
    ?q:float array ->
    ?a:Sparse.Csc.t ->
    ?b:float array ->
    unit ->
    (unit, string) result

  val solve : ?warm_start:raw -> t -> (raw, failure) result
end

type t = (module S)

let name (module M : S) = M.name

let first_supported (solvers : t list) : t =
  (module struct
    type t = Instance : (module S with type t = 'a) * 'a -> t

    let name =
      Printf.sprintf "first of [%s]"
        (String.concat "; " (List.map name solvers))

    let supports program =
      List.exists (fun (module M : S) -> M.supports program) solvers

    let setup program =
      match
        List.find_opt (fun (module M : S) -> M.supports program) solvers
      with
      | None -> Error (name ^ ": no solver supports this program")
      | Some (module M) ->
          Result.map (fun w -> Instance ((module M), w)) (M.setup program)

    let used (Instance ((module M), w)) = M.used w

    let update (Instance ((module M), w)) ?p ?q ?a ?b () =
      M.update w ?p ?q ?a ?b ()

    let solve ?warm_start (Instance ((module M), w)) = M.solve ?warm_start w
  end)
