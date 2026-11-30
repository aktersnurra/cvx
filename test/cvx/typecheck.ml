(* Type-checks OCaml source in-process against the compiled interface of the
   real library, with [Cvx] open. Nothing is run: only the types matter. *)

let type_structure scope source =
  let structure = Parse.implementation (Lexing.from_string source) in
  let _, _, _, _, scope = Typemod.type_structure scope structure in
  scope

let scope = ref None

(* [cmi_dir] holds cvx.cmi. *)
let init ~cmi_dir =
  ignore (Warnings.parse_options false "-a");
  Clflags.include_dirs := [ cmi_dir ];
  Compmisc.init_path ();
  scope := Some (type_structure (Compmisc.initial_env ()) "open Cvx")

let type_checks source =
  let scope =
    match !scope with Some s -> s | None -> failwith "Typecheck.init not called"
  in
  match type_structure scope source with
  | _ -> true
  | exception (Typecore.Error _ | Typemod.Error _ | Typetexp.Error _) -> false
