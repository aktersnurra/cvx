(* Type-checks OCaml source in-process against the compiled interface of the
   real library, with [Cvx] open. Nothing is run: only the types matter. *)

let type_structure scope source =
  let structure = Parse.implementation (Lexing.from_string source) in
  let _, _, _, _, scope = Typemod.type_structure scope structure in
  scope

let scope = ref None

(* [cmi_dirs] hold cvx.cmi and the interface of anything else the sources
   use. *)
let init ~cmi_dirs =
  ignore (Warnings.parse_options false "-a");
  Clflags.include_dirs := cmi_dirs;
  Compmisc.init_path ();
  scope := Some (type_structure (Compmisc.initial_env ()) "open Cvx")

(* [None] when the source type-checks, otherwise the compiler's message. *)
let type_error source =
  let scope =
    match !scope with
    | Some s -> s
    | None -> failwith "Typecheck.init not called"
  in
  match type_structure scope source with
  | _ -> None
  | exception ((Typecore.Error _ | Typemod.Error _ | Typetexp.Error _) as e)
    -> (
      match Location.error_of_exn e with
      | Some (`Ok report) ->
          Some (Format.asprintf "%a" Location.print_report report)
      | _ -> Some (Printexc.to_string e))

let type_checks source = type_error source = None
