(* Compares hand-written ctypes struct definitions with the installed C
   header. For each struct it compiles a C program that prints the struct's
   size and the offset and size of every field, and checks that ctypes computed
   the same numbers. A field the header does not have fails the C compile. *)

type any = Struct : _ Ctypes.structure Ctypes.typ -> any

type field =
  { name : string
  ; offset : int
  ; size : int
  }

let describe (Struct typ) =
  match typ with
  | Ctypes_static.Struct { tag; fields; _ } ->
    let field (Ctypes_static.BoxedField f) =
      { name = f.fname; offset = f.foffset; size = Ctypes.sizeof f.ftype }
    in
    tag, Ctypes.sizeof typ, List.map field fields
  | _ -> invalid_arg "Layout_check: not a struct"
;;

let c_program ~defines ~header structs =
  let b = Buffer.create 1024 in
  List.iter (Printf.bprintf b "#define %s\n") defines;
  Printf.bprintf b "#include <stdio.h>\n#include <stddef.h>\n#include <%s>\n" header;
  Buffer.add_string b "int main(void) {\n";
  List.iter
    (fun (tag, _, fields) ->
       Printf.bprintf b "  printf(\"%%zu\\n\", sizeof(%s));\n" tag;
       List.iter
         (fun f ->
            Printf.bprintf
              b
              "  printf(\"%%zu %%zu\\n\", offsetof(%s, %s), sizeof(((%s *)0)->%s));\n"
              tag
              f.name
              tag
              f.name)
         fields)
    structs;
  Buffer.add_string b "  return 0;\n}\n";
  Buffer.contents b
;;

let read_lines path = In_channel.with_open_text path In_channel.input_lines

(* Returns the mismatches, one message each. Empty means the layouts agree. *)
let mismatches ?(defines = []) ~header structs =
  let structs = List.map describe structs in
  let source = Filename.temp_file "layout" ".c" in
  let exe = Filename.temp_file "layout" ".exe" in
  let out = Filename.temp_file "layout" ".out" in
  Out_channel.with_open_text source (fun oc ->
    output_string oc (c_program ~defines ~header structs));
  let run cmd = if Sys.command cmd <> 0 then failwith ("failed: " ^ cmd) in
  run (Filename.quote_command "cc" [ source; "-o"; exe ]);
  run (Filename.quote_command exe ~stdout:out []);
  let lines = ref (read_lines out) in
  let next () =
    match !lines with
    | [] -> failwith "Layout_check: C program printed too little"
    | l :: rest ->
      lines := rest;
      l
  in
  List.concat_map
    (fun (tag, size, fields) ->
       let c_size = int_of_string (next ()) in
       let of_struct =
         if c_size = size
         then []
         else [ Printf.sprintf "%s: size %d in OCaml, %d in C" tag size c_size ]
       in
       of_struct
       @ List.filter_map
           (fun f ->
              let c_offset, c_fsize = Scanf.sscanf (next ()) "%d %d" (fun o s -> o, s) in
              if c_offset = f.offset && c_fsize = f.size
              then None
              else
                Some
                  (Printf.sprintf
                     "%s.%s: offset %d size %d in OCaml, offset %d size %d in C"
                     tag
                     f.name
                     f.offset
                     f.size
                     c_offset
                     c_fsize))
           fields)
    structs
;;
