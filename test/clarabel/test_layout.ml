let () =
  let open Bindings in
  let found =
    Layout_check.mismatches
      ~defines:[ "FEATURE_SDP" ]
      ~header:"clarabel/clarabel.h"
      [ Struct csc; Struct cone; Struct settings; Struct solution ]
  in
  List.iter prerr_endline found;
  if found <> [] then exit 1
;;
