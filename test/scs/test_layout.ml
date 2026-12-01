let () =
  let open Bindings in
  let found =
    Layout_check.mismatches
      ~header:"scs/scs.h"
      [ Struct scs_matrix
      ; Struct scs_settings
      ; Struct scs_data
      ; Struct scs_cone
      ; Struct scs_solution
      ; Struct aa_stats
      ; Struct scs_info
      ]
  in
  List.iter prerr_endline found;
  if found <> [] then exit 1
;;
