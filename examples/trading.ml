(* Multi-period trading in the style of Boyd et al., "Multi-Period Trading via
   Convex Optimization": choose trades over a horizon to trade off forecast
   return against risk, a 3/2-power market-impact cost and a holding cost.
   Written with general atoms only; nothing here is specific to finance. *)

let assets = 3
let horizon = 4

let () =
  let open Cvx in
  let w = var_seq ~name:"w" (horizon + 1) assets in
  let z = var_seq ~name:"z" horizon assets in
  let w0 = param "w0" assets in
  let forecast =
    Array.init horizon (fun t -> param (Printf.sprintf "r%d" t) assets)
  in
  let sigma =
    Psd.of_factor ~diag:[| 0.02; 0.03; 0.01 |] [| [| 0.2; 0.1; 0.05 |] |]
  in
  let problem =
    let open Syntax in
    maximize
      (sum_for horizon (fun t ->
           dot_param forecast.(t) w.%(succ t)
           - (nonneg 5. * quad_form w.%(succ t) sigma)
           - (nonneg 0.05 * sum (power_abs z.%(t) 1.5))
           - (nonneg 0.001 * norm1 z.%(t))
           - (nonneg 0.01 * sum (neg_part w.%(succ t)))))
      ~subject_to:
        [
          w.%(0) == w0;
          for_all horizon (fun t ->
              [
                w.%(succ t) == w.%(t) + z.%(t);
                sum z.%(t) ==. 0.;
                norm1 w.%(succ t) <=. 2.;
              ]);
        ]
  in
  match compile ~solver:(Cvx_scs.solver ()) problem with
  | Error e -> prerr_endline (error_to_string e)
  | Ok compiled ->
      let holdings = ref [| 1.0; 0.0; 0.0 |] in
      let returns step t =
        Array.init assets (fun i ->
            0.01 *. Float.sin (float_of_int ((3 * (step + t)) + i)))
      in
      for step = 0 to 3 do
        let params =
          bind w0 !holdings
          :: List.init horizon (fun t -> bind forecast.(t) (returns step t))
        in
        match solve ~params compiled with
        | Error e -> prerr_endline (error_to_string e)
        | Ok sol ->
            let trade = Solution.value sol (get z 0) in
            Printf.printf "period %d  holdings [%s]  trade [%s]\n" step
              (String.concat "; "
                 (Array.to_list (Array.map (Printf.sprintf "%6.3f") !holdings)))
              (String.concat "; "
                 (Array.to_list (Array.map (Printf.sprintf "%6.3f") trade)));
            holdings := Solution.value sol (get w 1)
      done
