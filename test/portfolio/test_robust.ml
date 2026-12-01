(* Risk at the worst covariance or the worst data within a set, against the
   worst case found directly. *)

open Portfolio

let scs =
  Cvx_scs.solver
    ~settings:{ Cvx_scs.default_settings with eps_abs = 1e-9; eps_rel = 1e-9 }
    ()

let ok = function
  | Ok x -> x
  | Error e -> Alcotest.failf "unexpected error: %s" (Cvx.error_to_string e)

let solved problem = Cvx.compile ~solver:scs problem |> Cvx.solve |> ok
let close = Alcotest.(check (float 1e-4))

(* Entry by entry between lower and upper. *)
let lower = [| [| 3.; -1. |]; [| -1.; 1.5 |] |]
let upper = [| [| 4.; 1. |]; [| 1.; 2. |] |]

let box_variance w =
  let measure = Risk.worst_case_variance_box ~lower ~upper (Cvx.vec w) in
  Cvx.Solution.objective
    (solved (Cvx.minimize measure.value ~subject_to:[ measure.subject_to ]))

(* The largest w'Sw over the positive semidefinite S in the box, found as
   that problem: linear in S. *)
let worst_in_box w =
  let open Cvx in
  let n = Array.length w in
  let s = Sym.var n in
  let outer = Array.map (fun wi -> Array.map (fun wj -> wi *. wj) w) w in
  let entry m = vec (Array.concat (Array.to_list m)) in
  Solution.objective
    (solved
       (maximize (Sym.dot outer s)
          ~subject_to:
            [
              Sym.psd s;
              ge (Sym.entries s) (entry lower);
              le (Sym.entries s) (entry upper);
            ]))

let test_box () =
  (* Long only, every entry is at its upper limit: (1, 1) [4 1; 1 2] (1, 1)'. *)
  close "long only" 8. (box_variance [| 1.; 1. |]);
  (* Long and short, the covariance is at its lower limit, -1:
     4 + 2 + 2. *)
  close "long and short" 8. (box_variance [| 1.; -1. |]);
  close "half of each" 2. (box_variance [| 0.5; 0.5 |]);
  List.iter
    (fun w ->
      close
        (Printf.sprintf "the worst in the box at (%g, %g)" w.(0) w.(1))
        (worst_in_box w) (box_variance w))
    [
      [| 1.; 1. |];
      [| 1.; -1. |];
      [| 0.3; 0.7 |];
      [| -0.2; 1.2 |];
      [| 2.; -1. |];
    ]

(* A box whose corners are not all covariance matrices: with variances of
   1 the covariance cannot reach 2, and the worst case stops at 1. *)
let test_box_cut_by_semidefiniteness () =
  let one = [| [| 1.; 0. |]; [| 0.; 1. |] |] in
  let wide = [| [| 1.; 2. |]; [| 2.; 1. |] |] in
  let measure =
    Risk.worst_case_variance_box ~lower:one ~upper:wide (Cvx.vec [| 1.; 1. |])
  in
  close "stops at a correlation of one" 4.
    (Cvx.Solution.objective
       (solved (Cvx.minimize measure.value ~subject_to:[ measure.subject_to ])))

(* The least worst-case variance. *)
let test_least_box_variance () =
  let open Cvx in
  let w = var 2 in
  let measure = Risk.worst_case_variance_box ~lower ~upper w in
  let sol =
    solved
      (minimize measure.value
         ~subject_to:[ measure.subject_to; Limit.budget w ])
  in
  let found = Solution.value sol w in
  close "is the worst case of what it found" (worst_in_box found)
    (Solution.objective sol);
  (* No other fully invested portfolio on a grid does better. *)
  for i = -10 to 30 do
    let a = float_of_int i /. 20. in
    Alcotest.(check bool)
      (Printf.sprintf "no better at %g" a)
      true
      (worst_in_box [| a; 1. -. a |] >= Solution.objective sol -. 1e-5)
  done

(* A covariance within a distance of an estimate, the distance weighting
   each entry by its own scale: the sum of (S_ij - E_ij)^2 / d_ij is at most
   the radius squared. *)
let estimate = [| [| 0.1; 0.02 |]; [| 0.02; 0.1 |] |]

let diagonal d =
  Cvx.psd
    (Array.init 4 (fun i -> Array.init 4 (fun j -> if i = j then d.(i) else 0.)))

let ellipsoid_variance ~radius d w =
  let measure =
    Risk.worst_case_variance_ellipsoid (Cvx.psd estimate) ~radius
      ~shape:(diagonal d) (Cvx.vec w)
  in
  Cvx.Solution.objective
    (solved (Cvx.minimize measure.value ~subject_to:[ measure.subject_to ]))

(* The same worst case found directly, over the matrices themselves. *)
let worst_in_ellipsoid ~radius d w =
  let open Cvx in
  let s = Sym.var 2 in
  let outer = Array.map (fun wi -> Array.map (fun wj -> wi *. wj) w) w in
  let scaled =
    mul
      (mat
         (Array.init 4 (fun i ->
              Array.init 4 (fun j ->
                  if i = j then 1. /. Float.sqrt d.(i) else 0.))))
      (sub (Sym.entries s) (vec (Array.concat (Array.to_list estimate))))
  in
  Solution.objective
    (solved
       (maximize (Sym.dot outer s)
          ~subject_to:[ Sym.psd s; le (norm2 scaled) (const radius) ]))

let quadratic m w =
  let acc = ref 0. in
  Array.iteri
    (fun i wi ->
      Array.iteri (fun j wj -> acc := !acc +. (wi *. m.(i).(j) *. wj)) w)
    w;
  !acc

let test_ellipsoid () =
  let points =
    [ [| 1.; 1. |]; [| 1.; -1. |]; [| 0.3; 0.7 |]; [| -0.2; 1.2 |] ]
  in
  (* Every entry on the same scale: the worst change is along ww', and the
     variance grows by the radius times |w|^2. *)
  List.iter
    (fun w ->
      close
        (Printf.sprintf "plain distance at (%g, %g)" w.(0) w.(1))
        (quadratic estimate w
        +. (0.05 *. quadratic [| [| 1.; 0. |]; [| 0.; 1. |] |] w))
        (ellipsoid_variance ~radius:0.05 [| 1.; 1.; 1.; 1. |] w))
    points;
  (* The variances known better than the covariance. *)
  let d = [| 0.25; 4.; 4.; 0.25 |] in
  List.iter
    (fun w ->
      close
        (Printf.sprintf "the worst in the ellipsoid at (%g, %g)" w.(0) w.(1))
        (worst_in_ellipsoid ~radius:0.02 d w)
        (ellipsoid_variance ~radius:0.02 d w))
    points;
  (* A covariance so loosely known that the worst change would leave the
     matrix indefinite: only covariance matrices count, and the worst case is
     less than the distance alone allows. *)
  let d = [| 1.; 9.; 9.; 1. |] and w = [| 1.; -1. |] and radius = 0.1 in
  let free =
    quadratic estimate w
    +. (radius *. Float.sqrt (d.(0) +. d.(1) +. d.(2) +. d.(3)))
  in
  let worst = worst_in_ellipsoid ~radius d w in
  close "cut by semidefiniteness" worst (ellipsoid_variance ~radius d w);
  Alcotest.(check bool)
    (Printf.sprintf "less than the distance alone allows: %g against %g" worst
       free)
    true
    (worst < free -. 1e-3)

(* Scenarios known to within a distance: the worst data moves every row
   along w, in the direction that row already has. *)
let returns = [| [| 0.1; 0. |]; [| -0.2; 0.05 |]; [| 0.3; 0.1 |] |]

let test_worst_case_data () =
  let w = [| 0.6; 0.4 |] and radius = 0.05 in
  let product =
    Array.map (fun row -> (row.(0) *. w.(0)) +. (row.(1) *. w.(1))) returns
  in
  let norm v = Float.sqrt (Array.fold_left (fun s x -> s +. (x *. x)) 0. v) in
  let moved =
    Array.mapi
      (fun t row ->
        Array.mapi
          (fun i r ->
            r +. (radius *. product.(t) /. norm product *. w.(i) /. norm w))
          row)
      returns
  in
  let at_the_worst =
    norm (Array.map (fun row -> (row.(0) *. w.(0)) +. (row.(1) *. w.(1))) moved)
    /. Float.sqrt 3.
  in
  let value e = (Cvx.evaluate e).(0) in
  close "reached by data at that distance" at_the_worst
    (value (Risk.worst_case_volatility returns ~radius (Cvx.vec w)));
  close "no distance, the root mean square"
    (norm product /. Float.sqrt 3.)
    (value (Risk.worst_case_volatility returns ~radius:0. (Cvx.vec w)));
  (* Minimized, it spreads the weights more than the data alone would. *)
  let open Cvx in
  let x = var 2 in
  let least radius =
    Solution.value
      (solved
         (minimize
            (Risk.worst_case_volatility returns ~radius x)
            ~subject_to:[ Limit.budget x ]))
      x
  in
  let plain = least 0. and robust = least 10. in
  Alcotest.(check bool)
    "plain is uneven" true
    (Float.abs (plain.(0) -. 0.5) > 0.1);
  Alcotest.(check bool)
    "with a large distance, nearly even" true
    (Float.abs (robust.(0) -. 0.5) < 0.02)

let raises f =
  match f () with _ -> false | exception Invalid_argument _ -> true

let test_inputs () =
  let rejected name f = Alcotest.(check bool) name true (raises f) in
  let w = Cvx.var 2 in
  rejected "limits of another size" (fun () ->
      Risk.worst_case_variance_box ~lower:[| [| 1. |] |] ~upper:[| [| 2. |] |] w);
  rejected "limits that are not symmetric" (fun () ->
      Risk.worst_case_variance_box ~lower
        ~upper:[| [| 4.; 1. |]; [| 2.; 2. |] |]
        w);
  rejected "a lower limit above the upper" (fun () ->
      Risk.worst_case_variance_box ~lower:upper ~upper:lower w);
  rejected "a shape of another size" (fun () ->
      Risk.worst_case_variance_ellipsoid (Cvx.psd estimate) ~radius:0.1
        ~shape:(Cvx.psd estimate) w);
  rejected "an estimate of another size" (fun () ->
      Risk.worst_case_variance_ellipsoid (Cvx.psd [| [| 1. |] |]) ~radius:0.1
        ~shape:(diagonal [| 1.; 1.; 1.; 1. |])
        w);
  rejected "a negative radius" (fun () ->
      Risk.worst_case_variance_ellipsoid (Cvx.psd estimate) ~radius:(-0.1)
        ~shape:(diagonal [| 1.; 1.; 1.; 1. |])
        w);
  rejected "a negative distance" (fun () ->
      Risk.worst_case_volatility returns ~radius:(-1.) w)

let () =
  let case name f = Alcotest.test_case name `Quick f in
  Alcotest.run "Robust"
    [
      ( "covariance in a box",
        [
          case "against the worst in the box" test_box;
          case "cut by semidefiniteness" test_box_cut_by_semidefiniteness;
          case "least worst-case variance" test_least_box_variance;
        ] );
      ( "covariance in an ellipsoid",
        [ case "against the worst in the ellipsoid" test_ellipsoid ] );
      ("data within a distance", [ case "worst case" test_worst_case_data ]);
      ("inputs", [ case "rejected" test_inputs ]);
    ]
