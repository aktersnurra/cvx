type t = { dim : int; factor : (int * float) list array }

let dim t = t.dim
let factor t = t.factor
let fail fmt = Printf.ksprintf invalid_arg ("Psd." ^^ fmt)

let check_square name m =
  let n = Array.length m in
  if n = 0 then fail "%s: empty matrix" name;
  Array.iteri
    (fun i row ->
      if Array.length row <> n then
        fail "%s: row %d has %d entries in a matrix with %d rows" name i
          (Array.length row) n;
      Array.iteri
        (fun j v ->
          if not (Float.is_finite v) then
            fail "%s: entry (%d, %d) is not finite" name i j)
        row)
    m;
  n

let sparse_row row =
  let entries = ref [] in
  for j = Array.length row - 1 downto 0 do
    if row.(j) <> 0.0 then entries := (j, row.(j)) :: !entries
  done;
  !entries

(* Cholesky with diagonal pivoting. Each step takes the largest remaining
   diagonal entry d at index p and emits the row a_p / sqrt d, then subtracts
   that row's outer product. It stops when the remainder is zero to within
   the tolerance, so a singular matrix yields fewer rows than its dimension. *)
let of_matrix m =
  let n = check_square "of_matrix" m in
  let scale =
    Array.fold_left
      (Array.fold_left (fun acc v -> Float.max acc (Float.abs v)))
      0.0 m
  in
  let tol = 1e-10 *. scale in
  for i = 0 to n - 1 do
    for j = i + 1 to n - 1 do
      if Float.abs (m.(i).(j) -. m.(j).(i)) > tol then
        fail "of_matrix: not symmetric at (%d, %d): %g and %g" i j
          m.(i).(j)
          m.(j).(i)
    done
  done;
  let a =
    Array.init n (fun i ->
        Array.init n (fun j -> 0.5 *. (m.(i).(j) +. m.(j).(i))))
  in
  let rows = ref [] in
  let finished = ref false in
  while not !finished do
    let p = ref 0 in
    for i = 1 to n - 1 do
      if a.(i).(i) > a.(!p).(!p) then p := i
    done;
    let d = a.(!p).(!p) in
    if d > tol then begin
      let root = Float.sqrt d in
      let row = Array.map (fun v -> v /. root) a.(!p) in
      for i = 0 to n - 1 do
        for j = 0 to n - 1 do
          a.(i).(j) <- a.(i).(j) -. (row.(i) *. row.(j))
        done
      done;
      (* Exact zeros, so the pivot is not chosen again. *)
      for j = 0 to n - 1 do
        a.(!p).(j) <- 0.0;
        a.(j).(!p) <- 0.0
      done;
      rows := sparse_row row :: !rows
    end
    else finished := true
  done;
  let slack = 100.0 *. float_of_int n *. tol in
  Array.iteri
    (fun i row ->
      Array.iteri
        (fun j v ->
          if Float.abs v > slack then
            fail
              "of_matrix: not positive semidefinite (remainder %g at (%d, %d))"
              v i j)
        row)
    a;
  { dim = n; factor = Array.of_list (List.rev !rows) }

let of_factor ?diag f =
  if Array.length f = 0 && diag = None then fail "of_factor: empty factor";
  let n =
    match (diag, f) with
    | Some d, _ -> Array.length d
    | None, _ -> Array.length f.(0)
  in
  if n = 0 then fail "of_factor: dimension 0";
  Array.iteri
    (fun i row ->
      if Array.length row <> n then
        fail "of_factor: row %d has %d entries, expected %d" i
          (Array.length row) n;
      Array.iter
        (fun v ->
          if not (Float.is_finite v) then
            fail "of_factor: row %d has an entry that is not finite" i)
        row)
    f;
  let diag_rows =
    match diag with
    | None -> []
    | Some d ->
        Array.to_list d
        |> List.mapi (fun i v ->
            if not (Float.is_finite v && v >= 0.0) then
              fail "of_factor: diag entry %d is %g, expected >= 0" i v;
            if v = 0.0 then [] else [ (i, Float.sqrt v) ])
        |> List.filter (fun row -> row <> [])
  in
  {
    dim = n;
    factor = Array.of_list (Array.to_list (Array.map sparse_row f) @ diag_rows);
  }

let to_matrix t =
  let a = Array.make_matrix t.dim t.dim 0.0 in
  Array.iter
    (fun row ->
      List.iter
        (fun (i, u) ->
          List.iter (fun (j, v) -> a.(i).(j) <- a.(i).(j) +. (u *. v)) row)
        row)
    t.factor;
  a
