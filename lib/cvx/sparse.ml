module Csc = struct
  type t =
    { nrows : int
    ; ncols : int
    ; values : float array
    ; row_indices : int array
    ; col_pointers : int array
    }

  let nnz t = Array.length t.values

  (* [entries] is sorted by column then row, with no repeated position. *)
  let of_sorted_entries ~nrows ~ncols entries =
    let col_pointers = Array.make (ncols + 1) 0 in
    List.iter (fun (_, j, _) -> col_pointers.(j + 1) <- col_pointers.(j + 1) + 1) entries;
    for j = 1 to ncols do
      col_pointers.(j) <- col_pointers.(j) + col_pointers.(j - 1)
    done;
    { nrows
    ; ncols
    ; values = Array.of_list (List.map (fun (_, _, v) -> v) entries)
    ; row_indices = Array.of_list (List.map (fun (i, _, _) -> i) entries)
    ; col_pointers
    }
  ;;

  let of_triplets ~nrows ~ncols entries =
    if nrows < 0 || ncols < 0 then invalid_arg "Csc.of_triplets: negative dimension";
    List.iter
      (fun (i, j, v) ->
         if i < 0 || i >= nrows || j < 0 || j >= ncols
         then
           invalid_arg
             (Printf.sprintf
                "Csc.of_triplets: entry (%d, %d) is outside a %d x %d matrix"
                i
                j
                nrows
                ncols);
         if not (Float.is_finite v)
         then
           invalid_arg
             (Printf.sprintf "Csc.of_triplets: entry (%d, %d) is not finite" i j))
      entries;
    (* Stable, so repeated positions are summed in the order given. *)
    let by_position (i1, j1, _) (i2, j2, _) = compare (j1, i1) (j2, i2) in
    let merged =
      List.fold_left
        (fun acc (i, j, v) ->
           match acc with
           | (i', j', v') :: rest when i = i' && j = j' -> (i, j, v' +. v) :: rest
           | _ -> (i, j, v) :: acc)
        []
        (List.stable_sort by_position entries)
    in
    of_sorted_entries ~nrows ~ncols (List.rev merged)
  ;;

  let of_dense ?(eps = 0.0) m =
    let non_zero msg n = if n > 0 then n else invalid_arg msg in
    let nrows = Array.length m |> non_zero "Csc.of_dense: matrix has no rows" in
    let ncols = Array.length m.(0) |> non_zero "Csc.of_dense: matrix has no cols" in
    let entries = ref [] in
    for i = nrows - 1 downto 0 do
      if Array.length m.(i) <> ncols
      then
        invalid_arg
          (Printf.sprintf
             "Csc.of_dense: row %d has %d entries, expected %d"
             i
             (Array.length m.(i))
             ncols);
      for j = ncols - 1 downto 0 do
        if Float.abs m.(i).(j) > eps
        then entries := (i, j, m.(i).(j)) :: !entries
        else if Float.is_nan m.(i).(j)
        then invalid_arg (Printf.sprintf "Csc.of_dense: entry (%d, %d) is not finite" i j)
      done
    done;
    of_triplets ~nrows ~ncols !entries
  ;;

  let same_pattern a b =
    a.nrows = b.nrows
    && a.ncols = b.ncols
    && a.row_indices = b.row_indices
    && a.col_pointers = b.col_pointers
  ;;

  let entries t =
    let acc = ref [] in
    for j = t.ncols - 1 downto 0 do
      for k = t.col_pointers.(j + 1) - 1 downto t.col_pointers.(j) do
        acc := (t.row_indices.(k), j, t.values.(k)) :: !acc
      done
    done;
    !acc
  ;;

  let upper_triangle t =
    of_sorted_entries
      ~nrows:t.nrows
      ~ncols:t.ncols
      (List.filter (fun (i, j, _) -> i <= j) (entries t))
  ;;

  let is_upper_triangular t = List.for_all (fun (i, j, _) -> i <= j) (entries t)
end
