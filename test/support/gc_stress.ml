(* Lifetime stress for FFI code.

   [with_gc_at_every_allocation f] runs [f] with a full major collection forced
   at every OCaml allocation, so any buffer that C still points to but OCaml no
   longer references is finalised at the earliest possible moment. The test
   stanza sets MALLOC_PERTURB_, which makes glibc overwrite freed memory, so a
   read through such a pointer yields garbage and the solve gives a wrong
   answer or fails. *)

let with_gc_at_every_allocation f =
  let collect _ =
    Gc.full_major ();
    None
  in
  let tracker =
    {
      Gc.Memprof.null_tracker with
      alloc_minor = collect;
      alloc_major = collect;
    }
  in
  let profile = Gc.Memprof.start ~sampling_rate:1.0 tracker in
  Fun.protect f ~finally:(fun () ->
      Gc.Memprof.stop ();
      Gc.Memprof.discard profile)
