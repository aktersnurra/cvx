open Ctypes

let to_carray ~t ~f arr =
  let n = Array.length arr in
  let ca = CArray.make t n in
  Array.iteri (fun i v -> CArray.set ca i (f v)) arr;
  (ca, CArray.start ca)
