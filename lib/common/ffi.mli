open Ctypes
open Foreign

val to_carray :
  t:'a Ctypes.typ ->
  f:('b -> 'a) ->
  'b array ->
  'a Ctypes.carray * 'a Ctypes.ptr
