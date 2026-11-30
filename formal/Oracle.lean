import CvxSpec.Curvature

/-!
Oracle for differential tests. One expression per line on stdin, in prefix form:

    leaf | add E E | sub E E | neg E | scale E | app SHAPE MONO E

with SHAPE in affine|convex|concave and MONO in incr|decr|nonmono.

One line per input on stdout:

    TYPE DCP MIN MAX

TYPE is `error` or two slots such as `yes,no`. DCP is the reference curvature.
MIN and MAX are 1 when `minimize` / `maximize` accept the expression.
Malformed input prints `parse-error`.
-/

open CvxSpec

partial def parse : List String → Option (Expr × List String)
  | "leaf" :: r => some (.leaf, r)
  | "add" :: r => do let (a, r) ← parse r; let (b, r) ← parse r; pure (.add a b, r)
  | "sub" :: r => do let (a, r) ← parse r; let (b, r) ← parse r; pure (.sub a b, r)
  | "neg" :: r => do let (a, r) ← parse r; pure (.neg a, r)
  | "scale" :: r => do let (a, r) ← parse r; pure (.scale a, r)
  | "app" :: s :: m :: r => do
      let shape ← match s with
        | "affine" => some Shape.affine | "convex" => some .convex
        | "concave" => some .concave | _ => none
      let mono ← match m with
        | "incr" => some Mono.incr | "decr" => some .decr
        | "nonmono" => some .nonmono | _ => none
      let (a, r) ← parse r
      pure (.app ⟨shape, mono⟩ a, r)
  | _ => none

def slot (b : Bool) : String := if b then "yes" else "no"
def bit (b : Bool) : String := if b then "1" else "0"

def showCurv : Curv → String
  | .affine => "affine" | .convex => "convex" | .concave => "concave" | .unknown => "unknown"

def answer (line : String) : String :=
  match parse (line.splitOn " " |>.filter (· ≠ "")) with
  | some (e, []) =>
    let ty := match infer e with
      | some t => s!"{slot t.cvx},{slot t.ccv}"
      | none => "error"
    s!"{ty} {showCurv (dcp e)} {bit (acceptsMinimize e)} {bit (acceptsMaximize e)}"
  | _ => "parse-error"

partial def loop (stdin stdout : IO.FS.Stream) : IO Unit := do
  let line ← stdin.getLine
  if line.isEmpty then return
  stdout.putStrLn (answer line.trimAscii.toString)
  stdout.flush
  loop stdin stdout

def main : IO Unit := do
  loop (← IO.getStdin) (← IO.getStdout)
