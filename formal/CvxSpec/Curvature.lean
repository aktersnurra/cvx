/-!
# Curvature typing: definitions and statements

Model of the claim "a problem compiles iff it follows the DCP rules".

* `dcp` is the reference: the DCP composition rules computed on a four-point
  curvature lattice. It is the trusted part of this file. Review it against the
  DCP ruleset.
* `infer` models the OCaml phantom typing `(+'cvx, +'ccv) t`. A slot is `true`
  when it is still a type variable (so it can be instantiated to `yes`) and
  `false` when it has been fixed to `no`. `none` models a type error.

Scope of the model: closed expression trees in which every leaf is a fresh
polymorphic value. Lambda-bound (monomorphic) expressions are outside it.
Sign tracking, shapes and dimensions are outside it.

Statements only. Proofs live in `CvxSpec/CurvatureProofs.lean`.
-/

namespace CvxSpec

/-- DCP curvature of an expression. -/
inductive Curv where
  | affine | convex | concave | unknown
  deriving DecidableEq, Repr

/-- Curvature of an atom as a function of its argument. -/
inductive Shape where
  | affine | convex | concave
  deriving DecidableEq, Repr

/-- Monotonicity of an atom in its argument. -/
inductive Mono where
  | incr | decr | nonmono
  deriving DecidableEq, Repr

structure Atom where
  shape : Shape
  mono : Mono
  deriving DecidableEq, Repr

inductive Expr where
  /-- Variable, parameter or constant. -/
  | leaf : Expr
  | add : Expr → Expr → Expr
  | sub : Expr → Expr → Expr
  | neg : Expr → Expr
  /-- Multiplication by a nonnegative scalar. -/
  | scale : Expr → Expr
  | app : Atom → Expr → Expr
  deriving Repr

/-! ## Reference: the DCP rules -/

def Curv.neg : Curv → Curv
  | .convex => .concave
  | .concave => .convex
  | c => c

def Curv.add : Curv → Curv → Curv
  | .affine, c => c
  | c, .affine => c
  | .convex, .convex => .convex
  | .concave, .concave => .concave
  | _, _ => .unknown

/-- Composition rule for a unary atom applied to an argument of curvature `c`. -/
def Curv.app (k : Atom) (c : Curv) : Curv :=
  match k.shape, k.mono with
  | .convex, .incr => if c = .affine ∨ c = .convex then .convex else .unknown
  | .convex, .decr => if c = .affine ∨ c = .concave then .convex else .unknown
  | .convex, .nonmono => if c = .affine then .convex else .unknown
  | .concave, .incr => if c = .affine ∨ c = .concave then .concave else .unknown
  | .concave, .decr => if c = .affine ∨ c = .convex then .concave else .unknown
  | .concave, .nonmono => if c = .affine then .concave else .unknown
  | .affine, .incr => c
  | .affine, .decr => c.neg
  | .affine, .nonmono => if c = .affine then .affine else .unknown

def dcp : Expr → Curv
  | .leaf => .affine
  | .add a b => (dcp a).add (dcp b)
  | .sub a b => (dcp a).add (dcp b).neg
  | .neg a => (dcp a).neg
  | .scale a => dcp a
  | .app k a => Curv.app k (dcp a)

def Curv.isConvex (c : Curv) : Prop := c = .affine ∨ c = .convex
def Curv.isConcave (c : Curv) : Prop := c = .affine ∨ c = .concave

/-! ## Model of the OCaml typing -/

/-- The two phantom slots. `true`: may still be claimed. `false`: fixed to `no`. -/
structure Ty where
  cvx : Bool
  ccv : Bool
  deriving DecidableEq, Repr

def Ty.swap (t : Ty) : Ty := ⟨t.ccv, t.cvx⟩
def Ty.meet (a b : Ty) : Ty := ⟨a.cvx && b.cvx, a.ccv && b.ccv⟩

def Ty.toCurv : Ty → Curv
  | ⟨true, true⟩ => .affine
  | ⟨true, false⟩ => .convex
  | ⟨false, true⟩ => .concave
  | ⟨false, false⟩ => .unknown

/-- What an atom's OCaml signature demands of its argument. -/
def Atom.accepts (k : Atom) (t : Ty) : Bool :=
  match k.shape, k.mono with
  | .convex, .incr => t.cvx                -- (yes, _) t -> _
  | .convex, .decr => t.ccv                -- (_, yes) t -> _
  | .concave, .incr => t.ccv
  | .concave, .decr => t.cvx
  | .affine, .incr => true                 -- ('x, 'v) t -> ('x, 'v) t
  | .affine, .decr => true                 -- ('x, 'v) t -> ('v, 'x) t
  | _, .nonmono => t.cvx && t.ccv          -- (yes, yes) t -> _

/-- The result type of an atom's OCaml signature. -/
def Atom.result (k : Atom) (t : Ty) : Ty :=
  match k.shape, k.mono with
  | .convex, _ => ⟨true, false⟩            -- _ -> (_, no) t
  | .concave, _ => ⟨false, true⟩           -- _ -> (no, _) t
  | .affine, .incr => t
  | .affine, .decr => t.swap
  | .affine, .nonmono => ⟨true, true⟩      -- _ -> (_, _) t

/-- Type inference. `none` is a compile error. -/
def infer : Expr → Option Ty
  | .leaf => some ⟨true, true⟩
  | .add a b => do
      let ta ← infer a
      let tb ← infer b
      pure (ta.meet tb)
  | .sub a b => do
      let ta ← infer a
      let tb ← infer b
      pure (ta.meet tb.swap)
  | .neg a => do
      let ta ← infer a
      pure ta.swap
  | .scale a => infer a
  | .app k a => do
      let ta ← infer a
      if k.accepts ta then pure (k.result ta) else none

/-- `minimize : (yes, _) t -> ...` -/
def acceptsMinimize (e : Expr) : Bool :=
  match infer e with
  | some t => t.cvx
  | none => false

/-- `maximize : (_, yes) t -> ...` -/
def acceptsMaximize (e : Expr) : Bool :=
  match infer e with
  | some t => t.ccv
  | none => false

/-- `( <= ) : (yes, _) t -> (_, yes) t -> constr` -/
def acceptsLe (a b : Expr) : Bool :=
  match infer a, infer b with
  | some ta, some tb => ta.cvx && tb.ccv
  | _, _ => false

/-- `( == ) : (yes, yes) t -> (yes, yes) t -> constr` -/
def acceptsEq (a b : Expr) : Bool :=
  match infer a, infer b with
  | some ta, some tb => ta.cvx && ta.ccv && tb.cvx && tb.ccv
  | _, _ => false

/-! ## Statements -/

/-- Soundness: whenever an expression has a type, the type is its DCP curvature. -/
def InferSound : Prop :=
  ∀ (e : Expr) (t : Ty), infer e = some t → t.toCurv = dcp e

/-- Completeness: a type error only happens where DCP gives no curvature.
Without this, `infer := fun _ => none` would satisfy `InferSound`. -/
def InferComplete : Prop :=
  ∀ (e : Expr), infer e = none → dcp e = .unknown

/-- `minimize` compiles exactly for DCP-convex objectives. -/
def MinimizeExact : Prop :=
  ∀ (e : Expr), acceptsMinimize e = true ↔ (dcp e).isConvex

/-- `maximize` compiles exactly for DCP-concave objectives. -/
def MaximizeExact : Prop :=
  ∀ (e : Expr), acceptsMaximize e = true ↔ (dcp e).isConcave

/-- `a <= b` compiles exactly when `a` is DCP-convex and `b` is DCP-concave. -/
def LeExact : Prop :=
  ∀ (a b : Expr), acceptsLe a b = true ↔ (dcp a).isConvex ∧ (dcp b).isConcave

/-- `a == b` compiles exactly when both sides are affine. -/
def EqExact : Prop :=
  ∀ (a b : Expr), acceptsEq a b = true ↔ dcp a = .affine ∧ dcp b = .affine

/-- The dedicated signature of `-` agrees with `+` composed with negation. -/
def SubIsAddNeg : Prop :=
  ∀ (a b : Expr), infer (.sub a b) = infer (.add a (.neg b))

/-- Negation is an involution on types, so double negation costs nothing. -/
def NegInvolutive : Prop :=
  ∀ (e : Expr), infer (.neg (.neg e)) = infer e

end CvxSpec
