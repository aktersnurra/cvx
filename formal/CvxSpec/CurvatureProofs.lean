import CvxSpec.Curvature

/-! Proofs of the statements in `CvxSpec/Curvature.lean`. -/

namespace CvxSpec

theorem toCurv_meet (a b : Ty) : (a.meet b).toCurv = a.toCurv.add b.toCurv := by
  rcases a with ⟨_ | _, _ | _⟩ <;> rcases b with ⟨_ | _, _ | _⟩ <;> rfl

theorem toCurv_swap (a : Ty) : a.swap.toCurv = a.toCurv.neg := by
  rcases a with ⟨_ | _, _ | _⟩ <;> rfl

theorem swap_swap (a : Ty) : a.swap.swap = a := by
  rcases a with ⟨_, _⟩; rfl

theorem add_unknown_left (c : Curv) : Curv.add .unknown c = .unknown := by
  cases c <;> rfl

theorem add_unknown_right (c : Curv) : Curv.add c .unknown = .unknown := by
  cases c <;> rfl

theorem app_unknown (k : Atom) : Curv.app k .unknown = .unknown := by
  rcases k with ⟨_ | _ | _, _ | _ | _⟩ <;> simp [Curv.app, Curv.neg]

theorem app_accepts (k : Atom) (t : Ty) (h : k.accepts t = true) :
    (k.result t).toCurv = Curv.app k t.toCurv := by
  rcases k with ⟨_ | _ | _, _ | _ | _⟩ <;> rcases t with ⟨_ | _, _ | _⟩ <;>
    simp_all [Atom.accepts, Atom.result, Curv.app, Ty.toCurv, Ty.swap, Curv.neg]

theorem app_rejects (k : Atom) (t : Ty) (h : k.accepts t = false) :
    Curv.app k t.toCurv = .unknown := by
  rcases k with ⟨_ | _ | _, _ | _ | _⟩ <;> rcases t with ⟨_ | _, _ | _⟩ <;>
    simp_all [Atom.accepts, Curv.app, Ty.toCurv]

/-- Soundness and completeness in one invariant, proved by one induction. -/
def Agree (e : Expr) : Prop :=
  match infer e with
  | some t => t.toCurv = dcp e
  | none => dcp e = .unknown

theorem agree (e : Expr) : Agree e := by
  induction e with
  | leaf => rfl
  | add a b iha ihb =>
    unfold Agree at *
    simp only [infer, dcp]
    cases ha : infer a <;> cases hb : infer b <;> simp only [ha, hb] at iha ihb <;>
      simp [toCurv_meet, iha, ihb, add_unknown_left, add_unknown_right]
  | sub a b iha ihb =>
    unfold Agree at *
    simp only [infer, dcp]
    cases ha : infer a <;> cases hb : infer b <;> simp only [ha, hb] at iha ihb <;>
      simp [toCurv_meet, toCurv_swap, iha, ihb, add_unknown_left, add_unknown_right, Curv.neg]
  | neg a iha =>
    unfold Agree at *
    simp only [infer, dcp]
    cases ha : infer a <;> simp only [ha] at iha <;> simp [toCurv_swap, iha, Curv.neg]
  | scale a iha =>
    unfold Agree at *
    simp only [infer, dcp]
    exact iha
  | app k a iha =>
    unfold Agree at *
    simp only [infer, dcp]
    cases ha : infer a with
    | none => simp only [ha] at iha; simp [iha, app_unknown]
    | some t =>
      simp only [ha] at iha
      cases hk : k.accepts t
      · simp [hk, ← iha, app_rejects k t hk]
      · simp [hk, ← iha, app_accepts k t hk]

theorem inferSound : InferSound := by
  unfold InferSound
  intro e t h
  have := agree e
  unfold Agree at this
  simpa [h] using this

theorem inferComplete : InferComplete := by
  unfold InferComplete
  intro e h
  have := agree e
  unfold Agree at this
  simpa [h] using this

theorem cvx_iff (t : Ty) : t.cvx = true ↔ t.toCurv.isConvex := by
  rcases t with ⟨_ | _, _ | _⟩ <;> simp [Ty.toCurv, Curv.isConvex]

theorem ccv_iff (t : Ty) : t.ccv = true ↔ t.toCurv.isConcave := by
  rcases t with ⟨_ | _, _ | _⟩ <;> simp [Ty.toCurv, Curv.isConcave]

theorem affine_iff (t : Ty) : (t.cvx = true ∧ t.ccv = true) ↔ t.toCurv = .affine := by
  rcases t with ⟨_ | _, _ | _⟩ <;> simp [Ty.toCurv]

theorem minimizeExact : MinimizeExact := by
  unfold MinimizeExact
  intro e
  unfold acceptsMinimize
  cases h : infer e with
  | none => simp [inferComplete e h, Curv.isConvex]
  | some t => simp [cvx_iff, inferSound e t h]

theorem maximizeExact : MaximizeExact := by
  unfold MaximizeExact
  intro e
  unfold acceptsMaximize
  cases h : infer e with
  | none => simp [inferComplete e h, Curv.isConcave]
  | some t => simp [ccv_iff, inferSound e t h]

theorem leExact : LeExact := by
  unfold LeExact
  intro a b
  unfold acceptsLe
  cases ha : infer a <;> cases hb : infer b
  · simp [inferComplete a ha, Curv.isConvex]
  · simp [inferComplete a ha, Curv.isConvex]
  · simp [inferComplete b hb, Curv.isConcave]
  · rename_i ta tb
    simp [cvx_iff, ccv_iff, inferSound a ta ha, inferSound b tb hb]

theorem eqExact : EqExact := by
  unfold EqExact
  intro a b
  unfold acceptsEq
  cases ha : infer a <;> cases hb : infer b
  · simp [inferComplete a ha]
  · simp [inferComplete a ha]
  · simp [inferComplete b hb]
  · rename_i ta tb
    rw [← inferSound a ta ha, ← inferSound b tb hb, ← affine_iff, ← affine_iff]
    simp [Bool.and_eq_true, and_assoc]

theorem subIsAddNeg : SubIsAddNeg := by
  unfold SubIsAddNeg
  intro a b
  simp only [infer]
  cases infer a <;> cases infer b <;> rfl

theorem negInvolutive : NegInvolutive := by
  unfold NegInvolutive
  intro e
  simp only [infer]
  cases infer e <;> simp [swap_swap]

end CvxSpec
