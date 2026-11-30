import CvxSpec.CurvatureProofs

/-! Proof gate: one `example` per statement, and the axioms each proof uses. -/

open CvxSpec

example : InferSound := inferSound
example : InferComplete := inferComplete
example : MinimizeExact := minimizeExact
example : MaximizeExact := maximizeExact
example : LeExact := leExact
example : EqExact := eqExact
example : SubIsAddNeg := subIsAddNeg
example : NegInvolutive := negInvolutive

#print axioms inferSound
#print axioms inferComplete
#print axioms minimizeExact
#print axioms maximizeExact
#print axioms leExact
#print axioms eqExact
#print axioms subIsAddNeg
#print axioms negInvolutive
