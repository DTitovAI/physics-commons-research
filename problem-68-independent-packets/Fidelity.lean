import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace HeraldedSource

/-- Schur's three-variable bound in a fixed order. Permuting gives all cases. -/
theorem cubic_bound (u v w : ℝ) (hw : 0 ≤ w) (huv : v ≤ u) (hvw : w ≤ v) :
    4 * (u+v+w) * (u*v+v*w+w*u) ≤ (u+v+w)^3 + 9*u*v*w := by
  have h1 : 0 ≤ (u-v)^2 * (u+v-w) :=
    mul_nonneg (sq_nonneg _) (by linarith)
  have h2 : 0 ≤ w*(u-w)*(v-w) :=
    mul_nonneg (mul_nonneg hw (by linarith)) (by linarith)
  linarith only [show (u+v+w)^3 + 9*u*v*w - 4*(u+v+w)*(u*v+v*w+w*u) =
      (u-v)^2*(u+v-w) + w*(u-w)*(v-w) by ring, h1, h2]

/-- Last step of the five-mode envelope after the two cubic estimates. -/
theorem vacuum_ceiling (a b r : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hab : a+b=1) (hr : 2*r ≤ 1) :
    1/2 + (a^2+b^2)/4 + a*b/9*(1+2*r) ≤ 3/4 := by
  have h := mul_nonneg (mul_nonneg ha hb) (show 0 ≤ 1-2*r by linarith)
  nlinarith [mul_self_nonneg (a+b), mul_nonneg ha hb,
    show (a+b)^2=1 by rw [hab]; norm_num]

/-- Herald normalization cannot hide the orthogonal component of the odd photon. -/
theorem one_odd_error (s matched tagged total err : ℝ)
    (hs : 0 ≤ s) (hs' : s ≤ 1) (ht : 0 < total)
    (hprob : total = s*matched + (1-s)*tagged)
    (herase : matched ≤ 6*tagged) (herr : (1-s)*tagged/4 ≤ err) :
    (1-s)/(4*(1+5*s)) ≤ err/total := by
  have hd : 0 < 4*(1+5*s) := by linarith
  apply (div_le_div_iff₀ hd ht).mpr
  have hnorm : total ≤ (1+5*s)*tagged := by
    nlinarith [mul_nonneg hs (sub_nonneg.mpr herase)]
  have h1 := mul_le_mul_of_nonneg_left hnorm (sub_nonneg.mpr hs')
  have h2 := mul_le_mul_of_nonneg_right herr (show 0 ≤ 4*(1+5*s) by linarith)
  nlinarith only [h1,h2]

end HeraldedSource

#print axioms HeraldedSource.cubic_bound
#print axioms HeraldedSource.vacuum_ceiling
#print axioms HeraldedSource.one_odd_error
