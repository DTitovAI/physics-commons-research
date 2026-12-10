import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

namespace BunchedHerald

/-- Scalar part of the trace/determinant obstruction, after scaling the four
    singular values by six. The optical reduction is given in the paper. -/
theorem sharp_root (u a b c d : ℝ) (hu : 0 ≤ u) (ha : 1 ≤ a)
    (hb : 1 ≤ b) (hc : 1 ≤ c) (hd : 1 ≤ d)
    (ht : b+c+d = a+2*u^2) (hm : a*b*c*d ≤ (3-2*u)*u^4) : u=1 := by
  have hbc : 1 ≤ b*c := one_le_mul_of_one_le_of_one_le hb hc
  have hbcd : 1 ≤ b*c*d := one_le_mul_of_one_le_of_one_le hbc hd
  have hs : b+c+d-2 ≤ b*c*d := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hb) (sub_nonneg.mpr hc),
      mul_nonneg (sub_nonneg.mpr hbc) (sub_nonneg.mpr hd)]
  have h1 : 3-2*u^2 ≤ (3-2*u)*u^4 := by
    nlinarith [mul_nonneg (le_trans zero_le_one ha) (sub_nonneg.mpr hbcd)]
  have h2 : 2*u^2-1 ≤ (3-2*u)*u^4 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr ha) (le_trans zero_le_one hbcd)]
  rcases lt_trichotomy u 1 with lo | eq | hi
  · have u2 : u^2 < 1 := by nlinarith [mul_pos (sub_pos.mpr lo) (show 0 < 1+u by linarith)]
    have low : (3-2*u)*u^4 ≤ (3-2*u)*u^2 := by
      nlinarith [mul_nonneg (show 0 ≤ 3-2*u by linarith)
        (mul_nonneg (sq_nonneg u) (show 0 ≤ 1-u^2 by linarith))]
    nlinarith [mul_nonneg (sq_nonneg (1-u)) (show 0 ≤ 1+2*u by linarith)]
  · exact eq
  · have hp : 0 < (u-1)*(u^2*(2*u+1)*(u-1)+u+1) := by positivity
    nlinarith

end BunchedHerald

#print axioms BunchedHerald.sharp_root
