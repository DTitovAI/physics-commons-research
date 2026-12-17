import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Clock

-- c is the real part of the overlap of two unit vectors.
theorem edge_identity (a b x y c : ℝ) :
    a^2*x^2+b^2*y^2-2*a*b*x*y*c-(a*x-b*y)^2 =
       a*b*x*y*(2-2*c) := by ring

theorem edge_cost (x y d r : ℝ) (hd : 0 ≤ d) (hr : d ≤ r) :
    2*x*y*d ≤ (x^2+y^2)*r := by
  nlinarith only [mul_nonneg (sq_nonneg (x-y)) hd,
    mul_nonneg (add_nonneg (sq_nonneg x) (sq_nonneg y)) (sub_nonneg.mpr hr)]

theorem gap_step (x y v a : ℝ) (ha : 0 ≤ a) (hx : 0 ≤ x) (h : a*x ≤ v+y) :
    a^2*x^2 ≤ 2*(v^2+y^2) := by
  have t := mul_nonneg ha hx
  have w := mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ v+y+a*x by linarith)
  nlinarith only [w, sq_nonneg (v-y)]

theorem thermal_split (n b t : ℝ) (hn : 0 < n) (ht : 0 ≤ t) (hb : b ≤ t^3) :
    n ≤ t ∨ b ≤ t*n^2 := by
  by_cases h : n ≤ t
  · exact Or.inl h
  right
  have h2 : 0 ≤ n^2-t^2 := by
    nlinarith [mul_nonneg (show 0 ≤ n-t by linarith) (show 0 ≤ n+t by linarith)]
  nlinarith only [mul_nonneg ht h2, hb]

end Clock
