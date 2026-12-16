import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar steps in the row increment and synchronization arguments. -/
namespace Scatter
theorem cost (tr mm hs q : ℝ) (ht : 0 ≤ tr) (hm : tr + mm ≤ 1)
    (ha : hs ≤ tr*tr) (hb : q ≤ tr*mm) :
    hs + 2*q ≤ 2*tr := by
  nlinarith [mul_le_mul_of_nonneg_left hm ht]

theorem floor (v a l : ℝ) (h : v + a*a ≤ l*l) (e : a=l) :
    v ≤ 0 := by
  subst a
  linarith

theorem two_steps (a b c v w : ℝ)
    (h : v ≤ 2*(b-a)) (j : w ≤ 2*(c-b)) :
    v+w ≤ 2*(c-a) := by linarith

theorem crossed (x y x' y' a b : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hx : x < x') (hy : y' < y) :
    a*x+b*y' < min (a*x+b*y) (a*x'+b*y') := by
  apply lt_min
  · exact add_lt_add_right (mul_lt_mul_of_pos_left hy hb) _
  · exact add_lt_add_left (mul_lt_mul_of_pos_left hx ha) _

theorem common_shift (r m f old next s z : ℝ)
    (h : (1-m)*f = f+old-r*next + (s*z-s*z)) :
    r*next=m*f+old := by linarith
end Scatter
