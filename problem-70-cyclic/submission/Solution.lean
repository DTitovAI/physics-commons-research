import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith

/- Scalar lemmas for the coordinate two-row test. No unconditional APPT statement. -/
namespace CyclicPairs

theorem uniform_obstruction (t : ℝ) (ht : 3/4 < t) :
    1 - 4*t/3 < 0 := by linarith

theorem tangent (p t : ℝ) (ht : t ≤ 3/4) :
    t*p*(1-t/3)^2 ≤
    (t/3*(1-t/3)+t*(1-t)*(p-1/3))*(1-t+2*t*p) := by
  have h := mul_nonneg (show (0:ℝ) ≤ 1-t by linarith) (sq_nonneg (t*(p-1/3)))
  linarith

theorem uniform_budget (t : ℝ) (ht : t ≤ 3/4) : t ≤ 1-t/3 := by linarith

theorem leaf (s : ℝ) (hs : 8/9 < s) : (2/3:ℝ)^2 < s*(1/2) := by linarith

theorem reserve (r : ℝ) (hr : r ≤ 4/3) :
    2*(1/6+3*r/4) ≤ 1+r := by linarith

theorem bound (y a : ℝ) (ha : 1 ≤ a) (hy : y ≤ 4/9) :
    y ≤ a/2 := by linarith

end CyclicPairs
