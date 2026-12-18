import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace BoundaryTraffic

-- Algebraic parts of the comparison. All variables are rational.
theorem sides (p c : ℚ) (h : c ≤ p) (h' : c ≤ 1-p) :
    c*(1-c) ≤ p*(1-p) := by
  nlinarith only [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr h')]

theorem split (x y p : ℚ) :
    p*x^2 + (1-p)*y^2 - (p*x+(1-p)*y)^2 = p*(1-p)*(x-y)^2 := by ring

theorem mismatch (r t : ℚ) :
    t-r^2 = r*(1-r) - (r+r-2*t)/2 := by ring

-- q is the cube variance divided by volume squared, v is the
-- rectangle variance divided by its face size, k is kappa.
theorem eliminate (q v a D k h : ℚ) (hk : 0 ≤ k) (hh : 0 ≤ h)
    (hQ : a - h*D ≤ q) (hB : k*D ≤ v) :
    k*a ≤ k*q + h*v := by
  nlinarith only [mul_le_mul_of_nonneg_left hQ hk, mul_le_mul_of_nonneg_left hB hh]

theorem alternative (q v a k h : ℚ) (ha : k*a ≤ k*q + h*v) :
    k*a ≤ 2*k*q ∨ k*a ≤ 2*h*v := by
  by_cases b : k*a ≤ 2*k*q
  · exact Or.inl b
  · exact Or.inr (by linarith)

end BoundaryTraffic
