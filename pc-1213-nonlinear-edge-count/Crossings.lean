import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Crossings

theorem pumpFactor (s c h : ℝ) (htrig : s^2 + c^2 = 1) :
    c * (1 - h * s^4) = c * (1 - h * (1 - c^2)^2) := by
  rw [← show s^2 = 1-c^2 by linarith]
  ring

theorem threshold (s c : ℝ) (htrig : s^2 + c^2 = 1) :
    c * (1 - s^4) = c^3 * (2 - c^2) := by
  rw [← show (1:ℝ) * s^4 = s^4 by ring, pumpFactor s c 1 htrig]
  ring

theorem outerSlope (c h : ℝ) (hc : c ≠ 0) (hu : c^2 < 1)
    (hh : 0 < h) (hr : 1 - h * (1-c^2)^2 = 0) :
    0 < (1 - h * (1-c^2)^2) + 4 * h * c^2 * (1-c^2) := by
  rw [hr, zero_add]
  exact mul_pos (mul_pos (mul_pos (by linarith) hh) (sq_pos_of_ne_zero hc))
    (by linarith)

theorem dimerLower (a b c : ℝ) (hc : 0 ≤ c) :
    a+b ≤ a*(1+c*a)+b*(1+c*b) := by
  nlinarith [mul_nonneg hc (sq_nonneg a), mul_nonneg hc (sq_nonneg b)]

theorem tailAbsorb (x y k : ℝ) (hx : 0 ≤ x) (hk : k ≤ 1/2)
    (h : x ≤ k*x+y) : x ≤ 2*y := by
  nlinarith [mul_le_mul_of_nonneg_right hk hx]

#print axioms pumpFactor
#print axioms threshold
#print axioms outerSlope
#print axioms dimerLower
#print axioms tailAbsorb
end Crossings
