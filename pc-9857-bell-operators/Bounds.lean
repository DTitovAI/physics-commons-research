import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Auxiliary scalar implications and the exact endpoint arithmetic. -/
namespace BellTest

theorem upper (b p q x y : ℝ) (h : 0 ≤ b) (s : b ≤ 1)
    (hp : p ≤ x) (hq : q ≤ y) (hxy : b*x + (1-b)*y ≤ 0) :
    b*p + (1-b)*q ≤ 0 := by
  have hc : 0 ≤ 1-b := by linarith
  linarith [mul_le_mul_of_nonneg_left hp h, mul_le_mul_of_nonneg_left hq hc]

theorem preserve_margin (v e q l q' l' : ℝ)
    (a : 2*v*e < q-l) (b : q-v*e ≤ q') (c : l' ≤ l+v*e) :
    l' < q' := by linarith

theorem original (t : ℝ) :
    0 < 3*((1+3*t/5)/6) - 3*((1-4*t/5)/4) - 1/2 ↔ 5/6 < t := by
  constructor <;> intro h <;> linarith

theorem binary (t : ℝ) :
    0 < (1+3*t/5)/6 - (1-3*t/10)/6 - 2*((1-4*t/5)/4) ↔ 10/11 < t := by
  constructor <;> intro h <;> linarith

theorem endpoint_diag :
    (13:ℝ)/44 * (7/39) + 9/44 = (1+3*(10/11)/5)/6 := by ring

theorem endpoint_off :
    (13:ℝ)/44 * (7/39) + 3/44 = (1-3*(10/11)/10)/6 := by ring

theorem endpoint_z :
    (3:ℝ)/44 = (1-4*(10/11)/5)/4 := by ring

end BellTest
