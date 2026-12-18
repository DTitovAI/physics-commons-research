import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace SignedCore

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem density (s : F) :
    10*s - 15*s^2 + 5*s^4 = 5*s*(1-s)^2*(s+2) := by ring

theorem loss (A B H Q q L : F) (hA : 0 ≤ A) (hB : 0 ≤ B)
    (hQ : q ≤ Q) (hL : L ≤ -A*Q + B*(H-Q)) :
    L ≤ B*H-(A+B)*q := by
  nlinarith [mul_nonneg (add_nonneg hA hB) (sub_nonneg.mpr hQ)]

theorem curvature (s : F) (h : 3*s^2 ≤ 1) : -4 + 6*s^2 ≤ -2 := by linarith

theorem time_bound (g W t u H : F) (ht : 0 ≤ t)
    (htime : W*(1+8*u)*t ≤ g) (hH : H ≤ -g*t+W*(1/2+4*u)*t^2) :
    H ≤ -g*t/2 := by
  linarith [mul_le_mul_of_nonneg_right htime ht]

theorem growth (M A W t z : F) (ht : 0 ≤ t) (hs : W*t ≤ A)
    (hz : M+A*t-W*t^2/2 ≤ z) : M + t*A/2 ≤ z := by
  linarith [mul_le_mul_of_nonneg_right hs ht]

theorem hole : 1-(5*(1/4 : ℚ)^2-5*(1/4 : ℚ)^3+(1/4 : ℚ)^5) = 783/1024 := by
  norm_num
end SignedCore
