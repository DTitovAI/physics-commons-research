import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar checks inside the construction. No matrix representation claim is formalized. -/
namespace ProjectiveObstruction

theorem gram_bound (a b : ℝ) : 2 * (3/32) * a * b ≤ 3/32 * (a^2 + b^2) := by
  nlinarith [sq_nonneg (a-b)]

theorem low_block (p q r s : ℝ) :
    8*(p^2+4*p*(q+r+s)+15*(q^2+r^2+s^2)+(q+r+s)^2)
    - (p^2+q^2+r^2+s^2) =
    7*(p+(16/7)*(q+r+s))^2 + (233/21)*(q+r+s)^2 +
    (119/3)*((q-r)^2+(q-s)^2+(r-s)^2) := by ring

theorem mixed_block (x y : ℝ) :
    8 * (2*x^2 + (5/2)*x*y + y^2) - (x^2+y^2)
      = 15*(x+(2/3)*y)^2 + y^2/3 := by ring

theorem midpoint (x y : ℝ) :
    2*((x+y)/2)^2 - (2*x^2+2*y^2)/2 = -(x-y)^2/2 := by ring

theorem sign_decay (j D : ℝ) (h : 0 ≤ j) (g : j ≤ D-2) :
    2*(j+2)^2 + 5*(j+2) - 18 - 2*(D+7)*j ≤ -5*j := by
  nlinarith [mul_nonneg (sub_nonneg.mpr g) h]

theorem quartic_test : (1:ℝ)+3-4*(5/4) = -1 := by ring

theorem level_sixty : (4*60+7)*62 = (15314:ℕ) := by decide

end ProjectiveObstruction
