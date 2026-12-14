import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination

/- Algebra for the limiting equations and two pole evaluations. -/
namespace Window
theorem ratio (r m : ℝ) (h : r * (r-2) * m = 2*r-1) :
    (r-1)^2 * (1+m) = r^2 + m := by
  linarith

theorem center (g s u : ℝ) (hg : 0 < g)
    (h : s*g - g*(u-s) = 0) : 2*s=u := by
  have he : g * (2*s-u) = 0 := by linarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp he).resolve_left (ne_of_gt hg))

theorem onset (g r c y j d : ℝ) :
    (g^2+r*c*y)^2 + g^2*d^2 - c*j^2 =
    g^2*(g^2+d^2) + 2*g^2*r*c*y + r^2*c^2*y^2 - c*j^2 := by ring

theorem monotone (g r c a b : ℝ) (hg : 0 < g) (hr : 0 < r)
    (hc : 0 < c) (ha : 0 ≤ a) (hab : a < b) :
    2*g^2*r*a + r^2*c*a^2 < 2*g^2*r*b + r^2*c*b^2 := by
  have hb : 0 < b := lt_of_le_of_lt ha hab
  have h : 0 < (b-a)*(2*g^2*r+r^2*c*(a+b)) :=
    mul_pos (sub_pos.mpr hab) (by positivity)
  linarith

theorem pole (n l : ℤ) (hl : l ≠ 0)
    (h : (n-l)^2=1) : (n+2*l)^2 ≠ 1 := by
  intro h2
  have a : l^2 ≥ 1 := by
    rcases lt_or_gt_of_ne hl with h3|h3
    · have : l ≤ -1 := by omega
      nlinarith
    · have : l ≥ 1 := by omega
      nlinarith
  nlinarith [sq_nonneg ((n-l)+(n+2*l))]

theorem exponents :
    (1:ℚ) - 12/200 - 22/24 = 7/300 ∧
    (1:ℚ)/24 - 1/50 > 1/50 := by norm_num

end Window
