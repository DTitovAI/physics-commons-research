import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Real auxiliary identities for the projector split, the correlation bound and the ring. -/
namespace Tower

theorem tilt (x w t : ℝ) (ht : 0 < t) :
    ((w + t*x) - w)/t = x := by
  rw [add_sub_cancel_left, mul_div_cancel_left₀ x ht.ne']

theorem mixed (a b c : ℝ) (hc : 0 ≤ c) :
    2*c*a*b ≤ c*a^2+c*b^2 := by
  nlinarith [mul_nonneg hc (sq_nonneg (a-b))]

theorem variance (p n : ℝ) (hp : 0 ≤ p) (hq : p ≤ 1) (hn : 1 ≤ n) :
    n*p*(1-p) ≤ n^2*p*(1-p) := by
  have h : n ≤ n^2 := by nlinarith
  exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right h hp) (by linarith)

theorem occupancy (n N : ℝ) : n*(N-n) ≤ N^2/4 := by
  nlinarith [sq_nonneg (2*n-N)]

theorem overlap (cost centered mean : ℝ)
    (hc : centered ≤ cost) (hm : mean ≤ cost) :
    centered+mean ≤ 2*cost := by linarith
end Tower
