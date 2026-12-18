import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

-- Selected scalar steps only. The box computation is separate.
namespace HardCoreCharges

theorem split_budget (a r b : ℝ)
    (keep : r ≤ 4/5*a) (others : b ≤ (1/5)*a) : r + b ≤ a := by
  linarith

theorem degree_test (dx dz dv a : ℝ)
    (key : (dx-dv)*(dz-dv) < (dv+a)^2) :
    (dx+a)*(dz+a) < (dz+a)*(dv+a) + (dx+a)*(dv+a) := by
  nlinarith

theorem interior_min (a b c t : ℝ) (ha : 0 < a)
    (disc : b*b < 4*a*c) : 0 < a*t*t + b*t + c := by
  have k : 0 < 4*a*(a*t*t+b*t+c) := by
    nlinarith [sq_nonneg (2*a*t + b)]
  exact pos_of_mul_pos_right k (by positivity)

theorem adjust_shared (B A c : ℝ) (h : B*12 ≤ A*5) (hc : 0 ≤ c) :
    5*A*(B-c) ≤ B*(5*A-12*c) := by
  nlinarith [mul_le_mul_of_nonneg_right h hc]

theorem interpolation (t a b f g : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1)
    (l : a < f) (r : b < g) : (1-t)*a + t*b < (1-t)*f + t*g := by
  rcases eq_or_lt_of_le ht with e | e
  · rw [← e]
    simpa using l
  · nlinarith [mul_lt_mul_of_pos_left r e,
               mul_le_mul_of_nonneg_left l.le (sub_nonneg.mpr hu)]

end HardCoreCharges
