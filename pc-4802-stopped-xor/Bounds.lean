import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination

-- Algebraic steps only. No assertion of a formal stochastic calculus proof.
namespace StoppedXOR

theorem wick_barrier (g d dd x q : ℝ)
    (eqn : dd - x*d + 2*g = 2) (convex : 0 ≤ dd) (rate : q ≤ 1) :
    2*g - x*d + q*dd ≤ 2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr rate) convex]

theorem tangent (c w a f m v : ℝ)
    (hc : 0 < c) (line : c * (w - a) ≤ f - m)
    (dom : f ≤ v) (budget : v ≤ m) : w ≤ a := by
  by_contra! h
  have hpos := mul_pos hc (sub_pos.mpr h)
  linarith

theorem dual_step (gain cost energy : ℝ) (pos : 0 < energy)
    (cs : energy^2 ≤ cost * gain) (nonneg : 0 ≤ cost)
    (ic : gain ≤ energy) : energy ≤ cost := by
  nlinarith [mul_le_mul_of_nonneg_left ic nonneg]

theorem ratio_bound (score norm b m : ℝ) (cs : score^2 ≤ norm)
    (test : norm * b^2 ≤ m) : (score*b)^2 ≤ m := by
  rw [mul_pow]
  exact (mul_le_mul_of_nonneg_right cs (sq_nonneg b)).trans test

theorem reciprocal_series (c i t d : ℝ) (eqn : (2*i+1)*t = c)
    (rec : d = t * (i+1)) : (2*i+1)*d = c*(i+1) := by
  rw [rec, ← mul_assoc, eqn]

end StoppedXOR
