import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Algebra only. All inputs here are scalar consequences of analytic hypotheses. -/
namespace RingCurrent

theorem derivative (v c : ℝ) :
    v * (-2 * (v^2 / 2 + c) * c + (2*c^2 - 1)) = -v^3 * c - v := by
  ring

theorem small_friction (d p err : ℝ) (hd : 0 ≤ d) (hs : d ≤ 96 / 1000)
    (hp : 1 - d ≤ p) (he : err ≤ d^2) :
    1 + err / p^2 < 1012 / 1000 ∧ (1012 : ℝ) / 1000 < 11 / 9 := by
  have pos : 0 < p := by linarith
  have hl : 904 / 1000 ≤ p := by linarith
  have hl' := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 904/1000) hl 2
  have hu := pow_le_pow_left₀ hd hs 2
  constructor
  · have hb : err / p^2 < 12/1000 := by
      apply (div_lt_iff₀ (sq_pos_of_pos pos)).2
      linarith
    linarith
  · norm_num

theorem tilt_bound (m s : ℝ) (hm : 0 < m) (hs : s ≤ 2*m) :
    1 + (s - m^2)/(3 + m)^2 < 10/9 := by
  have v : s - m^2 ≤ 1 := by nlinarith [sq_nonneg (m-1)]
  have b : (s - m^2)/(3 + m)^2 < 1/9 := by
    apply (div_lt_iff₀ (by positivity : (0:ℝ) < (3 + m)^2)).2
    nlinarith [sq_nonneg m]
  linarith

theorem high_order (k : ℝ) (h : 2 ≤ k) :
    3/2 < 1 + 2*k^2/9 := by nlinarith
end RingCurrent
