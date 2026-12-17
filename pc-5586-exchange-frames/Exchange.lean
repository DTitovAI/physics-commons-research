import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Exchange

theorem tangent (s : ℝ) (hs : 0 ≤ s) :
    s^2 ≤ 1+2/3*(s^3-1) := by
  nlinarith only [mul_nonneg (sq_nonneg (s-1)) (show 0 ≤ 2*s+1 by linarith)]

theorem row_cost (u : ℝ) :
    (u^4-u^6)*(1+u+u^2) = u^3*(1-u^3)*(u+u^2) := by ring

theorem increasing (u v : ℝ) (hu : 0 ≤ u) (h : u ≤ v) :
    (u+u^2)*(1+v+v^2) ≤ (v+v^2)*(1+u+u^2) := by
  nlinarith only [h, mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ v+u by linarith)]

theorem complex_three :
    ((1:ℝ)+2/3*(1/7)*(1/25))^3 * (80/81) < 1 := by norm_num

theorem obstruction :
    (35:ℝ)*(4/7)^4 > 4*(7*(1-117/200)/3)^3 := by norm_num

end Exchange
