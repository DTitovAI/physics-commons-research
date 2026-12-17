import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace MomentumInjection

-- Equal weights for two perpendicular increments.
theorem circular_trace (a b c d : ℝ) :
    ((a^2+b^2)*(c^2+d^2) + 2*(a*c+b*d)^2) +
    ((a^2+b^2)*(d^2+c^2) + 2*(-a*d+b*c)^2) =
    4*(a^2+b^2)*(c^2+d^2) := by ring

theorem patch (x v β : ℝ) (h : β*(2*x-x^2) = v) :
    (1-β)*(1+v)+β*((1-x)^2+v)=1 := by
  linarith

theorem shell (r K : ℝ) (hk : 2 ≤ K) (hr : K ≤ r) :
    K^4 ≤ 4 * ((1+r^2)*(r-1)^2) := by
  have ha : K^2 ≤ r^2 := by nlinarith
  have hb : K^2 ≤ 4*(r-1)^2 := by nlinarith
  have hc := mul_le_mul ha hb (sq_nonneg K) (sq_nonneg r)
  nlinarith [sq_nonneg (r-1)]

theorem dissipative_deficit (E M R σ s D : ℝ)
    (hR : 0 ≤ R) (hs : 0 ≤ σ) (hm : M ≤ R)
    (hd : 0 ≤ D) (h : E + σ*D ≤ R*s + 2*σ*R*M) :
    E ≤ R*s + 2*σ*R^2 := by
  have hh := mul_le_mul_of_nonneg_left hm (show 0 ≤ 2*σ*R by positivity)
  linarith [mul_nonneg hs hd]

theorem actuator (s a b : ℝ) :
    ((-s*b)^2 + (-s*a)^2) = s^2*(a^2+b^2) := by ring
end MomentumInjection
