import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/- Scalar lemmas for heat-bath dissipation, cut comparison and interpolation. -/
namespace Quench
theorem bernoulli_slope (p : ℝ) (a : 0 < p) (b : p < 1) :
    4 ≤ 1 / (p*(1-p)) := by
  apply (le_div_iff₀ (mul_pos a (sub_pos.mpr b))).2
  nlinarith [sq_nonneg (2*p-1)]

theorem cut (s t u v J : ℝ) :
    J*s*t+J*u*v-(J*u*t+J*s*v) = J*(s-u)*(t-v) := by ring

theorem sweep (d c e : ℝ) (h : d ≤ e + (1-c)*d) :
    c*d ≤ e := by linarith

theorem budget (h0 h1 ht cost area n : ℝ)
    (h : 4*cost ≤ h0-h1) (b : h0 ≤ area+n*ht) (s : 0 ≤ h1) :
    4*cost ≤ area+n*ht := by linarith

theorem tail (x y a b : ℝ) :
    (a^2+b^2)*(x^2+y^2) - (a*x+b*y)^2 = (a*y-b*x)^2 := by ring
end Quench
