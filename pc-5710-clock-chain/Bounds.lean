import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Scalar steps in the spacing and correlation diagnostics. -/
namespace ClockChain

theorem kernel_distance (x y a b : ℝ) (hx : x ≤ 0) (hy : y ≤ 0) :
    (x-y)^2 + (a-b)^2 ≤ (x+y)^2 + (a-b)^2 := by
  nlinarith [mul_nonneg_of_nonpos_of_nonpos hx hy]

theorem clock_pair (u v : ℝ) :
    -(3/2 : ℝ)*u - (3/2 : ℝ)*v =
      -3*((u+v)/2) := by ring

theorem exact_depth_damping (d a b p H : ℝ) :
    2*d*p - 3*(a*H + b*d) = -((-2*p + 3*b)*d) - 3*a*H := by ring

theorem covariance_step (x y r s t : ℝ) (h : x + y = r*(s+t)) (hr : 0 < r) :
    (x+y)/r = s+t := by
  apply (div_eq_iff hr.ne').2
  rw [h, mul_comm]

theorem overlap_lower_bound (F W M : ℝ) (hm : 0 < M)
    (h : F/2 ≤ W/M) : F/2*M ≤ W :=
  (le_div_iff₀ hm).1 h

theorem finite_resolution (D t k e : ℝ)
    (he : 0 < e) (hk : 0 < k) (h : D*t/e ≤ k) :
    D*t/k ≤ e := by
  have aux := (div_le_iff₀ he).1 h
  rw [div_le_iff₀ hk, mul_comm e]
  exact aux

end ClockChain
