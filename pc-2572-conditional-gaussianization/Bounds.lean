import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace GaussianTest

theorem schur_column (v c r : ℝ) (hv : 0 < v)
    (h : ∀ t : ℝ, 0 ≤ v*t^2 - 2*c*t + r) :
    c^2 ≤ r*v := by
  have h' := mul_nonneg (h (c/v)) (sq_nonneg v)
  have h₁ : (c/v)*v = c := div_mul_cancel₀ c (ne_of_gt hv)
  have h₂ : (c/v)^2*v^2 = c^2 := by rw [← mul_pow,h₁]
  have h₃ : v*(r*v-c^2) = (v*(c/v)^2 - 2*c*(c/v)+r)*v^2 := by
    calc
      _ = r*v^2 + v*((c/v)^2*v^2) - 2*c*((c/v)*v)*v := by rw [h₂,h₁]; ring
      _ = _ := by ring
  by_contra! hc
  exact (not_lt_of_ge (h₃.symm ▸ h' : 0 ≤ v*(r*v-c^2))) (mul_neg_of_pos_of_neg hv (sub_neg.mpr hc))

theorem characteristic_correction (x y u m k : ℝ) :
    -(y*(x*k+u*y*m)) + u*m*y^2 = -x*k*y := by ring

theorem positive_record_density (c : ℝ) (h : -1 ≤ c) :
    1 / 2 ≤ 1 + c / 2 := by linarith

theorem probe_identity (v s x v0 : ℝ) :
    v - s*x^2 + v0*x^2 = v + (v0-s)*x^2 := by ring

theorem scalar_riccati (f c d e g : ℝ) :
    2*f*e^2*d*g - e^4*d^2*c^2 =
    (2*f*g - e^2*d*c^2)*e^2*d := by ring

theorem squeezed_algebra (a k r : ℝ) (hr : r^2 = a^2 + 4*k^2) :
    (a+r)^2 - 2*a*(a+r) - 4*k^2 = 0 := by nlinarith

end GaussianTest
