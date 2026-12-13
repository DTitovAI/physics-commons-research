import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/- Algebraic checks for PC-951. All analytic estimates are in the written proofs. -/
namespace ScaleChecks

/-- Normalized work inequality, with t = (H_N / n)^(1/4).
The four non-viscous terms after clipping are bounded by 4t. -/
theorem clipped (t r D : ℝ) (ht : 0 < t) (hu : t ≤ 1)
    (h : D ≤ r + t^2 + t + t^3 + t) : D ≤ r + 4*t := by
  have h2 : t^2 ≤ t := by nlinarith
  have h3 : t^3 ≤ t^2 := by nlinarith [mul_le_mul_of_nonneg_left h2 ht.le]
  linarith

theorem necessary (H n d t : ℝ) (hn : 0 ≤ n) (hd : 0 ≤ d)
    (hh : H = n*t^4) (hgap : d ≤ 4*t) : n*(d/4)^4 ≤ H := by
  rw [hh]
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by linarith) (by linarith) 4) hn

/-- Here s = sqrt N. -/
theorem shear_balance (s nu x y : ℝ)
    (hv : nu*s^6 ≤ 1) (hx : x*s^3 ≤ 1) (hy : y*s^5 ≤ 1) :
    (nu*s^4 + s*x + s^3*y)*s^2 ≤ 3 := by
  linarith only [hv, hx, hy]

/-- Parity recurrence with h^3 = epsilon. -/
theorem centered (h j a b c : ℝ)
    (step : a-c = 2*h^3*(1+j^2)*b) :
    c-a = 2*h*(-(h^2+(j*h)^2)*b) := by
  linarith only [step]

theorem tail (h M A B r : ℝ) (h0 : 0 ≤ h)
    (high : M^2*A ≤ h^2*B) (energy : h^3*B ≤ r) :
    M^2*(h*A) ≤ r := by
  linarith only [energy, mul_le_mul_of_nonneg_left high h0]

end ScaleChecks
