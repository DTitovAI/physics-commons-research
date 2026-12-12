import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/- Scalar steps for the comparison schedule. The weak equations are treated on paper. -/
namespace Switch
open Real

theorem tail (p q : ℝ) (h : 4*q ≤ p) : p + 4/3*q ≤ 4/3*p := by
  linarith

theorem timeCredit (p q L : ℝ) (hq : 0 < q) (h : 4*q ≤ p) (hL : 0 < L) :
    log (p/q)/(2*L) ≤ log (p/(2*q))/L := by
  have hp : 0 < p := by linarith
  have hd : 0 < 2*q := by positivity
  have h4 : 2*log 2 ≤ log (p/q) := by
    have h2 : (2:ℝ)^2 ≤ p/q := by
      apply (le_div_iff₀ hq).2
      linarith
    have e := Real.log_le_log (by positivity) h2
    rw [Real.log_pow] at e
    push_cast at e
    exact e
  rw [Real.log_div hp.ne' hd.ne', Real.log_mul (by norm_num) hq.ne']
  rw [Real.log_div hp.ne' hq.ne'] at h4 ⊢
  field_simp
  linarith

theorem growth (p q L t : ℝ) (hp : 0 < p) (hq : 0 < q) (hL : 0 < L)
    (ht : t ≤ log (p/(2*q))/L) : exp (L*t) ≤ p/(2*q) := by
  rw [← Real.exp_log (show 0 < p/(2*q) by positivity), Real.exp_le_exp]
  rw [mul_comm]
  exact (le_div_iff₀ hL).mp ht

theorem step (p q x r s : ℝ) (hq : 0 < q) (hx : x ≤ 4*q) (hr : r ≤ 2*q)
    (hs : 0 ≤ s) (h : s ≤ p/(2*q)) : s*(x+r) ≤ 3*p := by
  have h1 := (le_div_iff₀ (by positivity : 0 < 2*q)).mp h
  have h2 : s*(x+r) ≤ s*(6*q) := mul_le_mul_of_nonneg_left (by linarith) hs
  linarith

theorem change (p x y : ℝ) (hx : x ≤ 3*p) (hy : y ≤ p) : x+y ≤ 4*p := by
  linarith

theorem currentError (p q x : ℝ) (hx : x ≤ 3*p) (h : 4*q ≤ p) (hp : 0 ≤ p) :
    x + 4/3*q ≤ 4*p := by
  linarith

theorem ball (s H c T r : ℝ) (h : r ≤ c*T/2) (hH : 0 ≤ H) :
    (c*T/2)*H-s ≤ c*T*H-(s+H*r) := by
  linarith only [mul_le_mul_of_nonneg_left h hH]

end Switch
