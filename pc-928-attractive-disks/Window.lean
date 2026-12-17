import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Auxiliary real inequalities for PC-928. The continuum estimates are in proof.md. -/
namespace DiskWindow

theorem entropy_price (b r t : ℝ) (hb : 0 < b) (hr : 0 < r) (ht : 0 < t) :
    2*r*Real.log t - 3*b*t ≤ 2*r*Real.log (2*r/(3*b)) - 2*r := by
  let d := 2*r/(3*b)
  have hd : 0 < d := by
    unfold d
    positivity
  have h := Real.log_le_sub_one_of_pos (div_pos ht hd)
  rw [Real.log_div ht.ne' hd.ne'] at h
  have h' := mul_le_mul_of_nonneg_left h (show 0 ≤ 2*r by positivity)
  have e : 2*r*(t/d - 1) = 3*b*t - 2*r := by
    unfold d
    field_simp
  rw [e] at h'
  change 2*r*Real.log t - 3*b*t ≤ 2*r*Real.log d - 2*r
  linarith

theorem single_bond (R : ℝ) (h : R = 101/100) :
    (R-1)^2 + 1/R < 1 := by
  rw [h]
  norm_num

theorem boundary_payment (b e s n g : ℝ)
    (h : 6*b*s ≤ e*n) :
    -2*e*n - g + 6*b*s ≤ -e*n - g := by linarith

theorem small_strip_or_growth (r old new strip : ℝ)
    (hs : strip ≤ new - old) (h : r*new < strip) :
    old < (1-r)*new := by linarith

theorem covariance (p d err cost : ℝ)
    (hp : (p - 1/2)^2 ≤ err) (hd : d ≤ cost) :
    1/4 - err - cost/2 ≤ p - p^2 - d/2 := by nlinarith

theorem reserve (k : ℝ) (hk : 1 ≤ k) :
    k^11 * (1/k) * (1/k^6) = (k^2)^2 := by
  have h : 0 < k := by linarith
  field_simp

end DiskWindow
