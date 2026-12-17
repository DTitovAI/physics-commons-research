import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Scalar consequences alone, without matrix or infinite-volume claims. -/
namespace SurfaceBounds

theorem interval_cost (l e p h d c : ℝ)
    (hl : 0 < l) (he : 0 < e) (hd : 0 < d) (hc : 0 ≤ c)
    (hp : 0 < p) (hcs : (l * e)^2 ≤ p * h) (cost : d * p ≤ (l + c) * e) :
    d * l / (l + c) ≤ h / (l * e) := by
  have hle : 0 < l * e := mul_pos hl he
  have hlc : 0 < l + c := by linarith
  have hpos : 0 < h := pos_of_mul_pos_right (lt_of_lt_of_le (pow_pos hle 2) hcs) hp.le
  apply (div_le_div_iff₀ hlc hle).2
  apply le_of_mul_le_mul_right _ he
  calc
    _ = d * (l * e)^2 := by ring
    _ ≤ d * (p * h) := mul_le_mul_of_nonneg_left hcs hd.le
    _ = d * p * h := by ring
    _ ≤ ((l + c) * e) * h := mul_le_mul_of_nonneg_right cost hpos.le
    _ = _ := by ring

theorem endpoint (l d c : ℝ) (hl : 0 < l) (hd : 0 < d) (hc : 0 ≤ c) :
    d - (d*c + 2)/l ≤ d*l/(l+c) - 2/l := by
  have h : 0 < l+c := by linarith
  have step : (d*l - d*c)/l ≤ d*l/(l+c) := by
    apply (div_le_div_iff₀ hl h).2
    nlinarith [mul_nonneg hd.le (sq_nonneg c)]
  rw [add_div, ← sub_sub]
  have eq : (d*l - d*c)/l = d - d*c/l := by
    rw [sub_div, mul_div_cancel_right₀ _ hl.ne']
  rw [eq] at step
  linarith

theorem jump_count (start stop u j : ℕ) :
    min stop (u + 2*j) - max start u ≤ 2*j := by omega
end SurfaceBounds
