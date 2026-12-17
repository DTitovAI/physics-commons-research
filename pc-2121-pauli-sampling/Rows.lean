import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/- Scalar estimates for the finite-entry and transcript arguments. -/
namespace RepeatedPauli

theorem row_budget (b d : ℝ) (hd : 0 < d) (hb : d ≤ b) :
    2 * (b-1) * (1 / (16*b^2)) ≤ 1/d - 1 / (16*b^2) := by
  have hp : 0 < b := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left hb hp.le, sq_nonneg b]

theorem compression (r l h k : ℝ) (hr : 2 ≤ r) (hl : 16*r^2 ≤ l)
    (hh : h ≤ r) (hk : l / (8*r) < k) :
    l / (16*r) < k-h := by
  have hp : 0 < r := by linarith
  field_simp at hk ⊢
  nlinarith [mul_le_mul_of_nonneg_right hh hp.le]

theorem retained_sites (r l z c : ℝ) (hr : 0 < r)
    (hz : z ≤ l / (8*r)) (hc : l / (4*r) ≤ c) :
    l / (8*r) ≤ c-z := by
  field_simp at hz hc ⊢
  linarith

theorem posterior (p k : ℝ) (hk : 0 < k) : (p/k)/(1/k) = p := by
  field_simp

theorem total_variation (e : ℝ) (he : 0 < e) :
    5*e/8 + e/8 + e/8 < e := by linarith

end RepeatedPauli
