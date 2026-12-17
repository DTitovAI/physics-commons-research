import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace Dilution

theorem reconstruct (d a b p : ℝ) :
    d + p*a + p^2*b = (1-p^2)*d + p^2*(d+a+b) + p*(1-p)*a := by
  ring

-- A strictly negative coefficient forces a violation inside (0,1].
-- c is the linear work per volume, d is the remaining quadratic coefficient.
theorem positive (c d : ℝ)
    (h : ∀ p : ℝ, 0 < p → p ≤ 1 → 0 ≤ p*c + p^2*d) : 0 ≤ c := by
  by_contra hc
  have hneg : c < 0 := lt_of_not_ge hc
  have he := h 1 (by norm_num) (le_refl 1)
  have hd : 0 < d := by nlinarith
  let p := -c / (2*d)
  have hp : 0 < p := div_pos (neg_pos.mpr hneg) (by linarith)
  have hu : p ≤ 1 := by
    apply (div_le_iff₀ (by linarith : 0 < 2*d)).mpr
    nlinarith
  have hid : p*(2*d) = -c := div_mul_cancel₀ _ (by linarith)
  have ht : c+p*d < 0 := by linarith
  have hb := mul_neg_of_pos_of_neg hp ht
  have ha := h p hp hu
  nlinarith

end Dilution
