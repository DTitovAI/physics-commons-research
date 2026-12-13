import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar steps of the early/late comparison. -/
namespace Onset

theorem ordered_pair (a b x y : ℝ) (h₁ : b ≤ a) (h₂ : y ≤ x) :
    0 ≤ a*x+b*y-a*y-b*x := by
  linarith only [mul_nonneg (sub_nonneg.mpr h₁) (sub_nonneg.mpr h₂)]

theorem signed_average (early late pos neg Q loss : ℝ)
    (he : early ≤ Q*pos) (hl : late = pos-neg) (hn : neg ≤ loss*pos)
    (hq : 0 ≤ Q) (hd : loss ≤ 1) :
    (1-loss)*early ≤ Q*late := by
  have h := mul_le_mul_of_nonneg_left he (sub_nonneg.mpr hd)
  have j := mul_le_mul_of_nonneg_left hn hq
  rw [hl]
  linarith only [h,j]

theorem shared_tail (early late m E k : ℝ) (hk : 0 ≤ k)
    (hu : late ≤ (1+E)*m) (hE : 0 ≤ E) (hs : E ≤ 1)
    (hd : (1-E)*k*m ≤ early-late) :
    ((1+E)+(1-E)*k)*late ≤ (1+E)*early := by
  have h := mul_le_mul_of_nonneg_left hu (mul_nonneg (sub_nonneg.mpr hs) hk)
  have j := mul_le_mul_of_nonneg_left hd (show 0 ≤ 1+E by linarith)
  linarith only [h,j]

theorem incompatible (early late Q F loss : ℝ)
    (hl : 0 < late) (hd : loss ≤ 1) (gap : Q < (1-loss)*F)
    (h₁ : (1-loss)*early ≤ Q*late) (h₂ : F*late ≤ early) : False := by
  have h := mul_lt_mul_of_pos_right gap hl
  have j := mul_le_mul_of_nonneg_left h₂ (sub_nonneg.mpr hd)
  linarith only [h,j,h₁]

theorem moment_test (pos neg z v loss : ℝ) (h : (1+loss)*z ≤ loss)
    (hv : 0 ≤ v) (hl : 0 ≤ loss)
    (hp : v*(1-z) ≤ pos) (hn : neg ≤ v*z) : neg ≤ loss*pos := by
  have h₁ := mul_le_mul_of_nonneg_left hp hl
  have h₂ := mul_le_mul_of_nonneg_left h hv
  linarith only [h₁,h₂,hn]

end Onset
