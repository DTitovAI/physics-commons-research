import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Auxiliary scalar estimates only. -/
namespace HistoryRecords

theorem recover_error (b e good bad : ℝ)
    (hg : good ≤ (b-1)*e) (hb : bad ≤ e) :
    good+bad ≤ b*e := by nlinarith

theorem binary_Cauchy (a b c d : ℝ) :
    (a*b+c*d)^2 ≤ (a^2+c^2)*(b^2+d^2) := by
  nlinarith [sq_nonneg (a*d-c*b)]

theorem saturation (c s : ℝ) (h : c^2+s^2=1) :
    ((c+s)^2/2 - 1/2)^2 = s^2*(1-s^2) := by
  have h1 : (c+s)^2/2 - 1/2 = c*s := by nlinarith
  have h2 : 1-s^2=c^2 := by linarith
  rw [h1,h2]
  ring

theorem many_labels (c s q : ℝ) (h : c^2+s^2=1) :
    (c+s)^2/2*(1-q) + (c-s)^2/2*q - 1/2 = s*c*(1-2*q) := by
  nlinarith

theorem insertion (m p q : ℝ) (hp : p ≤ 1)
    (hc : p ≤ m*q) (hm1 : 1 ≤ m) :
    m*(p-q) ≤ m-1 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hm1) (sub_nonneg.mpr hp)]

end HistoryRecords
