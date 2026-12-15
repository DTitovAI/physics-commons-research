import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Analysis.SpecialFunctions.Log.Basic

namespace Angular

theorem tangentBalance (m t : ℝ) (h : t^2 = m*(m+1)) :
    (m+1)*(t-m)^2 = m*(1-(t-m))^2 := by
  nlinarith

theorem tangentSlope (m t : ℝ) :
    (m+1)*(t-m)+m*(1-(t-m)) = t := by ring

theorem majorant (m t u v : ℝ) (hm : 0 ≤ m) (h : t^2 = m*(m+1))
    (huv : v ≤ u) :
    0 ≤ (m+1)*(t-m)^2*u - m*(1-(t-m))^2*v := by
  rw [tangentBalance m t h]
  exact sub_nonneg.mpr (mul_le_mul_of_nonneg_left huv
    (mul_nonneg hm (sq_nonneg _)))

theorem seriesBound (n : ℝ) (h : 0 ≤ n) :
    12 ≤ (2*n+3)*(2*n+4) := by nlinarith

theorem nearOrigin (s x : ℝ) (hs : 0 ≤ s) (hx : 0 ≤ x)
    (hc : x ≤ 1 / (4*(1+s))) :
    1-x/(48*(1+s)) ≤ 1-x^2/12 := by
  have hp : 0 < 1+s := by linarith
  have h := (le_div_iff₀ (show 0 < 4*(1+s) by positivity)).mp hc
  have p := mul_le_mul_of_nonneg_left h hx
  field_simp
  nlinarith

theorem largeMode (s : ℝ) (hs : 1 ≤ s) :
    1 / (72*s^2) ≤ 1 / (12*s^2+6) - 1 / (24*s^2) := by
  have hp : 0 < s := by linarith
  field_simp
  nlinarith

theorem signTransfer (w w₀ H : ℝ)
    (hs : (w ≤ w₀ ∧ H ≤ 0) ∨ (w₀ ≤ w ∧ 0 ≤ H)) :
    w₀*H ≤ w*H := by
  rcases hs with ⟨a,b⟩ | ⟨a,b⟩
  · exact mul_le_mul_of_nonpos_right a b
  · exact mul_le_mul_of_nonneg_right a b

theorem compare (s T b μ G F D w : ℝ)
    (hs : 0 ≤ s) (hm : 0 < μ) (hT : μ*T^2=b^2)
    (hd : 1/(100*(1+s)^2) ≤ D) (hw : 1/(64*(1+s)^2) ≤ w)
    (h : T^2*(w*D) ≤ F-G) :
    μ*G + b^2/(6400*(1+s)^4) ≤ μ*F := by
  have p : 0 < 1+s := by linarith
  have wd := mul_le_mul hw hd (by positivity) (by exact le_trans (by positivity) hw)
  have q := le_trans (mul_le_mul_of_nonneg_left wd (sq_nonneg T)) h
  have r := mul_le_mul_of_nonneg_left q hm.le
  rw [← hT]
  field_simp at r ⊢
  linarith

end Angular
#print axioms Angular.majorant
#print axioms Angular.nearOrigin
#print axioms Angular.largeMode
#print axioms Angular.signTransfer
#print axioms Angular.compare
