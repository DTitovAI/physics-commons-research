import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace PeriodicSelection

theorem stability (d k r : ℝ) (h : k < 1)
    (ineq : d ≤ r+k*d) : d ≤ r/(1-k) := by
  apply (le_div_iff₀ (sub_pos.mpr h)).mpr
  linarith

theorem lowerSlope (h d y k : ℝ) (hk : k < 1) (hn : 0 ≤ k)
    (upper : d*(1-k) ≤ h) (lower : h-k*d ≤ y) :
    h*(1-2*k)/(1-k) ≤ y := by
  apply (div_le_iff₀ (sub_pos.mpr hk)).mpr
  have h1 := mul_le_mul_of_nonneg_left upper hn
  have h2 := mul_le_mul_of_nonneg_right lower (sub_nonneg.mpr hk.le)
  linarith

theorem orderedSpeed (a b C : ℝ)
    (bound : ∀ t : ℝ, 0 ≤ t → (a-b)*t ≤ C) : a ≤ b := by
  by_contra! h
  have e := bound 0 le_rfl
  simp at e
  have hpos : 0 < a-b := by linarith
  have c := bound ((C+1)/(a-b)) (by positivity)
  rw [mul_div_cancel₀ _ hpos.ne'] at c
  linarith

theorem cycle (v w m : ℝ) (h : v < w) :
    m*(v/(w-v))-(m*w)/(w-v) = -m := by
  have hn := (sub_pos.mpr h).ne'
  field_simp
  ring

theorem defectAbsorption (B H k : ℝ) (hB : 0 ≤ B)
    (hk : k ≤ 1/2) (bound : B ≤ H+k*B) : B ≤ 2*H := by
  nlinarith [mul_le_mul_of_nonneg_right hk hB]

end PeriodicSelection
