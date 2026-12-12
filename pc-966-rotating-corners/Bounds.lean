import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Auxiliary implications used in branch.md. -/
namespace Vortex

theorem cut (A B C c v : ℝ) (hv : 0 ≤ v) (hv' : v ≤ 1)
    (hA : c ≤ A) (hB : B ≤ c) (hC : C ≤ c) :
    0 ≤ A - (1 - v) * B - v * C := by
  nlinarith [mul_le_mul_of_nonneg_left hB (sub_nonneg.mpr hv'),
             mul_le_mul_of_nonneg_left hC hv]

theorem speed (A B c v : ℝ) (hv : 0 ≤ v) (hv' : v < 1)
    (hA : c ≤ A) (hB : B ≤ c) (h : A - v * B < 1 - v) : c < 1 := by
  by_contra! h'
  nlinarith [mul_le_mul_of_nonneg_left hB hv,
             mul_nonneg (sub_nonneg.mpr hv'.le) (sub_nonneg.mpr h')]

theorem derivative (p F c e q t γ z : ℝ) (h : p - F ≤ -t * (q - e))
    (hF : F = c*q) (hγ : γ*z ≤ (t-c)*(q-e)) : γ*z ≤ c*e-p := by
  rw [hF] at h
  linarith

theorem clip (base term w : ℝ) (hw : 0 ≤ w) (hw' : w ≤ 1) :
    base + w * term ≤ max base (base + term) := by
  rcases le_total term 0 with h | h
  · exact le_max_of_le_left (by nlinarith)
  · exact le_max_of_le_right (by nlinarith)

theorem excludeDisk (I s k : ℝ) (h : 0 < I) (h' : k*I ≤ s*I) : k ≤ s :=
  le_of_mul_le_mul_right h' h

theorem sector (J d z err : ℝ) (hJ : 0 < J) 
    (h : |J * (d^2 - z^2)| ≤ err * (d^2 + z^2)) (hs : 2*err ≤ J) :
    d^2 ≤ 3*z^2 ∧ z^2 ≤ 3*d^2 := by
  have h' := abs_le.mp h
  have g := mul_le_mul_of_nonneg_right hs (show 0 ≤ d^2+z^2 by positivity)
  constructor
  · apply le_of_mul_le_mul_left _ hJ
    nlinarith [h'.2]
  · apply le_of_mul_le_mul_left _ hJ
    nlinarith [h'.1]

end Vortex
