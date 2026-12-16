import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace CriticalWidth

-- A shell is separated from both its neighbors and the outer edge.
theorem shell (R h s i : ℝ) (hs : 5*s*h ≤ R) (hh : 32 ≤ h)
    (hi : i + 1 ≤ s) :
    R+5*i*h+h+h < 2*R ∧ 2*(h+1)<5*h ∧ h/10+2<h/2 := by
  have hb := mul_le_mul_of_nonneg_right hi (show 0 ≤ h by linarith)
  refine ⟨?_, ?_, ?_⟩ <;> linarith

theorem gridTail (q R t : ℝ) (ht : 0 ≤ t) (ha : t ≤ 625*q) (hb : q ≤ 8*R) :
    t^2 ≤ (8*625^2)*q*min q R := by
  have hq : 0 ≤ q := by linarith
  have hw : q ≤ 8 * min q R := by
    rcases le_total q R with h|h
    · rw [min_eq_left h]; linarith
    · rw [min_eq_right h]; linarith
  have h1 := mul_le_mul_of_nonneg_right hw hq
  have h2 := mul_nonneg (sub_nonneg.mpr ha) (show 0 ≤ 625*q+t by linarith)
  nlinarith

theorem probabilityReduction (p q b u : ℝ)
    (hq : q ≤ 16*u) (h1 : |p-q| ≤ u/32)
    (h2 : |b-q| ≤ q/512) : |p-b| ≤ u/16 := by
  rw [abs_le] at h1 h2 ⊢
  constructor <;> linarith

theorem conditioning (u e : ℝ) (hu : 0 < u) (he : e ≤ u/50) :
    2*e < (u-e)/20 := by
  linarith

#print axioms shell
#print axioms gridTail
#print axioms probabilityReduction
#print axioms conditioning
end CriticalWidth
