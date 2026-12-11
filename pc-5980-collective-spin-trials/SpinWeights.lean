import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace CollectiveSpinTrials

/-- Algebraic form of the energy in an isotropic exchange magnet in a field. -/
theorem energy_identity (s t m : ℝ) :
    t * (t + 1) - (2 * s + 1) * m + s ^ 2 =
      (t - s) ^ 2 + (2 * s + 1) * (t - m) := by ring

/-- Exactly the highest-weight vector of the selected spin can have zero energy. -/
theorem energy_zero (s t m : ℝ) (hs : 0 ≤ s) (hm : m ≤ t) :
    t * (t + 1) - (2 * s + 1) * m + s ^ 2 = 0 ↔ t = s ∧ m = t := by
  rw [energy_identity]
  have hpos : 0 < 2 * s + 1 := by linarith
  have hterm : 0 ≤ (2 * s + 1) * (t - m) := mul_nonneg hpos.le (sub_nonneg.mpr hm)
  constructor
  · intro h
    have hsquare : (t - s) ^ 2 = 0 := by linarith [sq_nonneg (t-s)]
    have heq : t = s := by nlinarith
    have hprod : (2 * s + 1) * (t - m) = 0 := by linarith
    have htm : t - m = 0 := (mul_eq_zero.mp hprod).resolve_left (ne_of_gt hpos)
    exact ⟨heq, by linarith⟩
  · rintro ⟨rfl, rfl⟩
    ring

/-- Total number of magnetic labels for an even block of 2q spins. -/
theorem even_labels (q : ℕ) :
    (∑ j ∈ Finset.range (q+1), (2*j+1)) = (q+1)^2 := by
  induction q with
  | zero => simp
  | succ q ih =>
    rw [Finset.sum_range_succ, ih]
    ring

/-- Total number of magnetic labels for an odd block of 2q+1 spins. -/
theorem odd_labels (q : ℕ) :
    (∑ j ∈ Finset.range (q+1), (2*j+2)) = (q+1)*(q+2) := by
  induction q with
  | zero => simp
  | succ q ih =>
    rw [Finset.sum_range_succ, ih]
    ring

end CollectiveSpinTrials
