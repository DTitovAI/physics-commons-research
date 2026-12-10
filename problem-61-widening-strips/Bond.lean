import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith

namespace SpinGlass

/-- Global reversal in a sector makes one of the two boundary energies nonpositive. -/
theorem reversal_margin {X : Type*} (energy bd : X → ℝ) (flip : X → X)
    (good bad : X) (S : ℝ) (flipEnergy : energy (flip good) = energy good)
    (flipBd : bd (flip good) = -bd good) (floorBd : -S ≤ bd bad)
    (gap : energy good + S < energy bad) :
    ∃ s, (s = good ∨ s = flip good) ∧ energy s + bd s < energy bad + bd bad := by
  by_cases h : bd good ≤ 0
  · exact ⟨good, Or.inl rfl, by linarith⟩
  · exact ⟨flip good, Or.inr rfl, by rw [flipEnergy, flipBd]; linarith⟩

/-- Reinstating a marked edge separates the constrained minima by twice its margin. -/
theorem sector_gap (a b j : ℝ) :
    (b + j) - (a - j) = 2 * (j - (a-b)/2) := by ring

/-- The better orientation gives the smaller of the two disagreement budgets. -/
theorem cheaper_flip (d₁ d₂ a b P G : ℝ) (h₁ : d₁ ≤ 2*a) (h₂ : d₂ ≤ 2*b)
    (budget : min a b ≤ P) (hG : 2*P < G) : d₁ < G ∨ d₂ < G := by
  rcases le_total a b with hab | hba
  · rw [min_eq_left hab] at budget
    left; linarith
  · rw [min_eq_right hba] at budget
    right; linarith

end SpinGlass

#print axioms SpinGlass.reversal_margin
#print axioms SpinGlass.sector_gap
#print axioms SpinGlass.cheaper_flip
