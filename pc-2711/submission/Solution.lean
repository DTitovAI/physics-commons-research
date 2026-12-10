import Mathlib.Algebra.Group.Defs
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ControlledGate

variable {I J G : Type*} [AddCommGroup G]

/-- Additive exponents of the row/column dephasing invariant. -/
def dephase (m : I → J → G) (a : I) (b : J) (i : I) (j : J) : G :=
  m i j - m i b - m a j + m a b

theorem sameDephasingIff (m w : I → J → G) (a : I) (b : J) :
    (∀ i j, dephase m a b i j = dephase w a b i j) ↔
    (∃ r : I → G, ∃ c : J → G, ∀ i j, m i j = w i j + r i + c j) := by
  constructor
  · intro h
    refine ⟨fun i => m i b - w i b, fun j => m a j - w a j - (m a b - w a b), ?_⟩
    intro i j
    calc
      m i j = dephase m a b i j + m i b + m a j - m a b := by unfold dephase; abel
      _ = dephase w a b i j + m i b + m a j - m a b := by rw [h]
      _ = _ := by
        unfold dephase
        abel_nf
        ac_rfl
  · rintro ⟨r, c, h⟩ i j
    unfold dephase
    simp only [h]
    abel

/-- The continuous version of the counting bound in the Hall matching proof. -/
theorem hallRectangleBound (d k : ℝ) : 4*k*(d-k+1) ≤ (d+1)^2 := by
  nlinarith [sq_nonneg (2*k-d-1)]

end ControlledGate

#print axioms ControlledGate.sameDephasingIff
#print axioms ControlledGate.hallRectangleBound
