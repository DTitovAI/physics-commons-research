import Mathlib.LinearAlgebra.Dimension.Finrank
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Abel

namespace ScarQuotient

variable {D H : Type*} [AddCommGroup D] [Module ℝ D]
    [AddCommGroup H] [Module ℝ H]

/-- Membership in the image of the locally annihilating densities must allow a
different representative with the same physical translate sum. -/
theorem class_zero (E : D →ₗ[ℝ] H) (P : Submodule ℝ D) (x : D) :
    E x ∈ P.map E ↔ x ∈ P ⊔ LinearMap.ker E := by
  constructor
  · rintro ⟨y, hy, he⟩
    apply Submodule.mem_sup.mpr
    refine ⟨y, hy, x-y, ?_, by abel⟩
    change E (x-y) = 0
    rw [map_sub, he, sub_self]
  · intro hx
    obtain ⟨a, ha, b, hb, rfl⟩ := Submodule.mem_sup.mp hx
    refine ⟨a, ha, ?_⟩
    change E b = 0 at hb
    rw [map_add, hb, add_zero]

/-- A change of ring length with the same two density kernels preserves the
equivalence relation on coefficients of any chosen list of representatives. -/
theorem compare_classes {H' : Type*} [AddCommGroup H'] [Module ℝ H']
    (E : D →ₗ[ℝ] H) (F : D →ₗ[ℝ] H') (P : Submodule ℝ D)
    (h : LinearMap.ker E = LinearMap.ker F) (x y : D) :
    E x - E y ∈ P.map E ↔ F x - F y ∈ P.map F := by
  rw [← map_sub, ← map_sub, class_zero, class_zero, h]

end ScarQuotient

#print axioms ScarQuotient.class_zero
#print axioms ScarQuotient.compare_classes
