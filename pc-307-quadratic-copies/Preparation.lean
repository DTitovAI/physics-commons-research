import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

open scoped BigOperators InnerProductSpace
namespace BatchPreparation

/-- Counting the addresses and applying their phases gives the same exponent
as applying a phase to each word separately. -/
theorem histogram_sum {X I : Type*} [Fintype X] [Fintype I] [DecidableEq X]
    (address : I → X) (angle : X → ℝ) :
    (∑ x : X, ∑ i : I, if address i = x then angle x else 0)
       = ∑ i : I, angle (address i) := by
  classical
  rw [Finset.sum_comm]
  simp

/-- Success probability of one envelope cell after the flag rotation. -/
theorem cell_weight (p w N : ℝ) (hw : w ≠ 0) (hN : N ≠ 0) :
    (w/(4*N))*(N*p/w) = p/4 := by
  field_simp

/-- One reflection produces exactly the good vector, including its phase.
v is the projection of u onto the good sector. -/
theorem one_round {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    (u v : E) (hu : inner ℂ u u = 1) (hg : inner ℂ u v = (1/4 : ℂ)) :
    (2 * inner ℂ u (u - (2:ℂ) • v)) • u - (u - (2:ℂ) • v) = (2:ℂ) • v := by
  rw [inner_sub_right, inner_smul_right, hu, hg]
  norm_num

/-- One inactive padded input to a diagonal carries only a removable phase. -/
theorem padded_angle (live phase : ℝ) (dummy : ℕ) :
    live + dummy * phase - dummy * phase = live := by ring

end BatchPreparation
#print axioms BatchPreparation.histogram_sum
#print axioms BatchPreparation.cell_weight
#print axioms BatchPreparation.one_round
#print axioms BatchPreparation.padded_angle
