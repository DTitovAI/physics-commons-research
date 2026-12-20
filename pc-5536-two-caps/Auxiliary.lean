import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

open Finset
namespace SpectralDual

-- Scalar step after the sine and weighted-error budgets have been established.
theorem combine {ι : Type*} [Fintype ι] (x w : ι → ℝ) (g μ v ν b : ℝ)
    (hμ : 0 ≤ μ) (ha : ∀ i, |x i| ≤ μ*w i)
    (hw : ∑ i, w i ≤ g) (hb : |b| ≤ ν*v) :
    |b+∑ i, x i| ≤ ν*v + μ*g := by
  calc
    _ ≤ |b| + |∑ i, x i| := abs_add_le _ _
    _ ≤ ν*v + ∑ i, |x i| := add_le_add hb (Finset.abs_sum_le_sum_abs _ _)
    _ ≤ ν*v + ∑ i, μ*w i := add_le_add le_rfl (Finset.sum_le_sum fun i _ => ha i)
    _ ≤ _ := by rw [← Finset.mul_sum]; exact add_le_add le_rfl (mul_le_mul_of_nonneg_left hw hμ)

theorem equality (L μ ch v : ℝ) :
    (L-μ*ch)*v+μ*(v*ch)=v*L := by ring

end SpectralDual
