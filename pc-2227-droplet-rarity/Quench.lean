import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

namespace DropletQuench

open scoped BigOperators

theorem groupedCollision {α β : Type*} (energies : Finset β)
    (fiber : β → Finset α) (w : α → ℝ) (bound : ℝ)
    (h : ∀ e ∈ energies, ((fiber e).card : ℝ) ≤ bound) :
    (∑ e ∈ energies, (∑ k ∈ fiber e, w k)^2) ≤
      bound * ∑ e ∈ energies, ∑ k ∈ fiber e, (w k)^2 := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro e he
  calc
    (∑ k ∈ fiber e, w k)^2 ≤
        ((fiber e).card : ℝ) * ∑ k ∈ fiber e, (w k)^2 :=
      by simpa using Finset.sum_mul_sq_le_sq_mul_sq (fiber e) (fun _ => (1 : ℝ)) w
    _ ≤ bound * ∑ k ∈ fiber e, (w k)^2 :=
      mul_le_mul_of_nonneg_right (h e he) (Finset.sum_nonneg (fun k _ => sq_nonneg (w k)))

theorem radialPair (x y r : ℝ) (h : x^2+y^2=1) :
    (1-r*x)^2+(r*y)^2 = (1-r)^2+r*((1-x)^2+y^2) := by
  linear_combination (r^2-r)*h

theorem certifiedSaddle :
    ((6/5:ℚ)*(12/25)-(6/5)^2/4+(6/5)^4/32-(6/5)^6/144) =
      260064/1000000 := by norm_num

theorem rateOrdering :
    ((12/11:ℚ)*(694/1000)-1/2 < 258/1000) ∧
    ((258/1000:ℚ) < 260/1000) ∧ ((260/1000:ℚ)<260064/1000000) := by
  norm_num

end DropletQuench
