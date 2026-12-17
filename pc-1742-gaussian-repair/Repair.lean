import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace FrameRepair

theorem pair_cancel (n : ℕ) (p : ℕ → ℝ) (g : ℕ → ℕ → ℝ)
    (h : ∀ i j, g i j = -(g j i)) :
    (∑ i ∈ Finset.range n, ∑ j ∈ Finset.range n, p i * p j * g i j) = 0 := by
  let V (i j : ℕ) := p i * p j * g i j
  have neg : (∑ i ∈ Finset.range n, ∑ j ∈ Finset.range n, V i j) =
      -(∑ i ∈ Finset.range n, ∑ j ∈ Finset.range n, V i j) := by
    conv_lhs => rw [Finset.sum_comm]
    rw [← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl
    intro i _
    rw [← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl
    intro j _
    dsimp [V]
    rw [h j i]
    ring
  dsimp [V] at neg
  linarith

theorem nonneg_response (p a u e r s g : ℝ)
    (hp : 0 ≤ p) (ha : 0 ≤ a) (hr : 0 ≤ r)
    (hs : s ≤ 1+u) (hg : -(8*e) ≤ g) (hn : a*(1+u+8*e) = 1) :
    0 ≤ p*(1+a*(r-s+g)) := by
  apply mul_nonneg hp
  have t : 0 ≤ a*(1+u+8*e+(r-s+g)) := mul_nonneg ha (by linarith)
  linarith

theorem matrix_entry (z b avgB L y avgY : ℝ) :
    (z+L*y-b) - (z+L*avgY-avgB) + (b-avgB) = L*(y-avgY) := by ring

theorem softmax_step (bound score logCost value frozen covariance : ℝ)
    (h : score - frozen ≤ bound) (hcost : value-score ≤ logCost)
    (hc : 0 ≤ covariance) :
    value-(frozen+covariance) ≤ bound + logCost := by linarith

theorem qutrit_normalization :
    (5/4 : ℝ)*(7/12)-1/12-3/8+(7/12)/8 = 11/32 ∧
    (5/4 : ℝ)*(5/4) = 25/16 ∧ (3/8 : ℝ)*(5/4) = 15/32 := by
  constructor
  · ring
  · constructor <;> ring

end FrameRepair
