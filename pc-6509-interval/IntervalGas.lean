import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Auxiliary real and finite inequalities used in the interval argument.
The Gibbs measures and their weak limits are treated in the manuscript.
-/
noncomputable section
namespace IntervalGas
open Finset

theorem windowDifference (x y : ℝ) : (x-y)^2 ≤ 2*x^2+2*y^2 := by
  nlinarith [sq_nonneg (x+y)]

theorem oneReplacement (h r cost : ℝ) (hc : cost ≤ (h+r)^2) :
    cost-h^2 ≤ 2*r*h + r^2 := by
  linarith

theorem midpointDeficit (x y u v w k : ℝ)
    (h : w - (k/2)*((x+y)/2)^2 ≤ ((u-(k/2)*x^2)+(v-(k/2)*y^2))/2) :
    (k/8)*(x-y)^2 ≤ (u+v)/2 - w := by
  linarith

theorem gapCost {α : Type*} (s : Finset α) (diff deficit scale : α → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ deficit i) (hg : ∀ i ∈ s, 0 ≤ scale i)
    (h : ∀ i ∈ s, (diff i)^2 ≤ deficit i * scale i) :
    (∑ i ∈ s, |diff i|)^2 ≤ (∑ i ∈ s, deficit i) * ∑ i ∈ s, scale i := by
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul s hf hg
  intro i hi
  simpa only [sq_abs] using h i hi

def clip (n x : ℝ) := min n (max 0 x)

theorem clippedCounts (n x y : ℝ) :
    |clip n x - clip n y| ≤ |x-y| := by
  have aux (u v : ℝ) : clip n u - clip n v ≤ |u-v| := by
    have h : u ≤ v + |u-v| := by linarith [le_abs_self (u-v)]
    have he := abs_nonneg (u-v)
    have hh : max 0 u ≤ max 0 v + |u-v| := by
      apply max_le
      · linarith [le_max_left (0:ℝ) v]
      · linarith [le_max_right (0:ℝ) v]
    unfold clip
    rcases le_total n (max 0 v) with hv | hv
    · rw [min_eq_left hv]
      linarith [min_le_left n (max 0 u)]
    · rw [min_eq_right hv]
      linarith [min_le_right n (max 0 u)]
  rw [abs_le]
  have ha := aux y x
  rw [abs_sub_comm y x] at ha
  exact ⟨by linarith, aux x y⟩

theorem meanSpan (x₀ x₁ m : ℝ) (hm : 0 < m) :
    |(x₁-x₀)/m - 1| = |x₁-x₀-m|/m := by
  rw [show (x₁-x₀)/m - 1 = (x₁-x₀-m)/m by field_simp, abs_div, abs_of_pos hm]

theorem dyadicStep (D M L S E : ℝ) (hm : 0 < M) (hl : M ≤ L)
    (h : (M*L*D)^2 ≤ M*L*S*(2*E)) :
    D^2 ≤ 2*S*E/M^2 := by
  have hx : 0 < L := hm.trans_le hl
  apply (le_div_iff₀ (sq_pos_of_pos hm)).mpr
  apply le_of_mul_le_mul_right _ (mul_pos hm hx)
  have h' : 0 ≤ (L-M)*M^2*L*D^2 :=
    mul_nonneg (mul_nonneg (mul_nonneg (sub_nonneg.mpr hl) (pow_nonneg hm.le _)) hx.le)
      (sq_nonneg D)
  linarith

theorem phaseError (phase gap : ℝ) (h : 0 ≤ phase) (h' : phase ≤ 1) :
    |phase*gap-phase| ≤ |gap-1| := by
  rw [show phase*gap-phase = phase*(gap-1) by ring, abs_mul, abs_of_nonneg h]
  exact mul_le_of_le_one_left (abs_nonneg _) h'

#print axioms windowDifference
#print axioms oneReplacement
#print axioms midpointDeficit
#print axioms gapCost
#print axioms clippedCounts
#print axioms meanSpan
#print axioms dyadicStep
#print axioms phaseError
end IntervalGas
