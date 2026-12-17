import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Finite Hilbert-space algebra and pressure slopes, probabilistic inputs explicit. -/
namespace Window

theorem bessel {ι : Type*} (s : Finset ι) (w g h : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (proj : (∑ i ∈ s, w i * g i * h i) = ∑ i ∈ s, w i * h i ^ 2) :
    (∑ i ∈ s, w i * h i ^ 2) ≤ ∑ i ∈ s, w i * g i ^ 2 := by
  have n : 0 ≤ ∑ i ∈ s, w i * (g i - h i)^2 :=
    Finset.sum_nonneg (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))
  have q : (∑ i ∈ s, w i * (g i - h i)^2) =
       (∑ i ∈ s, w i * g i ^ 2) + (∑ i ∈ s, w i * h i ^ 2)
          - 2 * (∑ i ∈ s, w i * g i * h i) := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i _
    ring
  linarith

theorem signed_bound (b cost a d : ℝ)
    (ha : |a| ≤ b) (hd : |d| ≤ b) (hc : cost = a-d) : |cost| ≤ 2*b := by
  rw [hc]
  exact (abs_sub a d).trans (by linarith)

theorem slopes (h p0 pm pp x : ℝ)
    (hp : 0 < h) (l : pm ≥ p0 - h*x) (r : pp ≥ p0 + h*x) :
    (p0-pm)/h ≤ x ∧ x ≤ (pp-p0)/h := by
  constructor
  · apply (div_le_iff₀ hp).2
    nlinarith
  · apply (le_div_iff₀ hp).2
    nlinarith

theorem equal_tilt_is_needed :
    ((1/4 : ℝ) + 3/4)/2 = 1/2 ∧ ((1/2 : ℝ) + 9/10)/2 < 3/4 := by
  constructor <;> linarith

end Window
