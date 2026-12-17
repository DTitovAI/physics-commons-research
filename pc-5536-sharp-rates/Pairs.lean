import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

open Finset

namespace PairedRates

-- Each unordered pair appears twice. The factor 1/2 is essential.
theorem budget {ι : Type*} [Fintype ι] (x : ι → ℝ) (a : ι → ι → ℝ)
    (G : ℝ) (hx : ∑ i, (x i)^2 = 1)
    (symm : ∀ i j, a i j = a j i)
    (row : ∀ i, ∑ j, a i j ≤ G) :
    (∑ i, ∑ j, ((x i)^2 + (x j)^2) * a i j / 2) ≤ G := by
  have h : (∑ i, ∑ j, (x i)^2 * a i j) ≤ G := by
    calc
      _ = ∑ i, (x i)^2 * ∑ j, a i j := by simp only [Finset.mul_sum]
      _ ≤ ∑ i, (x i)^2 * G := Finset.sum_le_sum fun i _ =>
        mul_le_mul_of_nonneg_left (row i) (sq_nonneg _)
      _ = G := by rw [← Finset.sum_mul, hx, one_mul]
  have h' : (∑ i, ∑ j, (x j)^2 * a i j) ≤ G := by
    rw [Finset.sum_comm]
    calc
      _ = ∑ j, ∑ i, (x j)^2 * a j i := by
        apply Finset.sum_congr rfl
        intro j _
        apply Finset.sum_congr rfl
        intro i _
        rw [symm i j]
      _ ≤ G := h
  simp only [div_eq_mul_inv, ← Finset.sum_mul]
  simp only [add_mul, Finset.sum_add_distrib]
  linarith

theorem paired_upper {ι : Type*} [Fintype ι] (x : ι → ℝ) (a rate : ι → ι → ℝ)
    (G C : ℝ) (hx : ∑ i, (x i)^2 = 1) (hc : 0 ≤ C)
    (symm : ∀ i j, a i j = a j i)
    (row : ∀ i, ∑ j, a i j ≤ G)
    (localBound : ∀ i j, rate i j ≤ C * (((x i)^2+(x j)^2) * a i j / 2)) :
    (∑ i, ∑ j, rate i j) ≤ C*G := by
  calc
    _ ≤ ∑ i, ∑ j, C * (((x i)^2+(x j)^2) * a i j / 2) :=
      Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => localBound i j
    _ ≤ C*G := by
      simp only [← Finset.mul_sum]
      exact mul_le_mul_of_nonneg_left (budget x a G hx symm row) hc

theorem ratio_identity (x y r : ℝ) (h : x = r*y) :
    2*x*y*(r^2+1) = 2*r*(x^2+y^2) := by
  rw [h]
  ring

end PairedRates
