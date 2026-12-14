import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace InitialDefect

-- One row of the backward transfer including the zero-denominator case.
theorem row_conservation {α : Type*} (s : Finset α) (w : α → ℝ)
    (mass C : ℝ) (hm : 0 ≤ mass) (hb : mass ≤ C * ∑ j ∈ s, w j) :
    (∑ j ∈ s, (mass / (∑ k ∈ s, w k)) * w j) = mass := by
  rw [← Finset.mul_sum]
  by_cases h : ∑ j ∈ s, w j = 0
  · rw [h, mul_zero] at hb
    have h0 : mass = 0 := le_antisymm hb hm
    simp [h0]
  · exact div_mul_cancel₀ _ h

theorem row_cap (mass den C u : ℝ) (hd : 0 < den) (hu : 0 ≤ u)
    (hb : mass ≤ C * den) : (mass / den) * u ≤ C * u :=
  mul_le_mul_of_nonneg_right ((div_le_iff₀ hd).mpr hb) hu

theorem sum_cap {α : Type*} (s : Finset α) (f : α → ℝ) (N C : ℝ)
    (hc : 0 ≤ C) (hN : (s.card : ℝ) ≤ N) (h : ∀ j ∈ s, f j ≤ C) :
    ∑ j ∈ s, f j ≤ N * C := by
  calc
    _ ≤ ∑ _j ∈ s, C := Finset.sum_le_sum h
    _ = (s.card : ℝ) * C := by simp
    _ ≤ _ := mul_le_mul_of_nonneg_right hN hc

theorem geometric_cap (n : ℕ) (M K b : ℝ) (hb : 0 ≤ b)
    (h : M * K ≤ b) : M * (b^n * K) ≤ b^(n+1) := by
  rw [pow_succ]
  calc
    _ = b^n * (M * K) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left h (pow_nonneg hb _)

theorem displacement (A r t : ℝ) (ha : 0 ≤ A) (ht : 2*t ≤ r) :
    (A+1)*r + 2*(A+1)*t ≤ 2*(A+1)*r := by
  nlinarith [mul_nonneg (show 0 ≤ A+1 by linarith) (sub_nonneg.mpr ht)]

theorem paired_gain (K L C : ℝ) (hK : 0 < K) (hl : L ≤ C*K) :
    L / K^2 + 1 / K ≤ (C+1) / K := by
  have ht : L / K^2 ≤ C / K := by
    apply (div_le_div_iff₀ (by positivity : 0 < K^2) hK).mpr
    nlinarith [mul_le_mul_of_nonneg_right hl hK.le]
  rw [add_div]
  linarith

theorem period_test (a b ℓ : ℝ) (h : |b| ≤ ℓ) :
    a - ℓ ≤ |a + b| := by
  linarith [(abs_le.mp h).1, le_abs_self (a+b)]

end InitialDefect
